"""Reuse within-frame energies while keeping the native active force calculation."""
from math import copysign, isfinite
from operator import index

import numpy as np
import openmm as mm
from openmm import unit

E = "lambda_electrostatics"
S = "lambda_sterics"
ENERGY = unit.kilojoule_per_mole
FORCE = ENERGY / unit.nanometer


def _groups(system):
    """Require visible, disjoint dependencies, including reciprocal forces."""
    static = (mm.HarmonicBondForce, mm.HarmonicAngleForce, mm.PeriodicTorsionForce,
              mm.CMMotionRemover, mm.RBTorsionForce, mm.CMAPTorsionForce)
    explicit = (mm.NonbondedForce, mm.CustomNonbondedForce, mm.CustomBondForce)
    all_groups, electric, steric = set(), set(), set()
    for force in system.getForces():
        groups = {force.getForceGroup()}
        if type(force) is mm.NonbondedForce:
            reciprocal = force.getReciprocalSpaceForceGroup()
            if reciprocal >= 0:
                groups.add(reciprocal)
        all_groups.update(groups)
        if type(force) in static:
            continue
        if type(force) not in explicit:
            raise ValueError(f"unsupported force {type(force).__name__}")
        params = {force.getGlobalParameterName(i)
                  for i in range(force.getNumGlobalParameters())}
        if E in params:
            electric.update(groups)
        if S in params:
            steric.update(groups)
    if not electric or not steric or electric & steric:
        raise ValueError("expected two disjoint nonempty sets of dependent force groups")
    return all_groups - steric, steric


def _valid(x):
    # Custom expressions can distinguish the two zeros that dict keys merge.
    return isfinite(x) and 0 <= x <= 1 and copysign(1, x) > 0


def build(system, pairs):
    """Plan an ordered panel for contexts made from this unchanged system.

    run(context, active) requires the active pair to be installed. It returns
    float64 potential energies (kJ/mol) and current forces (kJ/mol/nm).
    Validate the floating-point tolerance against full calls before reuse.
    """
    table = tuple((float(e), float(s)) for e, s in pairs)
    if not table or not all(_valid(x) for pair in table for x in pair):
        raise ValueError("use finite controls in [0, 1], excluding negative zero")
    e_groups, s_groups = _groups(system)
    charges = tuple(dict.fromkeys(e for e, _ in table))
    sterics = tuple(dict.fromkeys(s for _, s in table))

    def run(context, active):
        active = index(active)
        if not 0 <= active < len(table):
            raise IndexError(active)
        if _groups(context.getSystem()) != (e_groups, s_groups):
            raise ValueError("force group assignment changed")
        here = table[active]
        live = context.getParameter(E), context.getParameter(S)
        if live != here or not all(map(_valid, live)):
            raise ValueError("live parameters disagree with active row")
        # Separate force calls can round differently even on a single CPU worker.
        full = context.getState(energy=True, forces=True)
        total = full.getPotentialEnergy().value_in_unit(ENERGY)
        force = full.getForces(asNumpy=True).value_in_unit(FORCE)
        e0, s0 = here
        v = {}
        try:
            for s in sterics:
                context.setParameter(S, s)
                state = context.getState(energy=True, groups=s_groups)
                v[s] = state.getPotentialEnergy().value_in_unit(ENERGY)
                if not isfinite(v[s]):
                    raise ArithmeticError("nonfinite steric block")
            context.setParameter(S, s0)
            # The active observation supplies the expensive electrostatic block.
            u = {e0: total - v[s0]}
            for e in charges:
                if e != e0:
                    context.setParameter(E, e)
                    state = context.getState(energy=True, groups=e_groups)
                    u[e] = state.getPotentialEnergy().value_in_unit(ENERGY)
        finally:
            try:
                context.setParameter(E, e0)
            finally:
                context.setParameter(S, s0)
        results = np.array([total if (e, s) == here else u[e] + v[s] for e, s in table])
        if not np.isfinite(results).all() or not np.isfinite(force).all():
            raise ArithmeticError("nonfinite energy or force")
        return results, force

    return run
