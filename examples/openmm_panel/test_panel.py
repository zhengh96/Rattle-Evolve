"""Compare panel evaluations with full OpenMM states on three synthetic particles."""

import inspect
import unittest
from unittest.mock import patch

import numpy as np
import openmm as mm
from openmm import unit

from panel import build


E, S = "lambda_electrostatics", "lambda_sterics"
EG, SG, STATIC = 4, 11, 19
PAIRS = [(0., 1.), (.4, .6), (1., 0.), (.4, 1.), (0., .6), (.4, .6), (0., 1.)]
XYZ = np.array([[0., 0., 0.], [.3, .1, 0.], [.1, .4, .2]])
ENERGY = unit.kilojoules_per_mole


def system():
    model = mm.System()
    charge = mm.NonbondedForce()
    charge.addGlobalParameter(E, 0.)
    for i, offset in enumerate((.2, -.3, .1)):
        model.addParticle(12.)
        charge.addParticle(.05, .25, 0.)
        charge.addParticleParameterOffset(E, i, offset, 0., 0.)
    steric = mm.CustomBondForce(f"8*({S}^3+0.2)*r^2")
    steric.addGlobalParameter(S, 1.)
    steric.addBond(0, 2, [])
    spring = mm.HarmonicBondForce()
    spring.addBond(1, 2, .2, 40.)
    for term, group in ((charge, EG), (steric, SG), (spring, STATIC)):
        term.setForceGroup(group)
        model.addForce(term)
    return model


def select(context, pair):
    context.setParameter(E, pair[0])
    context.setParameter(S, pair[1])


def current(context):
    return context.getParameter(E), context.getParameter(S)


class PanelTests(unittest.TestCase):
    def setUp(self):
        self.model = system()
        self.ctx = mm.Context(self.model, mm.VerletIntegrator(.001),
                              mm.Platform.getPlatformByName("Reference"))
        self.ctx.setPositions(XYZ)

    def test_direct_states_and_work(self):
        run = build(self.model, PAIRS)
        direct = self.ctx.getState
        for active, xyz in ((5, XYZ), (2, XYZ * 1.2), (0, XYZ)):
            self.ctx.setPositions(xyz)
            expected = []
            for pair in PAIRS:
                select(self.ctx, pair)
                expected.append(direct(energy=True).getPotentialEnergy().value_in_unit(ENERGY))
            select(self.ctx, PAIRS[active])
            native = direct(energy=True, forces=True)
            reference = native.getForces(asNumpy=True).value_in_unit(ENERGY / unit.nanometer)
            force_calls = []
            queries = {EG: [], SG: []}

            def trace(*args, **kwargs):
                options = inspect.signature(direct).bind(*args, **kwargs).arguments
                groups = options.get("groups", -1)
                mask = sum(1 << g for g in groups) if isinstance(groups, set) else groups
                pair = current(self.ctx)
                if options.get("forces") or options.get("getForces"):
                    force_calls.append((pair, all(mask & (1 << g) for g in (EG, SG, STATIC))))
                if options.get("energy") or options.get("getEnergy"):
                    for group, value in zip((EG, SG), pair):
                        if mask & (1 << group):
                            queries[group].append(value)
                return direct(*args, **kwargs)

            with patch.object(self.ctx, "getState", trace):
                energies, forces = run(self.ctx, active)
            self.assertEqual(current(self.ctx), PAIRS[active])
            self.assertEqual(force_calls, [(PAIRS[active], True)])
            for i, pair in enumerate(PAIRS):
                if pair == PAIRS[active]:
                    self.assertEqual(energies[i], native.getPotentialEnergy().value_in_unit(ENERGY))
            self.assertCountEqual(queries[EG], {e for e, _ in PAIRS})
            self.assertCountEqual(queries[SG], [*{s for _, s in PAIRS}, PAIRS[active][1]])
            for result, target in ((energies, expected), (forces, reference)):
                self.assertEqual(result.dtype, np.float64)
                self.assertEqual(result.shape, np.shape(target))
                np.testing.assert_allclose(result, target, rtol=1e-13, atol=1e-12)

    def test_restore_after_failure(self):
        direct = self.ctx.getState
        select(self.ctx, PAIRS[1])

        def fail_off_state(*args, **kwargs):
            if current(self.ctx)[axis] != PAIRS[1][axis]:
                raise RuntimeError("off-state failure")
            return direct(*args, **kwargs)

        run = build(self.model, PAIRS)
        for axis in (0, 1):
            with self.subTest(axis=axis), patch.object(self.ctx, "getState", fail_off_state):
                with self.assertRaisesRegex(RuntimeError, "off-state failure"):
                    run(self.ctx, 1)
                self.assertEqual(current(self.ctx), PAIRS[1])

    def test_invalid_parameters(self):
        with self.assertRaises(ValueError):
            build(self.model, [])
        for bad in (-0., -.1, 1.1, np.inf, -np.inf, np.nan):
            for pair in ((bad, .5), (.5, bad)):
                with self.subTest(pair=pair), self.assertRaises(ValueError):
                    build(self.model, [PAIRS[0], pair])
        run = build(self.model, PAIRS)
        for index in (-1, len(PAIRS)):
            with self.assertRaises(IndexError):
                run(self.ctx, index)
        for index in (3, 4):
            with self.assertRaises(ValueError):
                run(self.ctx, index)
            self.assertEqual(current(self.ctx), PAIRS[0])
        self.ctx.setParameter(E, -0.)
        with self.assertRaises(ValueError):
            run(self.ctx, 0)

    def test_ambiguous_dependencies(self):
        model = system()
        model.getForce(1).setForceGroup(EG)
        with self.assertRaises(ValueError):
            build(model, PAIRS)
        model = system()
        model.getForce(0).setNonbondedMethod(mm.NonbondedForce.PME)
        model.getForce(0).setReciprocalSpaceForceGroup(SG)
        with self.assertRaises(ValueError):
            build(model, PAIRS)
        extra = mm.CustomExternalForce("x")
        extra.addParticle(1, [])
        self.model.addForce(extra)
        with self.assertRaises(ValueError):
            build(self.model, PAIRS)

    def test_cpu_split_pme(self):
        model = system()
        charge = model.getForce(0)
        charge.setNonbondedMethod(mm.NonbondedForce.PME)
        charge.setCutoffDistance(.8)
        charge.setReciprocalSpaceForceGroup(31)
        ctx = mm.Context(model, mm.VerletIntegrator(.001),
                         mm.Platform.getPlatformByName("CPU"), {"Threads": "1"})
        ctx.setPositions(XYZ)
        expected = []
        for pair in PAIRS:
            select(ctx, pair)
            expected.append(ctx.getState(energy=True).getPotentialEnergy().value_in_unit(ENERGY))
        select(ctx, PAIRS[5])
        ref = ctx.getState(energy=True, forces=True).getForces(asNumpy=True)
        energies, force = build(model, PAIRS)(ctx, 5)
        np.testing.assert_allclose(energies, expected, rtol=0, atol=1e-6)
        np.testing.assert_allclose(force, ref.value_in_unit(ENERGY/unit.nanometer), rtol=0, atol=1e-6)


if __name__ == "__main__":
    unittest.main()
