# Reuse state energies without splitting the active force

A simulation may need the potential at many control settings for **one configuration**, but the Cartesian force at only one setting. On a staged schedule, many states share one of two control values. This example reuses that work within a call. It is an optional example outside the standard-library wheel.

## Run the synthetic check

From a checkout, use Python 3.12 and the OpenMM Python API.

```sh
python -m venv .venv
.venv/bin/python -m pip install 'openmm==8.6.1' 'numpy==2.4.6'
.venv/bin/python -m unittest discover -s examples/openmm_panel
```

The tests construct a tiny synthetic system. No trajectories, credentials or external input files are needed. For a notebook or agent, put this directory on the Python path and supply an existing initialized OpenMM context. Keep positions, periodic cell, system and unrelated parameters fixed during each call.

```python
from panel import build

pairs = ((1., 1.), (0.5, 1.), (0., 1.), (0., 0.5), (0., 0.))
run = build(context.getSystem(), pairs)
active = 1
context.setParameter("lambda_electrostatics", pairs[active][0])
context.setParameter("lambda_sterics", pairs[active][1])
energies, forces = run(context, active)
```

The result is in kJ/mol for each row in input order and kJ/mol/nm for the active Cartesian forces. Install the current pair before calling. The plan keeps no numerical observations between calls. Rebuild it if the system changes. Use the same unchanged system throughout. Changing a Force object after Context creation can invalidate the assumptions even when the Python objects still look compatible.

## Decision before using it

Only use disjoint force groups with explicit, complete parameter declarations. The code accepts a small set of standard forces plus CustomBondForce and CustomNonbondedForce. It conservatively counts a declared reciprocal group even for methods that do not use it. It rejects unknown force classes, overlapping controls, empty tables, negative zero and parameters outside [0,1]. Use only if every evaluated group is well-defined, including when the other parameter is held at its active value. Avoid this optimization when there are few repeated expensive observations.

For disjoint groups, write the real energy as A(e) + B(s). Put all groups outside the steric block into A, including any constant groups. Call the native all-group force and energy calculation at the current pair. Evaluate B for each distinct s, then recover the current A by subtraction. Evaluate the other A values directly. The active pair and its duplicates retain the complete native total. With d distinct electrostatic values and h distinct steric values, this takes one full call, d−1 electrostatic-block calls and h steric-block calls.

The [OpenMMTools energy cache](https://github.com/choderalab/openmmtools/blob/11669fa9ed9dcacb5e37199542ce61dae53edf59/openmmtools/states.py#L959-L987) is prior art for group reuse. [Naden and Shirts](https://doi.org/10.1021/acs.jctc.5b00869) discuss reusable parameter bases. This example does not require polynomial charge interpolation. At finite precision, summing separate force arrays can disagree with one full call. One reason is the [CPU force buffer](https://github.com/openmm/openmm/blob/8.6.1/platforms/cpu/src/CpuKernels.cpp#L207-L284). Grouping and subtraction can also change energy rounding, especially for large cancelling terms.

**Check every new system, backend and protocol against full native calls.** Compare total energies, differences from the active row and every force component at a tolerance chosen in advance. Include a change of frame and a repeated active pair. Time a direct loop that already deduplicates exact pairs and asks for forces only at the active state. Count plan setup and validation. Revert to native calls if accuracy or cost is unsatisfactory. No equilibrium, free-energy, performance or cross-agent benefit follows from the algebra.

To report an improvement, give a small redistributable case, versions, a native comparison and any failed check. Separate time saved by the numerical method from time saved by inheriting code.
