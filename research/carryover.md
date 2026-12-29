# Did the calculator respond to the new setting?

A researcher reuses a calculator on a fixed input, changes a setting and obtains the same answer. Before interpreting the null result, check whether an independent start at the new setting gives the same output. A new input object may still share the original calculator.

## Try it

Run `python -m rattle_evolve --check carryover` or adapt this synthetic example. The first reading has a constant scalar and a setting-dependent vector. Looking only at the scalar would hide the problem.

```python
from rattle_evolve.carryover import probe

def start():
    readings = {}
    def observe(setting):
        # An incomplete lookup key omits the setting.
        return readings.setdefault("fixed input", (4, 1 - 2 * setting, 0))
    return observe

bad = probe(start, (0, 0, 0))
print(bad.forward, bad.reverse)  # previous previous
good = probe(lambda: lambda s: (4, 1 - 2*s, 0), (0, 0, 0))
print(good.forward, good.reverse)  # requested requested
```

## Use a real program

Freeze a physical input and two documented settings with a known, measurable contrast. Use a scratch environment. The probe calls your code and may cause expensive calculations. It never calls a service of its own.

1. Make `start()` construct a new independent session and return a callable `read(setting)`. Use the same session for the two reads within a run. The probe rejects identical callable objects. Wrapping shared hidden state in different functions can defeat this check.
2. Set the requested state explicitly on each read, including defaults. Keep the geometry, units, component order, precision, model and all other settings fixed. Return a flat vector. Use Python int, finite float or Fraction values. The comparisons use the exact values supplied, including the binary representation of floats.
3. Choose one nonnegative absolute tolerance per coordinate in its own units before inspecting outcomes. Return whole vectors when signs or components matter. Compare the energy and a vector in separate probes if an overall mismatch would hide which observable was retained.
4. Retain the four ordered traces, program versions, input identifiers and actual backend calls. Repeat once with explicit invalidation between reads if the program supports it. Count all eight reads per probe, fresh session creation and backend evaluations separately.

## Interpret the result

The four sessions request 00, 11, 01 and 10 in order. Their two-vector snapshots are in `result.traces`. The first readings of 00 and 11 are the anchors. Both within-setting repeats and both independent starts must agree with their anchor in every component, within the inclusive tolerances. A failure yields `unstable` in both directions. If no coordinate separates the anchors by more than twice its tolerance, the two acceptance regions overlap. Both directions are then `indistinguishable`.

Otherwise `forward` classifies the last reading of 01 and `reverse` the last of 10. Each is `requested` when it matches the destination anchor, `previous` when it matches the initial setting's anchor, and `neither` outside both. The strict separation condition ensures at most one match by the triangle inequality.

A previous match warrants inspecting the inputs actually passed and rerunning with an explicit reset. State-dependent initialization, persistent physical history and hidden shared sessions can give similar results. Even two requested matches cannot establish physical correctness or rule out failures on other inputs. For stochastic or intentionally history-dependent outputs, use a design that models those differences. Keep the failed traces when reporting a repair.
