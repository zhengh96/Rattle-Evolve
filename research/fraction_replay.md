# Can existing tests catch fixed-width arithmetic in a new solver?

An exact rational can contain fixed-width integer components. Even a comparison can multiply them before the solver gets to its main calculation. The replay tool replaces direct calls to Python's `Fraction` constructor in a trusted test file with equal values whose integer components report multiplication. It keeps the products exact. An alert identifies a place to investigate, even when the ordinary assertions pass.

## Run a pair

Use CPython 3.10–3.12. Run only trusted files and imports in a disposable environment. The tool executes the tests with the test directory on the import path. It provides no isolation from test code, network access or file writes. Run baseline and probe in separate processes against identical inputs. A side effect in the first run can invalidate the second.

After installing the wheel in a virtual environment, try its installed enclosure tests.

~~~sh
py=.venv/bin/python
client=.venv/share/rattle-evolve/tests/test_enclosure.py
"$py" -IB -m rattle_evolve.fraction_replay "$client" --target rattle_evolve.enclosure --baseline
"$py" -IB -m rattle_evolve.fraction_replay "$client" --target rattle_evolve.enclosure
~~~

For a local file that imports `solver.py` in the same directory, replace the path with your test file and use `--target solver`. Supply the module name as imported, including the package prefix where applicable. A test may import more than one module. Run a separate pair for each target. When checking a checkout without an installation, run from its root and omit `-I`.

Read the JSON on stdout. Test output and exceptions go to stderr. First require a successful baseline and compare the counts of tests, passes and skips. An absent or malformed record gives no evidence.

| Probe exit | Meaning | Decision |
|---|---|---|
| 0 | A successful test reached the named module with a marked value and no marked product was observed in successful tests. | Retain the coverage record. Additional cases may still be needed. |
| 1 | A successful test triggered a marked product in the target. | Inspect the reported lines and reproduce with a real input type. |
| 2 | Loading or testing failed, no test passed, or no marked call was observed. | Inspect stderr and the report. A deliberate rejection of non-native components can be the correct behavior. |

`injected` counts constructed values, including setup. `reached` requires a marked value in a target call during a test reported as successful by unittest. Detection looks through plain tuples, lists and dictionary values up to four levels. `lines` records direct integer multiplication or the first caller outside the standard fractions module. An operation can be visible even when the argument was stored in a container the call observer cannot inspect.

## Decide what to repair

Test the suspect path with the actual supported fixed-width type and independently constructed Python integers. Check both result and decision. For an already validated Fraction, reconstruct both components using `operator.index` before the first comparison or calculation, or reject non-native components explicitly. Reconstruct from original data if an earlier step already overflowed. Add the real failure as a regression case and replay both arms.

Only direct names imported with `from fractions import Fraction` (including aliases) in the client file are rewritten. The runner loads one unittest module, without running a script's main block. It observes the current thread and temporarily uses Python's profiling hook. It cannot establish coverage of helper modules, generated values, other threads, or code that replaces the profiler. Integer operations such as cancellation can remove the markers. Two marked fractions can multiply without a reported product. This test does not simulate wrapping, detect every unsafe operation, or verify scientific correctness.

## Historical evidence

We selected four known public repairs, with nine affected modules. For each repair we used the ordinary test file from its first parent on both sides. The same tests passed on both revisions. Each of the nine earlier modules produced at least one alert, and none of the nine repaired versions did. These are known regressions, including six modules from one change. They cannot estimate the detection rate for future bugs.

| Repair | First-parent client path |
|---|---|
| [842ea7b](https://github.com/zhengh96/Rattle-Evolve/commit/842ea7b) | tests/test_enclosure.py |
| [e905cc8](https://github.com/zhengh96/Rattle-Evolve/commit/e905cc8) | examples/prefix_value/test_value.py |
| [267eadf](https://github.com/zhengh96/Rattle-Evolve/commit/267eadf) | The test file in each of moment_witness, move_quota, pair_risk, paired_stop, reference_check and shared_launches under examples |
| [6f99188](https://github.com/zhengh96/Rattle-Evolve/commit/6f99188) | tests/test_midpoint.py |

For example, from a trusted clone containing those revisions and this tool, export only the package and the unchanged earlier test. Use a fresh temporary directory per revision.

~~~sh
for rev in 842ea7b^ 842ea7b
do
  dir=$(mktemp -d)
  git archive "$rev" rattle_evolve | tar -x -C "$dir"
  git show 842ea7b^:tests/test_enclosure.py > "$dir/test_enclosure.py"
  cp rattle_evolve/fraction_replay.py "$dir/driver.py"
  (cd "$dir" && python3 -BS driver.py test_enclosure.py --target rattle_evolve.enclosure --baseline)
  (cd "$dir" && python3 -BS driver.py test_enclosure.py --target rattle_evolve.enclosure) || test "$?" = 1
done
~~~

We also ran the matching test file for every catalog entry in [da03df9](https://github.com/zhengh96/Rattle-Evolve/commit/da03df9). Of 61 clients, 46 reached a marked call without alert, 13 did not establish reach, and two rejected marked inputs in tests. The latter two, label_path and row_access, explicitly restrict input components. Private helper calls in the row_access tests exercised arithmetic outside that validated boundary. No new numerical error was confirmed in this scan.
