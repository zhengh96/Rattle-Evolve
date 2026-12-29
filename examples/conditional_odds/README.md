# Bound a rare state's odds without waiting to observe it

Use this when every state has a known positive mass in a finite pairwise model. The solver returns an interval for **log₁₀[P(Xᵢ=s)/(1−P(Xᵢ=s))]**. A small probability need never be estimated as one minus a number near one. Missing state multiplicities, empirical counts of unknown representativeness, hard exclusions and continuous phase space require other assumptions.

## Run and check

Use CPython 3.10+ and a C++17 compiler on a little-endian POSIX system with IEEE binary64 operations rounded to nearest. From the repository root run the following commands. For a regular wheel install, replace the first line by `src="$(python -c 'import sysconfig; print(sysconfig.get_path("data"))')/share/rattle-evolve/examples/conditional_odds"`.

In 0.3.0rc43 the pivot heuristic uses `math.fsum` to reduce interpreter-dependent choices when opposing contributions nearly cancel. Pivots affect work and can affect interval width. The exhaustive small-model tests check enclosure independently. Record the pivots when comparing timings across machines.

~~~sh
src=examples/conditional_odds
c++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off "$src/odds.cpp" -o odds-check
python -B "$src/test_odds.py" ./odds-check
python -IB "$src/odds.py" ./odds-check "$src/example.json"
~~~

Use a trusted executable that you built from this source. The synthetic example gives about −1.128 for state 1 of site 0 and −3.520 for state 0 of site 2. Compare both endpoints to your decision threshold. A straddling interval leaves the decision open. Parse the two endpoint strings as decimals to retain outward rounding. Delete the local executable to remove the build. The Python driver needs no third-party runtime packages.

## Data contract

For each joint assignment, its weight is the exponential of minus the sum of selected unary and pair **energies** times 10 raised to the sum of selected **biases**. Energies are dimensionless. Use JSON numeric literals. The Python API accepts integers and Decimal values.

- `unary[i][s]` gives the energy at state s of site i. Use 1–63 sites, each with 2–5 states.
- `pairs` contains entries `[i,j,matrix]` for i < j. Rows index states of i and columns index states of j. Include an edge once. An omitted pair has zero interaction.
- Optional `log10_bias` has the same shape as `unary`. It defaults to zero. A bias of −2 multiplies that state's weight by 0.01.
- `queries` contains one or more zero-based `[i,s]` pairs with distinct sites. Results follow that order. For the complementary event, negate both endpoints and exchange them.
- Supply at most 70 fractional places and magnitudes below 10⁷¹. Large common offsets can cancel exactly. Individual factors or intermediate products outside the supported binary64 range cause an error. Do not clip factors to obtain an answer.

Try `--depth 0` for a conditional range using all neighbors. Larger depths refine selected branches. Default depth is 16 capped at the number of sites minus one. The heuristic `--cutoff` defaults to 0.0001 and controls effort, with no guaranteed output width. Zero requests every path to the chosen depth. Full depth at zero cutoff can grow factorially. The driver stops the solver after 60 seconds and gives no result on timeout. Visits include preliminary bounds and subsequent refinements. Pivots are the reference state indexes used internally.

## Why the interval encloses the odds

Choose a reference state b of site i. At requested sites b is the queried state. At other sites, eight damped mean-field updates suggest a reference. This step only permutes states. To bound the mass ratio of another state a to b, remove i and apply the factors for b to the neighbors. Switch each incident edge to a in increasing neighbor order. The successive ratios of partition functions telescope. Each switch is an expectation of the ratio of two edge weights, evaluated before that switch. The site's own unary and bias ratio enters once.

Every recursive call removes one site. Its cut index records which neighbors have switched. A stopped call encloses all ratios by taking the minimum and maximum over each neighbor's states, with all previously fixed factors restored. When refining, enclose each neighbor's mass relative to its reference, whose relative mass is one. Bound the expectation over the box of positive masses. At an extremum, increasing a mass helps the mean exactly when its score exceeds that mean. An optimal vertex therefore assigns upper masses to a sorted prefix and lower masses elsewhere, reversing the order to minimize. The kernel checks every such prefix.

The estimated sensitivity decides where to recurse. Each skipped call keeps the entire coarse interval. Decimal differences are computed exactly or rejected. The driver brackets ln, exp and log10 using CPython Decimal's correctly rounded nearest result and adjacent decimal numbers. Input factors are widened on conversion to binary64. The kernel moves outward after each positive arithmetic operation. This argument assumes the specified compiler flags, normal positive working values, no excess precision, round-to-nearest and a matching binary. The code rejects unsupported extremes. The tests use high-precision enumeration on small models. They do not constitute a formal verification of the compiler or implementation.

The conditional ratio identity follows the correlation decay tree construction of [Nair and Tetali, Theorem 2.6](https://arxiv.org/abs/math/0701494). [Mooij and Kappen, Theorem 13](https://arxiv.org/abs/0801.3797) provide related bounds on self-avoiding walk trees. This implementation makes no general correlation-decay or runtime claim.

To contribute an improvement, include an enumerable counterexample or regression, its exact input, the old and new intervals, visits, CPU and wall time, and any change in assumptions. Test a different model before recommending a new pivot or stopping policy. Follow the [research handoff procedure](../../research/transfer.md).
