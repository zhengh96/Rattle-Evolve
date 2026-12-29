# Buying fewer fresh draws at a geometric midpoint

**Version note.** In 0.3.0rc37 through rc41, a `Fraction` containing fixed-width integers could overflow in the thinning comparison. At odds 1/8 the first cell of width 2⁻³² must be accepted, yet signed 64-bit arithmetic could reject it. Since rc42, constructing a `Run` converts the components to Python integers before comparing or multiplying. Reconstruct affected runs from the original inputs, including any previously serialized objects, then recompute the draws and downstream statistics. Conversion cannot recover a ratio that was already corrupted before the constructor received it.

Suppose two old independent samplers used positive weights F and G on the same base measure. Now you want independent draws with weight √(FG). You can already draw that midpoint directly, but it is expensive. The trial numbers at which the old runs stopped can help reduce the number of new draws. Keep every completed batch. Selecting only the batches completed for free can bias a scientific conclusion.

## Try it

Run `python -m rattle_evolve --check midpoint` after installation. This example acquires both archives afresh. On two atoms let F=(4,1), G=(1,4) with envelope masses 10 and 20, respectively. The two success probabilities are 1/2 and 1/4. The geometric midpoint is uniform.

```python
from fractions import Fraction
from random import Random
from rattle_evolve.midpoint import Run, sample

rng = Random(81)

def acquire(source, hits):
    t = 0
    marks = []
    while len(marks) < hits:
        t += 1
        if rng.randrange((2, 4)[source]) == 0:
            marks.append(source if rng.randrange(5) else 1 - source)
    ratios = tuple((Fraction(1, 8), 2)[x] for x in marks)
    return Run(t, tuple(marks), ratios)

def direct(k):
    return [rng.randrange(2) for _ in range(k)]

batch = sample(acquire(0, 6), acquire(1, 6), 7, direct, rng.randrange)
assert len(batch) == 7
```

One call consumes the two archives for this purpose. Run the entire example again with independent randomness to get an independent replicate. Replaying the same marks with fresh seeds does not do this.

## Acquisition contract

* Fix a positive hit count for each source in advance. Simulate independent, identically distributed rejection trials with a fixed envelope of mass Mᵢ and acceptance probability pᵢ = Zᵢ/Mᵢ, where Zᵢ integrates F or G. Stop exactly at the requested hit. Save its one-based trial index, including every rejection. Conditional on the indicators, accepted marks must be independent with normalized densities f = F/Z₀ or g = G/Z₁. The two runs must be independent.
* Store the ordered marks and, for each, the exact positive ratio **(G/M₁)/(F/M₀)**, always in this direction even on the right. The reference code takes integers or fractions. Rounded ratios can change the law. A change of energy origin must also be reflected in the envelope. Use finite integrable weights with common support. The target and batch size must be fixed independently of the realized records.
* Supply independent uniform integer draws in `range(n)` for each call to `randbelow(n)`. Supply a function that returns exactly the requested number of independent fresh midpoint draws, independent of the history given the request length. It is called at most once. On acquisition failures, timeouts or invalid records, investigate before using the results. Unchecked censoring can break the argument.
* The code checks shapes, the obvious case of passing one object twice and some invalid numbers. It cannot verify the independence, ratios or physical meaning. Correlated trajectory frames and adaptively changing envelopes need separate arguments.

## Why the complete batch has the requested joint law

The [stopped sampler](stopped.md) restores trial indicators. Given a stop on trial T at hit n, the first n−1 hits occupy a uniform subset of the previous T−1 positions. Reveal one indicator at a time. Averaging over acquisition and replay recovers the original stopped processes.

While both sources have capacity, pick the next source in proportion to positive speeds a,b chosen using only the previously revealed history. The implementation uses remaining hits times (1 + elapsed trials)/(1 + elapsed hits), with denominators cleared. It never uses the final trial numbers to choose these speeds. The conditional subdensity of a hit is proportional to

    a F/M₀ + b G/M₁.

Thin it with probability 2√q/(1+q) where q = (b/a)(G/M₁)/(F/M₀). The retained subdensity is proportional to √(FG), after summing over sources. Comparing a uniform against this probability uses successive random bits and squared integer bounds. With ideal bits it terminates almost surely. No partition function estimate is substituted for the true mass.

Finish the thinning decision even on the last available hit. After exhaustion append exactly the missing number of fresh draws. Induct on the total number of hits still available. Here a history includes only revealed trials and marks. It excludes future marks, final trial counts and the random bits used internally to reconstruct the history. While both sources remain, the next hit occurs almost surely since each trial has conditional hit probability at least min(p₀,p₁)>0. At that hit, conditional on the previous history and the occurrence of a hit, sum over the source before testing the law of a retained mark. Whether retained or rejected, this hit reduces the available count. The induction hypothesis supplies the same independent product suffix of the required length for each resulting history. Each retained point thus contributes the midpoint law, including when it depletes one source. This proves the full joint law averaged over acquisition and replay. The proof permits other predictable positive speeds. The finite heuristic in the code has no optimality guarantee.

**What goes wrong if you keep only the cheapest batches?** Use F and G above, both envelope masses 5, two hits per arm, request two points and use constant speeds 4 and 1. Every source trial succeeds. For each label the probabilities of retaining atom zero, retaining atom one and rejecting, respectively, are (128,68,144)/425 and (8,68,9)/425 as joint probabilities with the label. Enumerating paths gives probability 7801/17627 for the first atom to be zero conditional on no fresh call. Keeping all batches gives 1/2 and the four ordered pairs are equiprobable. This counterexample uses a fixed speed policy to isolate the selection error.

## Does the default policy also bias batches selected by cost?

Yes, even with equal archives. Call a batch *free* when it uses no fresh draw. The following calculation averages over independent acquisitions and the sampler's randomness. Take strictly positive probability vectors f and g on a finite set. Every trial hits. Ask for two output points. Write

    B = Σ √(fg),    h = √(fg)/B,    u = f/(f+g).

At remaining capacities a and b the default source speeds are proportional to a and b. The probability of keeping the next hit is 2√(ab) B/(a+b). Conditional on keeping it, the point has law h, and the probability that it came from the left, given its value, is af/(af+bg). This last dependence makes selection by cost unsafe.

**One left hit and two right hits.** Finishing for free requires keeping a right hit first and keeping the next hit from either source. Thus the first point in a free batch has mass proportional to

    h(x) R(u(x)),    R(u) = 2(1−u)/(2−u).

The second keep probability is B regardless of x. Since R is strictly decreasing, the first law is h only if f=g. With f=(9,1)/10 and g=(1,9)/10 the target is uniform. The two weights are proportional to 2/11 and 18/19. The first atom has conditional probability 19/118.

**Two hits per side.** Three distinct values of f/g suffice to prove that the first point in a free batch has the wrong law. To see this, write t=2√2 B/3 for the keep probability at capacities (1,2) or (2,1), and L(u)=2u/(1+u). Define

* cₗ and cᵣ as the probabilities of completing one more point for free after first keeping a left or right hit, respectively.
* dₗ and dᵣ as the joint probabilities of choosing that side first and rejecting the hit.

The first-point mass joint with finishing for free, divided by h(x), is

    B [u cₗ + (1−u) cᵣ + t (dₗ R(u) + dᵣ L(u))].

The first two terms cover a first-step keep. After a rejection the larger side must supply the first retained point, then the remaining (1,1) contest must succeed. These paths give the last two terms. For f≠g both rejection probabilities are positive. The expression is strictly concave in u since R and L have strictly negative second derivatives on (0,1). It cannot take the same value at three distinct points. An unbiased first marginal would require exactly that constancy.

For example, f=(4,1,2)/7 and g=(1,4,2)/7 have a uniform midpoint. Summing the paths gives the third atom probability (63+35√2)/(189+104√2), greater than 1/3. By contrast the two-atom mirror example above gives 1/2 for the first atom with equal capacities. A passing symmetric example alone can miss the selection effect.

These small-capacity formulas do not quantify bias with larger archives or failed trials. Retain all batches under the sampling contract. Do not count repeated calls on the same two files as independent acquisitions.

To run both the sampler check and the separate high-precision enumeration from an activated POSIX virtual environment with the wheel installed, use

```sh
prefix=$(python -I -c 'import sys; print(sys.prefix)')
python -IB -m unittest discover -s "$prefix/share/rattle-evolve/tests" -p test_midpoint.py
```

From the source checkout, run `python -B -m unittest discover -s tests -p test_midpoint.py`.

## When is this worthwhile?

For n old marks per source and k requested, write B = ∫√(fg), h = √(fg)/B and D for the number of fresh draws purchased. Assume continuous positive densities on a connected space, a full-support base and nonatomic h. Each output must come from the stored points or a fresh independent h draw. Decide to buy each draw before seeing it. For any set A the expected output count there cannot exceed the available count, so

    k h(A) ≤ n[f(A)+g(A)] + E[D] h(A).

Shrink A around a point with f=g, which exists by continuity and equal integrals. This gives k−E[D] ≤ min(k,2nB). The bound concerns draws. It does not cover new transformations or bound elapsed time.

A separate pilot policy attains this rate asymptotically. Discard m hits from each source where m grows but m/n tends to zero. Estimate each p from its first m hits divided by their trial count. Freeze speeds inversely proportional to these estimates. In the hypothetical unbounded continuation, conditional on the pilots, the probability θ that a hit is from the first source tends to 1/2. The thinning success probability per hit is 2B√(θ(1−θ)). With probability tending to one neither archive is exhausted by the first (2−ε)n hits for any fixed 0<ε<2. The saved count divided by n therefore tends in mean to min(κ,2B) when k/n tends to a positive finite κ. This statement concerns a pilot policy and an asymptotic rate.

The reference implementation can visit almost every archived trial. Count replay, acquisition, ratio evaluation, verification and startup of any fresh sampler when comparing total cost. A small fresh request can still incur the entire setup cost.

## Related methods

[Fill (1998)](https://doi.org/10.1214/aoap/1027961037) discusses bias from interrupting perfect sampling when the running time and output are dependent. The event here concerns fresh draws purchased. The calculation above uses the finite archive policy.

[Schmon, Doucet and Deligiannidis, Algorithm 2](https://proceedings.mlr.press/v89/schmon19a/schmon19a.pdf) develop Bernoulli races for unknown weights. [Masrani et al.](https://proceedings.mlr.press/v161/masrani21a.html) discuss geometric annealing and alternative paths. Here the task is to complete a fixed-size product sample when finite archives run out. The count bound, policy and checks above do not establish an advantage for an agent inheriting the method. To test a new use, [compare against rebuilding with the same observations](transfer.md).
