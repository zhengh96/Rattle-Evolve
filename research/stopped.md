# Reusing rejection runs stopped at fixed success counts

A future researcher may need a different mixture of previously sampled sources. Keep the number of attempts, including failures. This can support a joint sample of source labels and accepted observations even when the acceptance probabilities are unknown.

## Try it

Each row gives the planned number of successes, total trials through the last success and mass.

```python
from random import Random
from rattle_evolve.stopped import Stop, replay

runs = [Stop(2, 3, 2), Stop(3, 4, 1)]
marks = [["a0", "a1"], ["b0", "b1", "b2"]]
chosen = replay(runs, 2, Random(17).randrange)
observations = [(i, marks[i][j]) for i, j in chosen]
assert len(observations) == len(set(chosen)) == 2
```

Both indices start at zero. The strings illustrate storage order. Real marks must satisfy the sampling assumptions below. Supply a fresh uniform integer in `range(n)` on every `randbelow(n)` request. The example uses a reproducible pseudorandom stream. The law assumes ideal independent randomness. The package check exercises two fixed branches.

## What a run must preserve

For each active source i, specify a fixed success count nᵢ ≥ 1 before acquisition. Independently sample Bernoulli trials with fixed, unknown success probability pᵢ > 0. Stop exactly on the nᵢ-th success. Save that trial index Tᵢ. Given the entire indicator sequence, the successful marks must be independent with a common law Pᵢ. Keep them in acceptance order. Sources must also be independent. No shared hidden state, adaptive proposal changes, timeout selection, missing failures or rounding of trial counts.

Choose positive masses cᵢ independently of these outcomes. They may be specified after acquisition. For rejection sampling, cᵢ is the integral of the proposal **envelope**, including the external weight. If acceptance probability is Zᵢ/Mᵢ and the desired source mass is wᵢ Zᵢ, use cᵢ = wᵢ Mᵢ. Restore energy constants dropped within each source before comparing sources. Use integers after clearing a common denominator for rational ratios. Omitting zero-weight sources is fine. Rounding an irrational ratio changes the target. The code cannot infer the validity of a physical model or unknown prior weights.

The output is k independent pairs in the joint experiment of collecting and replaying the archive. Each label has probability cᵢ pᵢ / Σ cⱼ pⱼ, followed by a mark with law Pᵢ. **Do not condition this guarantee on the observed archive.** With equal masses and one success per source, recorded trial counts (1, 2) give conditional probability 3/4 for the first source. Swapping the counts gives 1/4. Replaying with many seeds on the same archive cannot create more independent observations.

## Why this works

Conditional on Tᵢ = t, the last position is a success and the other nᵢ−1 hits are uniform among t−1 earlier positions. Every admissible string has likelihood pᵢ^(nᵢ) (1−pᵢ)^(t−nᵢ). The algorithm reveals these positions lazily without replacement, reserving the final success. Independently select a source proportionally to c before each trial. Emit the next mark of this source only on success. Before k ≤ min nᵢ outputs, no source can have exhausted its records. This reconstructs the prefix of the ordinary [Bernoulli race, Algorithm 2 and Proposition 2](https://proceedings.mlr.press/v89/schmon19a.html) in distribution. The construction uses no estimated probabilities.

At most Σ Tᵢ trial selections are needed. For m sources each selection uses binary search over m cumulative masses and a constant number of integer draws. Very low acceptance rates can make this impractical. Avoid discarding slow runs, since completion time can reveal information about the observations.

## Why there is a limit

In the black-box setting with at least two active sources, arbitrary independently varying pᵢ in (0,1) and fixed marks carrying no information about p, even a labels-only universal rule cannot guarantee more than min nᵢ independent draws. Fix the other probabilities. The probability of k labels all equal to i must be positive and of order pᵢᵏ as pᵢ approaches zero. Some finite Tᵢ = t must contribute positively. Conditional on this count, the probability of the event is independent of pᵢ. The count has mass

    choose(t−1, nᵢ−1) pᵢ^(nᵢ) (1−pᵢ)^(t−nᵢ).

This one contribution alone scales as pᵢ^(nᵢ). Nonnegative probabilities cannot cancel it. Hence k ≤ nᵢ. Extra information about the probabilities, additional acquisition or accepting approximation changes the question. This bound concerns the sampling model, not the value of a particular training history.

## A tempting shortcut

Even normalizing unbiased estimates of the two probabilities can bias a label. Let both masses be one, stop each source on its second success, let A always succeed and let B succeed with probability 1/2. The target probability of A is 2/3. The estimator 1/(T−1) is unbiased for either probability by the negative binomial law, as in [Proposition 4](https://proceedings.mlr.press/v89/schmon19a/schmon19a.pdf). Using the normalized estimates gives A probability (T_B−1)/T_B. To find its expectation, sum (t−1)² / (t 2ᵗ) from t = 2 to infinity. This is log(2), already above 2/3 using just the first nine terms. The tests verify the finite lower bound with rational arithmetic and independently enumerate complete records and source schedules for the example.

## Return a finding

Run `python -m rattle_evolve --check stopped` and the installed `test_stopped.py`. Report the acquisition rule, normalization, version, whether the decision changed and the price of collecting and checking the evidence. Use synthetic reproductions for restricted inputs. To roll back, remove the call and restore the previous reviewed release. Retain the original counts and acquired marks.
