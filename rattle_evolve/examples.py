"""Synthetic, offline checks for the public capability examples."""

from collections.abc import Callable
from fractions import Fraction as Q

from .allocation import fit
from .shared_blocks import certify
from .retained import regimes
from . import fit_stress, label_path, remaining, reported, row_access
from . import carryover, cut_queries, fixed_truth, likelihood, linkage, midpoint, paired_variance, stopped
from .frame_support import obstruction
from . import coverage, panels, pool, prefix, readout, work_cut

from . import clean, common_step, count_gap, discount, enclosure, flow, grouped, headroom, joint, mixed, proposal, rare, return_bound, shared_seeds

from . import archive, avoidance, bar, budget, conditional, continuation, contrast, distance, group_risk, growth, inspection, judge, pairing, paths
from . import pooling, profile_box, recheck, reference, refresh, repeat, reporting, retarget, retention, risk, roster, strata, tilt, visits, window


def _expect(actual: object, expected: object) -> None:
    if actual != expected:
        raise AssertionError(f"Expected {expected!r}, got {actual!r}")


def _allocation() -> None:
    plan = fit([[1, 3], [2]])
    _expect(plan.variance, Q(0))
    _expect(plan.estimate([0, 0], [1, 2]), Q(6))
    _expect(plan.estimate([1, 0], [3, 2]), Q(6))
    _expect([plan.estimate([i, 0], [1, 1]) for i in (0, 1)], [Q(4), Q(2)])


def _fit_stress() -> None:
    from math import exp, fsum

    def synthetic(rows):
        f = [row[j] for j, row in enumerate(rows)]
        weights = []
        for row in rows:
            terms = [exp(c-x) for c, x in zip(f, row)]
            weights.append([v / fsum(terms) for v in terms])
        return f, weights

    _expect([r.status for r in fit_stress.check(synthetic)], ["pass"] * 6)


def _archive() -> None:
    rows = [(17, 17, 17), (0, Q(2, 5), Q(11, 20))]
    codes = [archive.ticks(row, 1) for row in rows]
    _expect(archive.audit(rows, codes).radius, Q(11, 10))


def _avoidance() -> None:
    interval = avoidance.bounds([Q(4, 5), Q(7, 10)], Q(3, 5), 3)
    _expect(interval, (Q(49, 80), Q(313, 500)))


def _bar() -> None:
    forward, reverse = [-100, 120], [-130, 110]
    interval = bar.bracket(forward, reverse)
    if interval is None or not interval[0] <= 10 <= interval[1]:
        raise AssertionError(f"Expected a bracket containing 10, got {interval!r}")
    _expect(bar.verify(forward, reverse, interval), True)
    prefix = bar.prefix_residual([4]*3, [-4]*3, 1, final=(4, 4))
    _expect(prefix.upper < 0 and prefix.scale == 0, True)
    paired = bar.pilot_overlap([(5, 6)]*1000, [2]*1000, labels=2, paired=True, risk=Q(1, 20))
    _expect(paired.upper, Q(49, 5000))


def _conditional() -> None:
    # The two equally likely log roots are ±log(2)/2.
    result = conditional.moments([[(Q(1, 2), 1), (2, 1)], [(1, 1)]], degree=10)
    if not result.mean[0] <= 0 <= result.mean[1]:
        raise AssertionError(f"Expected a mean interval containing zero, got {result.mean!r}")
    _expect(result.draws(Q(1, 4)), (2, 2))


def _grouped() -> None:
    def largest(xs):
        high = max(xs)
        return tuple(Q(int(x == high), xs.count(high)) for x in xs)

    plan = grouped.Policy([0, 1], 3, largest)
    _expect(plan.width, 3)
    a, b = grouped.verify(3, largest, *plan.witness(), plan.width)
    _expect(a * b < 0, True)


def _mixed() -> None:
    def drop_lowest(xs):
        return {tuple(j for j in range(3) if i != j): Q(1, xs.count(x))
                for i, x in enumerate(xs) if x == min(xs)}

    plan = mixed.Plan([0, 1], 3, 2, drop_lowest)
    _expect(plan.widths, (3, 3))
    _expect(plan.covers([(3, 1), (2, 2)]), False)
    _expect(plan.covers([(3, 2)]), True)
    _expect(plan.pair((1, 2), (1, 2), [0]), Q(4, 9))


def _cut_queries() -> None:
    rule = cut_queries.plan(4, (3, 4), 2, [(2, 1, 2)])
    _expect(rule.questions, ((2, 0, 2),))
    _expect(rule.decide([False]), True)
    _expect(rule.decide([True]), False)


def _frame_support() -> None:
    rows = [[0, -1, 3], [0, 3, -1]]
    result = obstruction([0, 0, 0], rows, max_rt=1)
    if result is None:
        raise AssertionError("Expected a shared-weight obstruction")
    _expect((result.state, result.frame, result.gap, result.terms), (0, 0, Q(1), 2))
    _expect(obstruction([0, 0, 0], rows, max_rt=1, error=Q(1, 5)), None)


def _flow() -> None:
    flip = [[0, 1], [1, 0]]
    _expect(flow.witness([1, 1], flip, 2, 1), (Q(1), Q(0)))
    _expect(flow.witness([1, 1], flip, 1, 1), None)


def _common_step() -> None:
    y = [(1, 0), (0, 1)]
    _expect(common_step.decide([(0, 0)], [(2, -1), (-1, 2)], y),
            common_step.Improvement(0, (Q(1, 2), Q(1, 2))))
    _expect(common_step.decide([(-1,), (1,)], [(1,), (-1,)], [(-1,), (1,)]),
            common_step.Exclusion((Q(1), Q(0))))


def _strata() -> None:
    cert = strata.bounds([(4, 4), (4, 4)], 8, 2)
    _expect((cert.lower, cert.upper), (Q(9, 4), Q(9, 4)))
    _expect(strata.bounds([(2, 2), (2, 2)], 2, 2).upper, 0)


def _retarget() -> None:
    _expect(retarget.guarantees(Q(17,16), 4, limit=Q(425,169)), True)
    _expect(retarget.guarantees(Q(17,16), 4, limit=Q(5,2)), False)


def _discount() -> None:
    args = dict(budget=1, discount=Q(1, 2), minimum_count=3)
    _expect(discount.select([0, 4, 6], limit=Q(7, 3), **args), ((2,), (Q(1, 3),)*3))
    _expect(discount.select([0, 4, 6], limit=2, **args), None)


def _joint() -> None:
    _, cov = joint.moments([(-1, -1), (-1, 1), (1, -1), (1, 1)])
    terms = [(1, (1, 0), cov), (1, (0, 1), cov)]
    _expect(joint.excludes(terms, threshold=Q(1, 2)), True)
    _expect(joint.excludes(terms[:1], threshold=Q(1, 2)), False)


def _headroom() -> None:
    args = (1, 1, 1, 0, 0, 1), (1, 3, 2, 5, 4, 6)
    baseline = headroom.audit(*args, (), required=5, risk=Q(1, 4))
    early = headroom.audit(*args, ((3, 3),), required=5, risk=Q(1, 4))
    _expect(baseline, (Q(7, 64), False, 5, 3))
    _expect(early, (Q(11, 64), True, 3, 3))


def _shared_seeds() -> None:
    args = dict(costs=(4, 4, 5), risk=Q(1, 8))
    result = shared_seeds.plan(Q(1, 10), Q(2, 5), 2, max_seeds=40, **args)
    _expect(result, (2, 2, 10, 66, 12, 14))
    _expect(shared_seeds.plan(Q(1, 10), Q(2, 5), 2, max_seeds=13, **args), None)


def _clean() -> None:
    audit = clean.plan(6, 6, 2, risk=Q(1, 3))
    _expect(audit.budget, 5)
    _expect(audit.expected, Q(14, 3))
    _expect(set(audit.mixture), {(2, 2, Q(1, 3)), (2, 3, Q(1, 3)), (3, 2, Q(1, 3))})


def _enclosure() -> None:
    bounds = [[0,16,10],[16,0,18],[10,18,0]]
    weights = enclosure.obstruction(bounds, 5)
    _expect(weights, (Q(1,4), Q(5,12), Q(1,3)))
    _expect(enclosure.verify(bounds, 5, weights), True)
    _expect(enclosure.verify(bounds, 5, [1,1,1]), False)


def _rare() -> None:
    plan = rare.audit_budget([Q(1, 2)]*2, Q(3, 10), Q(4, 5))
    _expect((plan.cap, plan.fixed, plan.expected), (3, 4, Q(12, 5)))
    _expect(plan.counts(Q(3, 4)), (2, 1))


def _proposal() -> None:
    u = ([], [1, 1])
    t = [3, 1, 1, 3]
    edges = [(0, 1, t), (2, 3, t)]
    _expect(proposal.moment_bounds(2, edges, [u]*4), (Q(25, 16),)*2)
    kept = [u, ([0], t), u, u]
    lo, hi = proposal.moment_bounds(2, edges, kept)
    _expect(1 <= lo <= Q(5, 4) <= hi < Q(3, 2), True)


def _count_gap() -> None:
    values = [1, 1, None, 0, 0]
    ticks = [1, 1, None, 1, 0]
    _expect(count_gap.bounds(values, ticks, scale=1, rule="floor"), (2, 2))
    _expect(count_gap.bounds(values, ticks, scale=1, rule="one_tick"), (0, 3))


def _return_bound() -> None:
    counts = {"001": 1, "011": 1}
    witness = return_bound.solve(counts)
    return_bound.verify(counts, witness)
    _expect(witness.total, 2)
    words = [format(i, "03b") for i in range(8)]
    _expect(return_bound.solve(dict.fromkeys(words, 1)).total, 7)
    _expect(sum(return_bound.solve({w: 1}).total for w in words), 11)
    sparse = return_bound.solve({"111": 1})
    _expect(sparse.total, 3)
    _expect(sparse.scores.get("100", 0), 0)


def _continuation() -> None:
    run = continuation.Run
    data = [run("a", 0, 3), run("b", 1), run("c", 2), run("d", 4, 1)]
    _expect(continuation.compare(data), Q(31, 12))
    _expect(continuation.compare(data, lambda x: [Q(1, 3)] * 3), Q(0))


def _contrast() -> None:
    fit = contrast.bound([1, 3], [0, 0], [(0, 0)] * 4, error=Q(1, 100))
    _expect(fit.radius, Q(1, 50))
    _expect(fit.within(Q(1, 50)), False)
    separated = contrast.bound([1, 1], [0, 0], [(0, 200), (200, 0)])
    _expect(separated.radius, None)


def _distance() -> None:
    vectors = [(1, Q(1, 2**40))]
    _expect(distance.refine(vectors, 1, limit=32).decision, "unresolved")
    _expect(distance.refine(vectors, 1, limit=128).decision, "above")


def _growth() -> None:
    half = Q(1, 2)
    _expect(growth.bounds(3, half, 20), (half, half))
    _expect(growth.periodic_rate(3, half, 1, (1, 0)), half)
    _expect(growth.periodic_rate(3, half, 1, (0, 1)), None)


def _prefix() -> None:
    result = prefix.bound(10, 1, [1, Q(1, 2), 0])
    _expect(result.upper, Q(11, 36))
    _expect(result.cutoff, 2)


def _pool() -> None:
    rows = [[2, 1, 0], [0, 1, 1]]
    result = pool.optimize(rows)
    _expect(result.ratio, Q(5, 3))
    _expect(pool.certify(rows, (0, 3, 4), result.flows), result.ratio)


def _readout() -> None:
    fine = [[1, 1, 1], [1, 1, 2], [1, 2, 1]]
    merged = [[2, 2, 3], [1, 2, 1]]
    readings = [[1, 0, 0], [0, 1, 0]]
    _expect(readout.compare(fine, merged, readings, steps=1).worse, None)
    result = readout.compare(fine, merged, readings)
    _expect(result.baseline[0][0], Q(145, 103818))
    _expect(result.candidate[0][0], Q(353, 1080772))
    if result.worse is None:
        raise AssertionError("A weighted reading must get worse.")
    x, y = result.worse
    def risk(m):
        return x*x*m[0][0] + 2*x*y*m[0][1] + y*y*m[1][1]
    _expect(risk(result.candidate) > risk(result.baseline), True)


def _paired_variance() -> None:
    left = [(Q(1, 2), -1, 1), (Q(1, 2), 1, 0)]
    right = [(Q(1, 4), 2, 0), (Q(3, 4), 0, 0)]
    out = paired_variance.plan(left, right)
    _expect((out.independent, out.residual, out.mismatch, out.minimum),
            (Q(9, 4), Q(1, 2), Q(3, 4), Q(5, 4)))
    _expect(out.pairs, ((0, 1, Q(1, 2)), (1, 1, Q(1, 4)), (1, 0, Q(1, 4))))


def _row_access() -> None:
    pair = (Q(1,50), Q(1,60))
    result = row_access.audit(pair, pair, tilt=Q(1,10), tolerance=Q(2,5), per_phase=100)
    _expect(result.endpoint_per_phase, 3436)
    _expect(result.extra_total, 155)


def _label_path() -> None:
    d = Q(1, 2)
    _expect(label_path.finite(d, 3), Q(0))
    _expect(label_path.stationary(d), Q(1, 12))
    _expect(label_path.reversible(d), Q(1, 4))
    _expect(label_path.count_changes(1, 31, minimum=d, variance_upper=1), Q(450, 31))
    _expect(label_path.motion_ratio(31, minimum=d, variance_upper=7), Q(4, 31))
    _expect(label_path.variance_floor(0, 31, minimum=d), Q(7))


def _remaining() -> None:
    labels = [0, 1] * 30
    # In this synthetic fixture, a visible binary switch sets the response.
    _expect(remaining.first_rejection(labels, [labels], fraction=0,
                                      alpha=Q(4, 5), cells=2), 2)
    _expect(remaining.first_rejection(labels, [[Q(1, 2)] * 60], fraction=0), None)


def _reported() -> None:
    rows = [("p", "a", "b", 1, 2), ("q", "b", "c", 1, 2)]
    answer = reported.solve(rows)
    _expect(isinstance(answer, reported.Assignment), True)
    rows.append(("r", "a", "c", -1, 1))
    conflict = reported.solve(rows)
    _expect(isinstance(conflict, reported.Conflict), True)
    reported.verify(rows, conflict)
    packed = reported.pack_conflicts(rows[:2], rows[2:])
    _expect(reported.verify_packing(rows[:2], rows[2:], packed), (0, 0))


def _retained() -> None:
    a = [(0, 0), (2, 1), (4, 4)]
    b = [(0, 0), (3, 2), (4, 4)]
    answer = regimes(a, b, 3, 4)
    _expect(answer["iid_pairs"], (Q(39, 64),)*2)
    _expect(answer["columns"], (Q(21, 32),)*2)


def _shared_blocks() -> None:
    args = (3, Q(1, 2), 1, 1, Q(-1, 3))
    _expect(certify(*args), None)
    _expect(certify(*args, first=(Q(1, 3),)*3), 3)
    _expect(certify(3, 0, 1, 1, 1), 0)


def _pairing() -> None:
    values = [-1, 1]

    def change(scale: int) -> list[list[int]]:
        return [[(scale * x + y)**2 - (x + y)**2 for y in values] for x in values]

    record, saved = pairing.capture([change(0), change(2)], [0, 1])
    _expect(record.keep, (0,))
    _expect(record.restore(saved), (-3, 5))


def _paths() -> None:
    a, b = [(1, 1)], [(1, 1 + Q(1, 2**300))]
    _expect(paths.compare_paths(a, b, limit=37, rank_limit=1).decision, "unresolved")
    result = paths.compare_paths(a, b, limit=37, rank_limit=2)
    _expect(result.decision, "below")
    if result.upper >= 0:
        raise AssertionError(f"Expected a negative upper bound, got {result.upper!r}")


def _pooling() -> None:
    _expect(pooling.excess([-1, 1], 0, Q(1, 2)), Q(-7, 4))
    _expect(pooling.excess([-1, 1], 4, Q(1, 2)), Q(9, 4))


def _profile_box() -> None:
    # At costs (4, 1) the balanced probabilities are 1/3 and 2/3.
    result = profile_box.minimize([(1, 4), (1, 1)], 1)
    _expect(result.complete, True)
    if not (result.lower <= Q(16, 9) <= result.upper and result.upper - result.lower < Q(1, 2**48)):
        raise AssertionError(f"Expected tight bounds around 16/9, got {result!r}")


def _reference() -> None:
    q = Q(4160783518353059, 2251799813685248)
    _expect(reference.contains_root(q, q, a=2, b=1, d=2), False)
    _expect(reference.contains_root(q, q + Q(1, 2**52), a=2, b=1, d=2), True)


def _carryover() -> None:
    def session():
        seen = []
        def read(setting):
            seen.append(setting)
            return [5, seen[0]]
        return read
    result = carryover.probe(session, (0, 0))
    _expect((result.forward, result.reverse), ("previous", "previous"))
    clean = carryover.probe(lambda: lambda setting: (5, setting), (0, 0))
    _expect((clean.forward, clean.reverse), ("requested", "requested"))


def _likelihood() -> None:
    r = likelihood.compare([(1, Q(1, 3)), (1, 3)], [(999999999, 1), (999999, 1)],
                           [False, True], (1, 1), (999999999, 1), Q(1, 10000))
    _expect(r.total_gap, Q(1, 5000))
    _expect(r.uniform_spread < 2 < r.fixed_spread, True)


def _midpoint() -> None:
    left = midpoint.Run(1, ("x",), (4,))
    right = midpoint.Run(1, ("y",), (Q(1, 4),))
    fresh = lambda k: ("new",) * k
    _expect(midpoint.sample(left, right, 2, fresh, lambda n: 0), ("x", "new"))
    _expect(midpoint.sample(left, right, 2, fresh, lambda n: n - 1), ("new", "new"))


def _stopped() -> None:
    sources = [stopped.Stop(1, 2, 1), stopped.Stop(1, 1, 1)]
    _expect(stopped.replay(sources, 1, lambda n: 0), ((0, 0),))
    _expect(stopped.replay(sources, 1, lambda n: n - 1), ((1, 0),))


def _linkage() -> None:
    c = linkage.compare([(1, 1, 7), (2, 2, 2)], [(0, 0, 3), (2, 2, 2)],
                        [(0, 0, 0), (1, 1, 1)], 1)
    _expect(c.bounds([1, 10], {}), (Q(-9, 2), Q(9, 2)))
    _expect(c.bounds([1, 10], {1: 1}), (Q(9, 2),) * 2)


def _repeat() -> None:
    values = [(-1, 0, 1), (7, 7, 7)]
    priorities = [(0, 2, 0), (1, 1, 1)]
    result = repeat.evaluate(values, priorities, budget=1)
    _expect(result.loss - result.baseline, Q(5, 24))
    _expect(result.expected_cost([(10, 1, 1), (4, 4, 4)]), Q(9, 2))


def _reporting() -> None:
    result = reporting.audit([3, 1, 4], ["small", "small", "large"])
    _expect(result.loss, Q(3, 32))
    _expect((result.budget, result.successes), (Q(1, 8), (1,)))


def _risk() -> None:
    target = [4, 96]
    left = risk.enclose(target, [1, 99], draws=4)
    right = risk.enclose(target, [9, 91], draws=4)
    if left[1] >= right[0]:
        raise AssertionError(f"Expected strictly ordered bounds, got {left!r}, {right!r}")


def _roster() -> None:
    counts = roster.first_window(3, [("a", 4, 4), ("b", 1, 1), ("c", 2, None)])
    _expect((counts.missed, counts.hit, counts.unresolved), (1, 1, 1))
    _expect(counts.fractions, (Q(1, 3), Q(2, 3)))


def _window() -> None:
    lo, hi = window.from_independent_runs(3, 9, Q(2, 3), starts=40, misses=8, alpha=Q(1, 20))
    if not (0 < lo < Q(1, 1000) and Q(12, 100) < hi < Q(13, 100)):
        raise AssertionError(f"Unexpected window bounds {lo!r}, {hi!r}")


def _group_risk() -> None:
    plan = group_risk.Plan(1, (2, 2), (Q(1, 2), Q(1, 2)))
    r = group_risk.audit(4, 4, 2, 8, (plan,))
    _expect((r.between, r.within, r.maximum_cost), (Q(1, 3), Q(1, 6), 8))
    _expect(r.loss(Q(1, 2)), Q(1, 4))


def _refresh() -> None:
    a = [[Q(x,32) for x in row] for row in ((3,2,7), (2,1,1), (7,1,8))]
    b = [[a[i][j] for j in (1,0,2)] for i in (1,0,2)]
    result = refresh.audit(a, b, Q(1,4))
    _expect((result.two_failure, result.correlations[1]), (None, 0))
    _expect(result.correlations[2] > 0 and result.three_failure is not None, True)
    _expect(refresh.stride_two(a, b, Q(1,4)), None)


def _recheck() -> None:
    groups = [(range(20), 2), (range(20, 40), 2)]
    _expect(recheck.minimum_checks(groups, groups), Q(80, 3))


def _judge() -> None:
    runs = [judge.Run(str(i), {0: 1, 1: 1}, {z: 1}, {z: 1})
            for i, z in enumerate([0, 0, 1, 1])]
    out = judge.audit(runs)
    _expect((out.mean, out.pairing_variance), (Q(-5, 12), Q(2, 9)))


def _fixed_truth() -> None:
    _expect(fixed_truth.first_rejection([0, 3, 6], 1), 3)
    _expect(fixed_truth.first_rejection([0, 2] * 16, 1), None)
    _expect(fixed_truth.first_rejection([1, None, None], Q(1, 10)), 3)


def _inspection() -> None:
    first, second, last = (36, 0), (44, 2), (53, 53)
    for early in (first, second):
        _expect(inspection.assess(55, 2, [early, last]).worst_risk <= Q(1, 20), True)
    joint = inspection.assess(55, 2, [first, second, last])
    _expect(joint.risk[5], Q(19442, 386529))
    _expect(inspection.assess(55, 2).worst_risk <= Q(1, 20), True)
    _expect(inspection.severe_floor(7, 51), Q(1109, 20))


def _retention() -> None:
    design = retention.plan([(1,)] * 4, 2, max_size=2)
    _expect((design.lower, design.worst), (2, 2))
    _expect(design.estimate({0: 1, 2: 1}), (4,))
    _expect(design.bounds({0: 1, 2: 1}), ((2, 4),))


def _budget() -> None:
    reports = (Q(106, 125), Q(4, 5)) * 2
    _expect(budget.symmetric_floor(reports[1], reports[3]), Q(13, 4))
    _expect(budget.assess(reports, Q(7, 2), Q(7, 2)).reason, "joint")
    cap = Q(22873, 6480)
    _expect(budget.assess(reports, cap, cap).feasible, True)


def _tilt() -> None:
    fixed = ((Q(3, 5), Q(3, 5)), (Q(2, 5), Q(2, 5))) * 2
    result = tilt.assess(fixed)
    _expect(result.reason, "gram")
    _expect(tilt.verify_square(fixed, result.square), True)
    wider = (fixed[0], (Q(2, 5), Q(1, 2))) * 2
    _expect(tilt.assess(wider, ratio=(1, 1)).feasible, True)


def _work_cut() -> None:
    works = [-7, 12, 12, 12, 12]
    args = dict(radius=1, mean=Q(1, 8), kish=2)
    c = work_cut.find_cut(works, works, **args)
    _expect(work_cut.verify(works, works, c, **args), True)
    _expect(work_cut.find_cut([6], [-6], radius=0, mean=Q(1, 2), kish=1), None)


def _panels() -> None:
    edges = [(i, (i + 1) % 4, 1, 2) for i in range(4)]
    offers = [(2, (i,)) for i in range(4)] + [(3, (0, 2))]
    _expect(panels.options(4, edges, offers, {}, 5), (5, "buy", (4,)))
    readings = panels.reply(4, edges, offers, {}, 5, 0)
    _expect(panels.options(4, edges, offers, readings, 3), None)


def _coverage() -> None:
    p = [[Q(x, 10) for x in row] for row in [(4, 4, 2), (1, 1, 8), (1, 1, 8)]]
    result = coverage.bounds(p)
    _expect((result.lower, result.upper), (0, Q(2, 5)))
    _expect(coverage.verify(p, result), True)


def _visits() -> None:
    matrix = ((1, 1, 0, 0), (0, 1, 1, 0), (0, 0, 1, 1), (1, 0, 0, 1))
    args = matrix, (0, 2), 0, 1
    ends = visits.bounds(*args)
    _expect([(e.joint, e.opposite) for e in ends], [(0, 2), (0, 2)])
    _expect(visits.verify(*args, ends), True)


EXAMPLES: dict[str, Callable[[], None]] = {
    "allocation": _allocation,
    "archive": _archive,
    "avoidance": _avoidance,
    "bar": _bar,
    "budget": _budget,
    "carryover": _carryover,
    "conditional": _conditional,
    "proposal": _proposal,
    "clean": _clean,
    "shared_seeds": _shared_seeds,
    "headroom": _headroom,
    "joint": _joint,
    "discount": _discount,
    "retarget": _retarget,
    "fit_stress": _fit_stress,
    "fixed_truth": _fixed_truth,
    "flow": _flow,
    "cut_queries": _cut_queries,
    "frame_support": _frame_support,
    "common_step": _common_step,
    "strata": _strata,
    "enclosure": _enclosure,
    "rare": _rare,
    "count_gap": _count_gap,
    "continuation": _continuation,
    "contrast": _contrast,
    "distance": _distance,
    "group_risk": _group_risk,
    "grouped": _grouped,
    "growth": _growth,
    "mixed": _mixed,
    "return_bound": _return_bound,
    "inspection": _inspection,
    "recheck": _recheck,
    "judge": _judge,
    "paired_variance": _paired_variance,
    "pool": _pool,
    "readout": _readout,
    "remaining": _remaining,
    "reported": _reported,
    "retained": _retained,
    "shared_blocks": _shared_blocks,
    "pairing": _pairing,
    "paths": _paths,
    "pooling": _pooling,
    "prefix": _prefix,
    "profile_box": _profile_box,
    "reference": _reference,
    "refresh": _refresh,
    "label_path": _label_path,
    "linkage": _linkage,
    "likelihood": _likelihood,
    "midpoint": _midpoint,
    "stopped": _stopped,
    "repeat": _repeat,
    "reporting": _reporting,
    "retention": _retention,
    "risk": _risk,
    "roster": _roster,
    "row_access": _row_access,
    "tilt": _tilt,
    "coverage": _coverage,
    "work_cut": _work_cut,
    "panels": _panels,
    "visits": _visits,
    "window": _window,
}
