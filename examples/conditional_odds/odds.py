"""Enclose single-state log10 odds for small-alphabet pairwise Gibbs models."""
import argparse
from decimal import Context, Decimal as D, Inexact, ROUND_CEILING, ROUND_FLOOR, localcontext
import json
import math
import os
from pathlib import Path
import struct
import subprocess


LOW = Context(prec=48, rounding=ROUND_FLOOR)
HIGH = Context(prec=48, rounding=ROUND_CEILING)
# Keep at least 24 guard digits at unit scale when two large terms cancel.
ARG_LOW = Context(prec=96, rounding=ROUND_FLOOR)
ARG_HIGH = Context(prec=96, rounding=ROUND_CEILING)
LN10 = ARG_HIGH.ln(D(10))


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def unique(pairs):
    require(len(dict(pairs)) == len(pairs), "duplicate JSON key")
    return dict(pairs)


def read(path):
    return json.loads(path.read_text(), parse_float=D, object_pairs_hook=unique)


def row(values, size):
    require(isinstance(values, list) and len(values) == size, "row length")
    result = []
    for x in values:
        require(type(x) in (D, int), "use JSON numbers or exact decimals")
        v = D(0) if D(x).is_zero() else D(x)
        require(v.is_finite() and v.as_tuple().exponent >= -70 and v.adjusted() <= 70,
                "number outside the supported range")
        result.append(v)
    return result


def unpack(model):
    required = {"unary", "pairs", "queries"}
    require(isinstance(model, dict) and required <= model.keys() <= required | {"log10_bias"},
            "unknown or missing fields")
    u = model["unary"]
    require(isinstance(u, list) and 1 <= len(u) <= 63, "site count")
    require(all(isinstance(x, list) and 2 <= len(x) <= 5 for x in u), "state count")
    sizes = list(map(len, u))
    g = [row(x, len(x)) for x in u]
    bias = model.get("log10_bias", [[0]*m for m in sizes])
    require(isinstance(bias, list) and len(bias) == len(g), "bias shape")
    b = [row(x, m) for x, m in zip(bias, sizes, strict=True)]
    require(isinstance(model["pairs"], list), "pairs must be a list")
    edges = {}
    for item in model["pairs"]:
        require(isinstance(item, list) and len(item) == 3, "expected [i, j, matrix]")
        i, j, values = item
        require(type(i) is type(j) is int and 0 <= i < j < len(g) and (i, j) not in edges,
                "require unique ordered edges")
        require(isinstance(values, list) and len(values) == sizes[i], "edge rows")
        edges[i, j] = [row(x, sizes[j]) for x in values]
        edges[j, i] = list(zip(*edges[i, j]))
    require(isinstance(model["queries"], list) and model["queries"], "missing queries")
    queries = {}
    for item in model["queries"]:
        require(isinstance(item, list) and len(item) == 2, "expected [site, state]")
        i, s = item
        require(type(i) is type(s) is int and 0 <= i < len(g) and 0 <= s < sizes[i]
                and i not in queries, "invalid or repeated query site")
        queries[i] = s
    return sizes, g, b, edges, queries


def choose(sizes, g, bias, edges, queries):
    """Only the permutation depends on this heuristic. Every state is retained."""
    score = [[float(x)-math.log(10)*float(b) for x, b in zip(gi, bi)]
             for gi, bi in zip(g, bias)]

    def softmin(u):
        best = min(u)
        w = [math.exp(best-x) for x in u]
        total = math.fsum(w)
        return [x/total for x in w]

    q = list(map(softmin, score))
    for _ in range(8):
        costs = [list(v) for v in score]
        for (i, j), block in edges.items():
            for x, values in enumerate(block):
                costs[i][x] += math.fsum(float(e)*p for e, p in zip(values, q[j]))
        q = [[(a+b)/2 for a, b in zip(prior, softmin(cost))]
             for prior, cost in zip(q, costs)]
    order = []
    for i, size in enumerate(sizes):
        last = queries.get(i, max(range(size), key=q[i].__getitem__))
        order.append([s for s in range(size) if s != last]+[last])
    return order


def encode_factor(e, shift=D(0)):
    if e == shift == 0:
        return struct.pack("<dd", 1, 1)
    a, b = ARG_LOW.next_minus(LN10), ARG_HIGH.next_plus(LN10)
    if shift < 0:
        a, b = b, a
    low = ARG_LOW.add(e, ARG_LOW.multiply(shift, a))
    high = ARG_HIGH.add(e, ARG_HIGH.multiply(shift, b))
    require(-710 <= low <= high <= 710, "unrepresentable log weight")
    l = math.nextafter(float(LOW.next_minus(LOW.exp(low))), -math.inf)
    h = math.nextafter(float(HIGH.next_plus(HIGH.exp(high))), math.inf)
    require(2.0**-1022 <= l <= h < math.inf, "unrepresentable weight")
    return struct.pack("<dd", l, h)


def encode(sizes, g, bias, edges, order):
    data = bytearray([len(sizes), *sizes])
    with localcontext() as ctx:
        # Decimal places -70 through 70, plus one possible carry.
        ctx.prec = 142
        ctx.traps[Inexact] = True
        for i, states in enumerate(order):
            r = states[-1]
            for x in states[:-1]:
                data.extend(encode_factor(g[i][r]-g[i][x], bias[i][x]-bias[i][r]))
                for j, other in enumerate(order):
                    if i == j:
                        continue
                    block = edges.get((i, j))
                    for y in other:
                        data.extend(encode_factor(block[r][y]-block[x][y] if block else D(0)))
    return bytes(data)


def evaluate(solver, model, depth=16, cutoff=0.0001):
    sizes, g, bias, edges, queries = unpack(model)
    require(type(depth) is int and depth >= 0, "invalid depth")
    require(type(cutoff) in (int, float) and 0 <= cutoff <= 1, "invalid cutoff")
    depth = min(depth, len(g)-1)
    order = choose(sizes, g, bias, edges, queries)
    encoded = encode(sizes, g, bias, edges, order)
    command = [Path(solver).resolve(), str(depth), *map(str, queries)]
    env = dict(os.environ, ODDS_PRUNE=str(cutoff))
    result = subprocess.run(command, input=encoded, capture_output=True, env=env, timeout=60)
    if result.returncode:
        raise ArithmeticError(result.stderr.decode().strip() or "solver failed")
    answers = []
    for (i, state), line in zip(queries.items(), result.stdout.decode().splitlines(), strict=True):
        # The kernel returns the other states' aggregate weight divided by the
        # requested state's weight. Take the negative logarithm, reversing ends.
        lo, hi = (D.from_float(float.fromhex(x)) for x in line.split())
        require(0 < lo <= hi and hi.is_finite(), "invalid odds")
        a = LOW.next_minus(LOW.log10(hi).copy_negate())
        b = HIGH.next_plus(HIGH.log10(lo).copy_negate())
        answers.append(dict(site=i, state=state, log10_odds=[str(a), str(b)]))
    return dict(answers=answers, depth=depth, cutoff=cutoff,
                pivots=[x[-1] for x in order], visits=list(map(int, result.stderr.split())))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("solver", type=Path, help="locally compiled trusted odds binary")
    p.add_argument("model", type=Path)
    p.add_argument("--depth", type=int, default=16)
    p.add_argument("--cutoff", type=float, default=0.0001)
    args = p.parse_args()
    print(json.dumps(evaluate(args.solver, read(args.model), args.depth, args.cutoff)))
