"""Ball enclosures of two position-only responses for the unit-circle dimer."""

from collections import defaultdict
from functools import cache

from flint import arb, ctx


def coefficients(n, step):
    # Cosine of the trial phase is symmetric on the second half of the grid.
    # For fixed old phase the acceptance-weighted sums split at its cosine.
    if n < 256 or n % 2 or step not in (0, 1):
        raise ValueError("even quadrature size and a zero/one-step observable required")
    pi = arb.pi()
    angles = [2 * pi * i / n for i in range(n // 2 + 1)]
    trig = [a.sin_cos() for a in angles]
    mult = [1] + [2] * (n // 2 - 1) + [1]
    shift = [step * (3 * pi / 16) * s for s, c in trig]
    weight = [(c / (4 * pi)).exp() for s, c in trig]
    trial = [(a - b).cos() for a, b in zip(angles, shift, strict=True)]
    rest = sum(v * w * m for v, w, m in zip(trial, weight, mult, strict=True))
    mass = sum(w * m for w, m in zip(weight, mult, strict=True))
    sums = [arb(0)] * 33
    first = count = 0
    for i, (m, w, v) in enumerate(zip(mult, weight, trial, strict=True)):
        first += m * v
        count += m
        rest -= w * m * v
        mass -= w * m
        accepted = first + rest / w
        stay = count + mass / w
        for idx, k in enumerate(range(-16, 17)):
            a = k * angles[i]
            sums[idx] += m * (
                (shift[i] - a).cos() * accepted - ((1 - k) * angles[i]).cos() * stay
            )
    factor = (-3 * pi * pi / 16).exp() if step else arb(1)
    return {
        (k, 3 * step): factor
        * (s / n**2 + arb(0, 24 * (abs(k) + 3) ** 2 * arb(1) / n**2))
        for k, s in zip(range(-16, 17), sums, strict=True)
    }


def damping(j, r, den):
    # Combine dyadic frequencies exactly before multiplying by pi. The power
    # operator can return NaN for a ball whose interior contains zero.
    x = arb.pi() * (2 * r + j * den) / (2 * den)
    return (-3 * x * x / 4).exp()


def propagate(states, depth):
    if type(depth) is not int or not 0 <= depth <= 30:
        raise ValueError("unsupported depth")
    # At level j frequency t is represented by its integer numerator over 4*2**j.
    pi = arb.pi()
    total = arb(0)
    lost = arb("1e-8")
    denom = 4
    cost = []
    for level in range(depth + 1):
        nxt = defaultdict(lambda: arb(0))
        cost.append(len(states))

        @cache
        def terms(r, den=denom):
            t = pi * r / den
            b = -t / 2
            start = -((2 * r) // den) - 4
            last = ((-2 * r) // den) + 4
            return b, [(j, damping(j, r, den)) for j in range(start, last + 1)]

        for (k, r), weight in states.items():
            if not weight.is_finite():
                raise ArithmeticError("non-finite coefficient")
            size = weight.abs_upper()
            if k == 0 and (r == 0 or level == depth or abs(r) * 500 < denom):
                # A stationary kick-to-kick velocity has second moment at most six.
                error = 3 * (pi * r / denom) ** 2
                if error < 1:
                    total += weight
                    lost += size * error
                else:
                    lost += size
                continue
            if level == depth or size < arb("1e-11"):
                lost += size
                continue
            b, grid = terms(r)
            lost += size * arb("1e-12")
            for j, damp in grid:
                val = weight * damp * b.bessel_j(j - k)
                # Real part is unchanged on negating both frequencies.
                rr = r + 3 * j * (denom // 2)
                key = (j, rr) if rr >= 0 else (-j, -rr)
                nxt[key] += val
        states = nxt
        denom *= 2
    enclosed = total + arb(0, lost.abs_upper())
    if not enclosed.is_finite():
        raise ArithmeticError("non-finite enclosure")
    return enclosed, cost


def compute(n=8192, depth=19, prec=144):
    with ctx.workprec(prec):
        for step in range(2):
            co = coefficients(n, step)
            for limit in (0, 1, depth):
                result, cost = propagate(co, limit)
                print(
                    "delay",
                    step,
                    "depth",
                    limit,
                    "states",
                    sum(cost),
                    "enclosure",
                    result.lower().str(15),
                    result.upper().str(15),
                    flush=True,
                )


if __name__ == "__main__":
    compute()
