"""Finite-sample absolute relative risk for an iid importance estimate."""
from fractions import Fraction
from typing import Sequence


def enclose(target: Sequence[int], proposal: Sequence[int], draws: int,
            grid: int = 256) -> tuple[Fraction, Fraction]:
    """Return exact bounds on E|mean(p/q)-1|, of width at most 2/grid.

    The same ordering must be used for both vectors of integer masses.
    The target may have zeros. Every proposal mass must be positive.
    Raises ValueError for unsupported inputs or excessive packed polynomial size.
    """
    a, b = tuple(target), tuple(proposal)
    if (len(a) != len(b) or not a
            or any(type(x) is not int or x < 0 for x in a)
            or any(type(x) is not int or x <= 0 for x in b)
            or not any(a)):
        raise ValueError("supply equal length integer masses with full proposal support")
    if type(draws) is not int or not 1 <= draws <= 64 or type(grid) is not int or grid < 1:
        raise ValueError("draws must be 1..64 and grid a positive integer")
    total, scale = sum(a), sum(b)
    cutoff = draws * grid
    if cutoff > 262144 or cutoff * draws * scale.bit_length() > 16000000:
        raise ValueError("reduce grid, draws or common proposal factors")
    paths = scale ** draws
    width = (paths.bit_length() + 7) // 8

    def deficit(up):
        hist = [0] * cutoff
        for mass, count in zip(a, b, strict=True):
            k, rem = divmod(mass * scale * grid, count * total)
            if up and rem:
                k += 1
            if k < cutoff:
                hist[k] += count
        # Pack polynomial coefficients as base 256**width digits.
        # Even the total across all coefficients is below that base.
        packed = int.from_bytes(b"".join(x.to_bytes(width, "little") for x in hist), "little")
        mask = (1 << (8 * width * cutoff)) - 1
        out = 1
        n = draws
        while n:
            if n & 1:
                out = (out * packed) & mask
            n >>= 1
            if n:
                packed = (packed * packed) & mask
        raw = out.to_bytes(width * cutoff, "little")
        loss = sum((cutoff - k) * int.from_bytes(raw[pos:pos+width], "little")
                   for k, pos in enumerate(range(0, len(raw), width)))
        return Fraction(2 * loss, cutoff * paths)

    return deficit(True), deficit(False)
