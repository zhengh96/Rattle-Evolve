"""Internal conversions for validated exact inputs."""
from fractions import Fraction
from operator import index


def _fraction(value: int | Fraction) -> Fraction:
    """Convert before comparison too, since it can multiply components."""
    if type(value) is int:
        return Fraction(value)
    # Fraction(value) can retain fixed-width integers from the caller.
    return Fraction(index(value.numerator), index(value.denominator))
