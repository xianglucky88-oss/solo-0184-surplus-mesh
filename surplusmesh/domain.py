"""Finite affine domains preserve physical Jacobian and axis identity."""
from dataclasses import dataclass, field
from math import frexp, isfinite, ldexp


def _product(values):
    """Order-independent floating-point product of positive finite factors.

    Direct repeated multiplication can overflow through an intermediate
    partial product even when the final product is representable, and the
    point where that happens depends on axis order.  Decompose each factor
    into mantissa and binary exponent and keep a normalized running
    mantissa so the result depends only on the product's own magnitude.
    """
    mantissa = 1.0
    exponent = 0
    for value in values:
        part, power = frexp(value)  # value = part * 2**power, 0.5 <= part < 1
        mantissa *= part
        exponent += power
        if mantissa < 0.5:
            mantissa *= 2.0
            exponent -= 1
    try:
        return ldexp(mantissa, exponent)
    except OverflowError:
        return float('inf')


@dataclass(frozen=True, slots=True)
class Box:
    limits: tuple[tuple[float, float], ...]
    widths: tuple[float, ...] = field(init=False)
    volume: float = field(init=False)

    def __post_init__(self):
        limits = tuple((float(a), float(b)) for a, b in self.limits)
        widths = tuple(b - a for a, b in limits)
        if not 1 <= len(widths) <= 10 or any(not isfinite(w) or w <= 0 for w in widths):
            raise ValueError('expected 1 to 10 representable, increasing intervals')
        volume = _product(widths)
        if not isfinite(volume) or volume <= 0:
            raise ValueError('unrepresentable integration volume')
        object.__setattr__(self, 'limits', limits)
        object.__setattr__(self, 'widths', widths)
        object.__setattr__(self, 'volume', volume)

    def point(self, unit):
        return tuple(b if u == 1 else a + width * float(u)
                     for (a, b), width, u in zip(self.limits, self.widths, unit, strict=True))
