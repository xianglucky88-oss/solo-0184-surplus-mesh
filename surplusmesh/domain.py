"""Finite affine domains preserve physical Jacobian and axis identity."""
from dataclasses import dataclass, field
from math import isfinite, prod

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
        volume = prod(widths)
        if not isfinite(volume) or volume <= 0:
            raise ValueError('unrepresentable integration volume')
        object.__setattr__(self, 'limits', limits)
        object.__setattr__(self, 'widths', widths)
        object.__setattr__(self, 'volume', volume)

    def point(self, unit):
        return tuple(b if u == 1 else a + width * float(u) for (a,b), width, u in zip(self.limits,self.widths,unit,strict=True))
