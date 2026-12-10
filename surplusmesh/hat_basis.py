"""Exact dyadic identities for nested piecewise linear interpolation."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from .rules import MAX_LEVEL


@dataclass(frozen=True, slots=True)
class Hat:
    left: Q
    center: Q
    right: Q
    constant: bool = False

    def value(self, x):
        if self.constant:
            return 1
        if x == self.center:
            return 1
        if x <= self.left or x >= self.right:
            return 0
        if x < self.center:
            return (x - self.left) / (self.center - self.left)
        return (self.right - x) / (self.right - self.center)

    def slope(self, x):
        """Use the mean of the two one-sided slopes at interior knots."""
        if self.constant or x < self.left or x > self.right:
            return 0
        up = 1 / (self.center - self.left) if self.center > self.left else 0
        down = -1 / (self.right - self.center) if self.right > self.center else 0
        if x == self.center:
            if x == 0:
                return down
            if x == 1:
                return up
            return (up + down) / 2
        if x == self.left:
            return up if x == 0 else up / 2
        if x == self.right:
            return down if x == 1 else down / 2
        return up if x < self.center else down

    @property
    def mass(self):
        return Q(1) if self.constant else (self.right - self.left) / 2


@lru_cache(maxsize=MAX_LEVEL + 1)
def hats(level):
    if level == 0:
        return (Hat(Q(0), Q(1, 2), Q(1), True),)
    if level == 1:
        return Hat(Q(0), Q(0), Q(1, 2)), Hat(Q(1, 2), Q(1), Q(1))
    cells = 2 ** level
    return tuple(Hat(Q(i - 1, cells), Q(i, cells), Q(i + 1, cells)) for i in range(1, cells, 2))


@lru_cache(maxsize=65_536)
def overlap(first, second):
    """Integrate the product exactly on the union of both knot sets."""
    lower, upper = max(first.left, second.left), min(first.right, second.right)
    if lower >= upper:
        return Q(0)
    knots = sorted({lower, upper} | {x for x in (first.center, second.center) if lower < x < upper})
    area = Q(0)
    for a, b in zip(knots, knots[1:]):
        fa, fb = first.value(a), first.value(b)
        ga, gb = second.value(a), second.value(b)
        area += (b - a) * (2 * fa * ga + fa * gb + fb * ga + 2 * fb * gb) / 6
    return Q(area)
