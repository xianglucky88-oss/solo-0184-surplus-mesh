"""Evaluate a sparse interpolant and its physical-coordinate derivatives."""
from dataclasses import dataclass
from functools import lru_cache
from math import isfinite, prod
from .domain import physical_coordinate
from .vector import weighted_sum


@dataclass(frozen=True, slots=True)
class BasisTerm:
    axes: tuple
    coefficients: tuple[float, ...]

    @property
    def mean(self):
        return prod(axis.mass for axis in self.axes)

    def value(self, unit):
        return prod(axis.value(x) for axis, x in zip(self.axes, unit, strict=True))


@dataclass(frozen=True, slots=True)
class PhysicalAxis:
    """One hierarchical hat expressed between physical breakpoint floats."""
    left: float
    center: float
    right: float
    constant: bool
    lower: float
    upper: float
    width: float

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
            if x == self.lower:
                return down
            if x == self.upper:
                return up
            return (up + down) / 2
        if x == self.left:
            return up if x == self.lower else up / 2
        if x == self.right:
            return down if x == self.upper else down / 2
        return up if x < self.center else down

    @property
    def mass(self):
        """Integral of the hat over the physical axis interval."""
        return self.width if self.constant else (self.right - self.left) / 2


@lru_cache(maxsize=65_536)
def _physical_axes(axes, box):
    physical = []
    for hat, (lo, hi), width in zip(axes, box.limits, box.widths, strict=True):
        left, center, right = (physical_coordinate(lo, hi, width, u)
                               for u in (hat.left, hat.center, hat.right))
        physical.append(PhysicalAxis(left, center, right, hat.constant, lo, hi, width))
    return tuple(physical)


def physical_value(term, box, point):
    return prod(axis.value(x) for axis, x in zip(_physical_axes(term.axes, box), point, strict=True))


@dataclass(frozen=True, slots=True)
class Surrogate:
    box: object
    indices: tuple
    terms: tuple
    components: int
    evaluations: int
    basis_checks: int

    def _checked(self, point):
        point = tuple(point)
        if len(point) != len(self.box.limits) or any(not isfinite(x) or not lo <= x <= hi
                                                      for x, (lo, hi) in zip(point, self.box.limits)):
            raise ValueError('query must lie inside the interpolation box')
        return point

    def evaluate(self, point):
        point = self._checked(point)
        rows = [(float(physical_value(term, self.box, point)), term.coefficients) for term in self.terms]
        return weighted_sum(rows, self.components)

    def gradient(self, point):
        point = self._checked(point)
        output = [[] for _ in point]
        for term in self.terms:
            axes = _physical_axes(term.axes, self.box)
            values = tuple(axis.value(x) for axis, x in zip(axes, point))
            prefix = [1]
            suffix = [1] * (len(point) + 1)
            for i, value in enumerate(values):
                prefix.append(prefix[-1] * value)
                j = len(point) - 1 - i
                suffix[j] = suffix[j + 1] * values[j]
            for i, (axis, x) in enumerate(zip(axes, point)):
                derivative = float(axis.slope(x) * prefix[i] * suffix[i + 1])
                output[i].append((derivative, term.coefficients))
        columns = tuple(weighted_sum(rows, self.components) for rows in output)
        return tuple(zip(*columns))

    def integral(self):
        return tuple(value * self.box.volume for value in self.mean())

    def mean(self):
        rows = [(float(prod(axis.mass / width for axis, width in
                            zip(_physical_axes(term.axes, self.box), self.box.widths, strict=True))),
                 term.coefficients) for term in self.terms]
        return weighted_sum(rows, self.components)

    def conditional_mean(self, fixed):
        if any(type(axis) is not int or not 0 <= axis < len(self.box.limits) for axis in fixed):
            raise ValueError('unknown conditional axis')
        point = self._checked(tuple(fixed.get(i, lo) for i, (lo, _) in enumerate(self.box.limits)))
        rows = []
        for term in self.terms:
            axes = _physical_axes(term.axes, self.box)
            weight = prod(axis.value(point[i]) if i in fixed else axis.mass / self.box.widths[i]
                          for i, axis in enumerate(axes))
            rows.append((float(weight), term.coefficients))
        return weighted_sum(rows, self.components)
