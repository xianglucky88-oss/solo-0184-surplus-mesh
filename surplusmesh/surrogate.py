"""Evaluate a sparse interpolant and its physical-coordinate derivatives."""
from dataclasses import dataclass
from math import isfinite, prod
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
class Surrogate:
    box: object
    indices: tuple
    terms: tuple[BasisTerm, ...]
    components: int
    evaluations: int
    basis_checks: int

    def _unit(self, point):
        point = tuple(point)
        if len(point) != len(self.box.limits) or any(not isfinite(x) or not lo <= x <= hi
                                                      for x, (lo, hi) in zip(point, self.box.limits)):
            raise ValueError('query must lie inside the interpolation box')
        return tuple((x - lo) / width for x, (lo, _), width in zip(point, self.box.limits, self.box.widths))

    def evaluate(self, point):
        unit = self._unit(point)
        rows = [(float(term.value(unit)), term.coefficients) for term in self.terms]
        return weighted_sum(rows, self.components)

    def gradient(self, point):
        unit = self._unit(point)
        output = [[] for _ in unit]
        for term in self.terms:
            values = tuple(axis.value(x) for axis, x in zip(term.axes, unit))
            prefix = [1]
            suffix = [1] * (len(unit) + 1)
            for i, value in enumerate(values):
                prefix.append(prefix[-1] * value)
                j = len(unit) - 1 - i
                suffix[j] = suffix[j + 1] * values[j]
            for i, (axis, x, width) in enumerate(zip(term.axes, unit, self.box.widths)):
                derivative = float(axis.slope(x) * prefix[i] * suffix[i + 1]) / width
                output[i].append((derivative, term.coefficients))
        columns = tuple(weighted_sum(rows, self.components) for rows in output)
        return tuple(zip(*columns))

    def integral(self):
        return tuple(value * self.box.volume for value in self.mean())

    def mean(self):
        return weighted_sum([(float(term.mean), term.coefficients) for term in self.terms], self.components)

    def conditional_mean(self, fixed):
        if any(type(axis) is not int or not 0 <= axis < len(self.box.limits) for axis in fixed):
            raise ValueError('unknown conditional axis')
        point = tuple(fixed.get(i, lo) for i, (lo, _) in enumerate(self.box.limits))
        unit = self._unit(point)
        rows = []
        for term in self.terms:
            weight = prod(axis.value(unit[i]) if i in fixed else axis.mass for i, axis in enumerate(term.axes))
            rows.append((float(weight), term.coefficients))
        return weighted_sum(rows, self.components)
