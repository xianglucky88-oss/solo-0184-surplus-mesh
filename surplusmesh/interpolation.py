"""Fit tensor-product hierarchical surpluses on a downward-closed index set."""
from dataclasses import dataclass
from itertools import product
from math import isfinite, prod
from .budget import Budget
from .cache import PhysicalSamples
from .closure import validate_set
from .hat_basis import hats
from .surrogate import BasisTerm, Surrogate, physical_value
from .vector import weighted_sum


class InterpolationLimit(ValueError):
    pass


@dataclass(frozen=True, slots=True)
class InterpolationWork:
    samples: Budget = Budget()
    basis_checks: int = 3_000_000
    pair_checks: int = 1_000_000

    def __post_init__(self):
        for limit in (self.basis_checks, self.pair_checks):
            if type(limit) is not int or not 1 <= limit <= 20_000_000:
                raise ValueError('invalid interpolation operation limit')


@dataclass(frozen=True, slots=True)
class Probe:
    """One measured block: fitted terms and newly sampled physical locations.

    A probe with zero new locations found every node already sampled at its
    physical location, while an exhausted quota raises instead of returning.
    """
    terms: tuple
    new_locations: int


class Builder:
    def __init__(self, domain, function, work, batch):
        self.samples = PhysicalSamples(function, domain, work.samples, batch)
        self.work = work
        self.blocks = {}
        self.terms = []
        self.basis_checks = 0

    def probe(self, index):
        axis_bases = tuple(hats(level) for level in index)
        count = prod(len(axes) for axes in axis_bases)
        if count + len(self.terms) > self.work.samples.support:
            raise InterpolationLimit('interpolation support budget exceeded')
        checks = count * len(self.terms)
        if self.basis_checks + checks > self.work.basis_checks:
            raise InterpolationLimit('interpolation basis budget exceeded')
        bases = tuple(product(*axis_bases))
        nodes = tuple(tuple(axis.center for axis in basis) for basis in bases)
        points = tuple(self.samples.physical(node) for node in nodes)
        new_locations = self.samples.require(nodes)
        result = []
        for point, basis in zip(points, bases):
            older = [(float(value), term.coefficients) for term in self.terms
                     if (value := physical_value(term, self.samples.domain, point))]
            predicted = weighted_sum(older, self.samples.dimensions)
            coefficients = tuple(actual - fitted for actual, fitted in zip(self.samples.values[point], predicted))
            if not all(map(isfinite, coefficients)):
                raise ArithmeticError('hierarchical coefficient exceeds floating point range')
            result.append(BasisTerm(basis, coefficients))
        self.basis_checks += checks
        return Probe(tuple(result), new_locations)

    def accept(self, index, terms):
        if len(self.terms) + len(terms) > self.work.samples.support:
            raise InterpolationLimit('interpolation support budget exceeded')
        self.blocks[index] = terms
        self.terms.extend(terms)

    def finish(self):
        return Surrogate(self.samples.domain, tuple(self.blocks), tuple(self.terms), self.samples.dimensions,
                         len(self.samples.values), self.basis_checks)


def interpolate(domain, function, indices, work=InterpolationWork(), *, batch=False):
    ordered = validate_set(indices, len(domain.limits))
    builder = Builder(domain, function, work, batch)
    for index in ordered:
        builder.accept(index, builder.probe(index).terms)
    return builder.finish()
