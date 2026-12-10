"""Measure coefficient cancellation and exact unit-cube monomial moments."""
from fractions import Fraction
from math import prod

def grid_audit(grid, powers=None):
    powers = (0,) * grid.dimension if powers is None else tuple(powers)
    if len(powers) != grid.dimension or any(type(p) is not int or not 0 <= p <= 16 for p in powers):
        raise ValueError('invalid audit monomial')
    tested = sum(w * prod(x ** p for x, p in zip(point, powers)) for point, w in grid.terms)
    return {'nodes': len(grid.terms), 'total_weight': sum(w for _, w in grid.terms),
            'variation': sum(abs(w) for _, w in grid.terms), 'moment': tested,
            'analytic': prod(Fraction(1, p + 1) for p in powers)}
