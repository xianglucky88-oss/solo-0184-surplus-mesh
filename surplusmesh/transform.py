"""Integrand adapters for explicit differentiable coordinate mappings."""
from numbers import Real
from math import isfinite

def transformed(function, map_point):
    def evaluate(point):
        coordinates, jacobian = map_point(point)
        if not isfinite(jacobian) or jacobian < 0:
            raise ValueError('invalid absolute Jacobian determinant')
        result = function(tuple(coordinates))
        if isinstance(result, Real):
            return jacobian * result
        return tuple(jacobian * v for v in result)
    return evaluate
