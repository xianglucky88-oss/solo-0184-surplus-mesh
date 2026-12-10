"""Consistent finite scalar or multicomponent evaluation outputs."""
from math import fsum, isfinite
from numbers import Real

def components(value):
    values = (float(value),) if isinstance(value, Real) else tuple(float(x) for x in value)
    if not 1 <= len(values) <= 64 or not all(map(isfinite, values)):
        raise ValueError('invalid integrand output vector')
    return values

def weighted_sum(rows, dimension):
    if not rows:
        return (0.0,) * dimension
    return tuple(fsum(scale * value[k] for scale, value in rows) for k in range(dimension))
