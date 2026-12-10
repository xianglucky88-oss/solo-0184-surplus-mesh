"""Partition one physical axis without changing other axis measures."""
from .domain import Box

def split_box(domain, axis, cuts):
    if type(axis) is not int or not 0 <= axis < len(domain.limits):
        raise ValueError('invalid split axis')
    low, high = domain.limits[axis]
    bounds = (low, *tuple(cuts), high)
    if any(not a < b for a, b in zip(bounds, bounds[1:])):
        raise ValueError('cuts must be strictly ordered and interior')
    return tuple(Box((*domain.limits[:axis], (a,b), *domain.limits[axis+1:])) for a,b in zip(bounds,bounds[1:]))
