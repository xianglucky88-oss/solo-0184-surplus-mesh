"""Fix selected coordinates and integrate the remaining physical axes."""
from math import isfinite
from .domain import Box

def section(domain, function, fixed):
    if any(type(i) is not int or not 0 <= i < len(domain.limits) or not isfinite(v) or not domain.limits[i][0] <= v <= domain.limits[i][1]
           for i, v in fixed.items()):
        raise ValueError('section coordinate outside domain')
    free = tuple(i for i in range(len(domain.limits)) if i not in fixed)
    if not free:
        raise ValueError('at least one integration axis must remain')
    fixed = dict(fixed)
    projected = Box(tuple(domain.limits[i] for i in free))
    def evaluate(point):
        values = dict(zip(free, point, strict=True)) | fixed
        return function(tuple(values[i] for i in range(len(domain.limits))))
    return projected, evaluate
