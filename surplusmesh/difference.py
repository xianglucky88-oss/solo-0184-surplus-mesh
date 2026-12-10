"""Construct hierarchical quadrature increments with exact dyadic keys."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from .rules import rule

@lru_cache(maxsize=32)
def difference(level):
    increments = defaultdict(Fraction, rule(level))
    if level:
        for point, weight in rule(level - 1):
            increments[point] -= weight
    return tuple((p, w) for p, w in sorted(increments.items()) if w)
