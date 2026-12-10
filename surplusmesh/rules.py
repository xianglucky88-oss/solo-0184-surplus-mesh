"""Dyadically nested composite Simpson rules on closed unit intervals."""
from fractions import Fraction
from functools import lru_cache

MAX_LEVEL = 8

@lru_cache(maxsize=MAX_LEVEL + 1)
def rule(level):
    if type(level) is not int or not 0 <= level <= MAX_LEVEL:
        raise ValueError('quadrature level out of range')
    if level == 0:
        return ((Fraction(1, 2), Fraction(1)),)
    cells = 2 ** level
    return tuple((Fraction(k, cells), Fraction(1 if k in (0, cells) else (4 if k % 2 else 2), 3 * cells))
                 for k in range(cells + 1))
