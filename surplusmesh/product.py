"""Expand one separable hierarchical operator under a support budget."""
from itertools import product
from math import prod
from .difference import difference

def tensor_terms(index, limit):
    axes = tuple(difference(level) for level in index)
    if prod(len(axis) for axis in axes) > limit:
        raise ValueError('hierarchical operator exceeds node budget')
    for row in product(*axes):
        nodes, weights = zip(*row)
        yield nodes, prod(weights)
