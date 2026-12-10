"""Combine signed exact coefficients before making opaque function calls."""
from collections import defaultdict
from fractions import Fraction
from .product import tensor_terms

def combine_weights(indices, support_limit):
    total = defaultdict(Fraction)
    for index in indices:
        for point, weight in tensor_terms(index, support_limit):
            value = total[point] + weight
            if value:
                total[point] = value
            else:
                del total[point]
            if len(total) > support_limit:
                raise ValueError('combined grid exceeds node budget')
    return tuple(sorted(total.items()))
