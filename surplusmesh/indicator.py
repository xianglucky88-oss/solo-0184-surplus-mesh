"""Scale component increments and separate observed surplus from unknown tail."""
from math import fsum

def scaled_size(values, scales):
    return max(abs(value) / scale for value, scale in zip(values, scales, strict=True))

def active_indicator(estimates, scales):
    return fsum(scaled_size(value, scales) for value in estimates)
