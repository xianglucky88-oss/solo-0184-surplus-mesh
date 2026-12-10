"""Bind adaptive controls to both the domain and integrand components."""
from math import isfinite
from .rules import MAX_LEVEL

def caps_for(dimensions, caps):
    caps = (4,) * dimensions if caps is None else tuple(caps)
    if len(caps) != dimensions or any(type(c) is not int or not 0 <= c <= MAX_LEVEL for c in caps):
        raise ValueError('invalid adaptive level caps')
    return caps

def scales_for(dimensions, scales):
    scales = (1.0,) * dimensions if scales is None else tuple(scales)
    if len(scales) != dimensions or any(not isfinite(s) or s <= 0 for s in scales):
        raise ValueError('invalid component scales')
    return scales
