"""Build weighted total-degree index sets without exploring a dense cube."""
from .rules import MAX_LEVEL

def level_set(weights, depth, caps=None):
    weights = tuple(weights)
    caps = (MAX_LEVEL,) * len(weights) if caps is None else tuple(caps)
    if not 1 <= len(weights) <= 10 or type(depth) is not int or depth < 0 or len(caps) != len(weights):
        raise ValueError('invalid weighted index set')
    if any(type(w) is not int or w < 1 for w in weights) or any(type(c) is not int or not 0 <= c <= MAX_LEVEL for c in caps):
        raise ValueError('invalid axis cost or cap')
    result = []
    def build(prefix, remaining):
        axis = len(prefix)
        if axis == len(weights):
            result.append(prefix)
            if len(result) > 16_384:
                raise ValueError('weighted index set exceeds budget')
            return
        for level in range(min(caps[axis], remaining // weights[axis]) + 1):
            build((*prefix, level), remaining - level * weights[axis])
    build((), depth)
    return tuple(result)
