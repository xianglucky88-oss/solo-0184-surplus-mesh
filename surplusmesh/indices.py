"""Multi-indices and their one-axis predecessor and successor relations."""
from .rules import MAX_LEVEL

def shift(index, axis, delta):
    return (*index[:axis], index[axis] + delta, *index[axis + 1:])

def predecessors(index):
    return tuple(shift(index, axis, -1) for axis, level in enumerate(index) if level)

def successors(index, caps):
    return tuple(shift(index, axis, 1) for axis, (level, cap) in enumerate(zip(index, caps, strict=True)) if level < cap)

def valid_index(index, dimensions):
    index = tuple(index)
    if len(index) != dimensions or any(type(i) is not int or not 0 <= i <= MAX_LEVEL for i in index):
        raise ValueError('invalid multi-index')
    return index
