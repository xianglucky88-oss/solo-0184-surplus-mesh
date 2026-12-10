"""Expose per-axis usage of accepted and measured hierarchical levels."""
from math import fsum

def level_profile(result):
    dimensions = len(result.accepted[0].index)
    rows = []
    for axis in range(dimensions):
        levels = {item.index[axis] for item in result.accepted}
        rows.append(tuple((level, sum(item.index[axis] == level for item in result.accepted),
                           fsum(abs(item.surplus[0]) for item in result.accepted if item.index[axis] == level))
                          for level in sorted(levels)))
    return tuple(rows)
