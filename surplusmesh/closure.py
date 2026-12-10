"""Validate a complete downward-closed combination before sampling."""
from .indices import predecessors, valid_index

def validate_set(indices, dimensions):
    selected = set()
    for item in indices:
        selected.add(valid_index(item, dimensions))
        if len(selected) > 16_384:
            raise ValueError('index set exceeds combination budget')
    if not selected or any(parent not in selected for item in selected for parent in predecessors(item)):
        raise ValueError('quadrature requires a downward-closed nonempty index set')
    return tuple(sorted(selected, key=lambda x: (sum(x), x)))
