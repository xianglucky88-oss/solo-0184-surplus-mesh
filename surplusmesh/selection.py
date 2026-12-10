"""Select a measured increment by scaled contribution per new point."""
from .indicator import scaled_size

def choose(candidates, scales):
    return min(candidates, key=lambda item: (-scaled_size(item.surplus, scales) / max(1, item.new_nodes), item.index))
