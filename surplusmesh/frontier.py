"""Only propose indices whose direct predecessors are all accepted."""
from .indices import predecessors, successors

def frontier(accepted, caps):
    candidates = {child for item in accepted for child in successors(item, caps)} - accepted
    return tuple(sorted(child for child in candidates if all(parent in accepted for parent in predecessors(child))))
