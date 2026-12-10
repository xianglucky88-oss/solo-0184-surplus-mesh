"""Reevaluate an adaptive estimate from its accepted exact grid."""
from .grid import build_grid, integrate

def replay(result, domain, function, budget, batch=False):
    grid = build_grid((item.index for item in result.accepted), len(domain.limits), budget.support)
    value, count = integrate(grid, domain, function, budget, batch)
    return value, tuple(a - b for a, b in zip(value, result.estimate, strict=True)), count
