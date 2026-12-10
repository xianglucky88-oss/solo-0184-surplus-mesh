"""Trace changes between nested grids without re-evaluating shared points."""
from .budget import Budget
from .cache import Samples
from .grid import build_grid
from .operator import integrate_terms

def convergence(domain, function, index_sets, budget=Budget(), batch=False):
    samples = Samples(function, domain, budget, batch)
    previous = set()
    records = []
    for indices in index_sets:
        grid = build_grid(indices, len(domain.limits), budget.support)
        if not previous <= set(grid.indices):
            raise ValueError('convergence levels must be nested')
        before = len(samples.values)
        value = integrate_terms(grid.terms, samples)
        records.append((value, len(samples.values) - before, len(samples.values)))
        previous = set(grid.indices)
    return tuple(records)
