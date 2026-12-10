"""Combine subdomain integrals without applying a second volume factor."""
from .budget import Budget
from .grid import integrate
from .vector import weighted_sum

def integrate_pieces(grid, pieces, function, budget=Budget()):
    records = []
    calls = 0
    for piece in pieces:
        remaining = budget.evaluations - calls
        if remaining < 1:
            raise ValueError('piecewise budget exhausted')
        value, used = integrate(grid, piece, function, Budget(remaining, budget.support))
        records.append((1.0, value))
        calls += used
    if not records or len({len(v) for _, v in records}) != 1:
        raise ValueError('pieces must produce consistent integral vectors')
    return weighted_sum(records, len(records[0][1])), calls
