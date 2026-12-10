"""Evaluate admissible candidates while preserving all resource refusals."""
from .operator import integrate_terms
from .product import tensor_terms
from .recipes import Candidate
from .status import Stop

def measure(index, samples):
    try:
        terms = tuple(tensor_terms(index, samples.budget.support))
    except ValueError:
        return Stop.SUPPORT
    cost = samples.estimate_cost(point for point, _ in terms)
    if cost + len(samples.values) > samples.budget.evaluations:
        return Stop.EVALUATIONS
    return Candidate(index, integrate_terms(terms, samples), cost)
