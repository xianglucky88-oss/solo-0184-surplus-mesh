"""Run one signed weighted operator and return its physical-domain integral."""
from .vector import weighted_sum

def integrate_terms(terms, samples):
    terms = tuple(terms)
    if not terms:
        if samples.dimensions is None:
            raise ValueError('empty rule cannot infer output dimensions')
        return (0.0,) * samples.dimensions
    samples.require(point for point, _ in terms)
    rows = [(float(w), samples.values[p]) for p, w in terms]
    return tuple(v * samples.domain.volume for v in weighted_sum(rows, samples.dimensions))
