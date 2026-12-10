"""An immutable sparse combination, reusable across integrands and boxes."""
from dataclasses import dataclass
from .budget import Budget
from .cache import Samples
from .closure import validate_set
from .operator import integrate_terms
from .weights import combine_weights

@dataclass(frozen=True, slots=True)
class Grid:
    indices: tuple
    terms: tuple

    @property
    def dimension(self):
        return len(self.indices[0])

def build_grid(indices, dimension, support_limit=100_000):
    if type(dimension) is not int or not 1 <= dimension <= 10:
        raise ValueError('invalid grid dimension')
    selection = validate_set(indices, dimension)
    return Grid(selection, combine_weights(selection, support_limit))

def integrate(grid, domain, function, budget=Budget(), batch=False):
    if grid.dimension != len(domain.limits) or len(grid.terms) > budget.support:
        raise ValueError('incompatible grid dimensions or support budget')
    samples = Samples(function, domain, budget, batch)
    return integrate_terms(grid.terms, samples), len(samples.values)
