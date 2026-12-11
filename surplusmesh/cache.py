"""A cache commits a whole missing-node request or leaves itself unchanged."""
from .budget import EvaluationLimit
from .evaluator import evaluate, evaluate_points

class Samples:
    def __init__(self, function, domain, budget, batch=False):
        self.function, self.domain, self.budget, self.batch = function, domain, budget, batch
        self.values = {}
        self.dimensions = None

    def estimate_cost(self, keys):
        return len(set(keys) - self.values.keys())

    def require(self, keys):
        missing = tuple(sorted(set(keys) - self.values.keys()))
        if len(missing) + len(self.values) > self.budget.evaluations:
            raise EvaluationLimit('unique sample budget exceeded')
        if not missing:
            return
        values = evaluate(self.function, self.domain, missing, self.batch)
        expected = self.dimensions if self.dimensions is not None else len(values[0])
        if any(len(value) != expected for value in values):
            raise ValueError('integrand output dimension changed')
        self.values.update(zip(missing, values, strict=True))
        self.dimensions = expected


class PhysicalSamples:
    """Deduplicate and bill samples by exact physical callback location.

    Distinct unit nodes may collapse onto the same physical float on a
    distorted box; each distinct physical location is queried and billed
    once, and every aliased unit node reads back the shared observation.
    """

    def __init__(self, function, domain, budget, batch=False):
        self.function, self.domain, self.budget, self.batch = function, domain, budget, batch
        self.values = {}
        self.aliases = {}
        self.dimensions = None

    def physical(self, key):
        point = self.aliases.get(key)
        if point is None:
            point = self.domain.point(key)
            self.aliases[key] = point
        return point

    def estimate_cost(self, keys):
        return len({self.physical(key) for key in keys} - self.values.keys())

    def require(self, keys):
        missing = tuple(sorted({self.physical(key) for key in keys} - self.values.keys()))
        if len(missing) + len(self.values) > self.budget.evaluations:
            raise EvaluationLimit('unique sample budget exceeded')
        if not missing:
            return 0
        values = evaluate_points(self.function, missing, self.batch)
        expected = self.dimensions if self.dimensions is not None else len(values[0])
        if any(len(value) != expected for value in values):
            raise ValueError('integrand output dimension changed')
        self.values.update(zip(missing, values, strict=True))
        self.dimensions = expected
        return len(missing)

    def at(self, key):
        return self.values[self.physical(key)]
