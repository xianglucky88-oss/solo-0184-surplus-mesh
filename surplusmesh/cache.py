"""A cache commits a whole missing-node request or leaves itself unchanged."""
from .budget import EvaluationLimit
from .evaluator import evaluate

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
