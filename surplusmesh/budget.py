"""Control evaluations separately from symbolic support construction."""
from dataclasses import dataclass

class EvaluationLimit(ValueError):
    pass

@dataclass(frozen=True, slots=True)
class Budget:
    evaluations: int = 20_000
    support: int = 100_000

    def __post_init__(self):
        if type(self.evaluations) is not int or not 1 <= self.evaluations <= 500_000:
            raise ValueError('invalid evaluation limit')
        if type(self.support) is not int or not 1 <= self.support <= 500_000:
            raise ValueError('invalid symbolic support limit')
