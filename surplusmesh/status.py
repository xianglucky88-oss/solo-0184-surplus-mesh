"""Explain whether an adaptive run exhausted a domain or hit a limit."""
from dataclasses import dataclass
from enum import Enum

class Stop(str, Enum):
    INDICATOR = 'indicator'
    EVALUATIONS = 'evaluation_budget'
    SUPPORT = 'support_budget'
    INDICES = 'index_budget'
    LEVELS = 'level_caps'

@dataclass(frozen=True, slots=True)
class Result:
    estimate: tuple[float, ...]
    accepted: tuple
    measured_frontier: tuple
    skipped_frontier: tuple
    indicator: float
    evaluations: int
    stop: Stop
