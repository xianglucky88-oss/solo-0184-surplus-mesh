"""Bundle a measured candidate with the sample work attributable to it."""
from dataclasses import dataclass

@dataclass(frozen=True, slots=True)
class Candidate:
    index: tuple[int, ...]
    surplus: tuple[float, ...]
    new_nodes: int
