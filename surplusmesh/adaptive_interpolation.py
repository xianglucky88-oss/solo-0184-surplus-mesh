"""Refine an interpolant using measured hierarchical block surpluses."""
from dataclasses import dataclass
from math import hypot, isfinite, prod, sqrt
from .budget import EvaluationLimit
from .frontier import frontier
from .hat_basis import overlap
from .indices import valid_index
from .interpolation import Builder, InterpolationLimit, InterpolationWork
from .rules import MAX_LEVEL


@dataclass(frozen=True, slots=True)
class InterpolationStep:
    index: tuple[int, ...]
    block_rms: tuple[float, ...]
    evaluations: int
    accepted_nodes: int


@dataclass(frozen=True, slots=True)
class AdaptiveSurrogate:
    surrogate: object
    steps: tuple[InterpolationStep, ...]
    active: tuple[tuple[tuple[int, ...], tuple[float, ...]], ...]
    unevaluated: tuple[tuple[int, ...], ...]
    stop: str


def _block_rms(terms):
    scales = tuple(sqrt(prod(overlap(a, a) for a in term.axes)) for term in terms)
    return tuple(hypot(*(value * scale for value, scale in zip(column, scales)))
                 for column in zip(*(term.coefficients for term in terms)))


def adaptive_interpolate(domain, function, tolerance, work=InterpolationWork(), *, caps=None, batch=False):
    dimension = len(domain.limits)
    if not isfinite(tolerance) or tolerance < 0:
        raise ValueError('interpolation tolerance must be finite and nonnegative')
    caps = (MAX_LEVEL,) * dimension if caps is None else valid_index(caps, dimension)
    builder = Builder(domain, function, work, batch)
    origin = (0,) * dimension
    first = builder.probe(origin)
    builder.accept(origin, first.terms)
    steps = [InterpolationStep(origin, _block_rms(first.terms), len(builder.samples.values), len(first.terms))]
    pending, blocked = {}, set()
    stop = 'axis_caps'
    while active := frontier(builder.blocks.keys(), caps):
        for index in active:
            if index in pending or index in blocked:
                continue
            try:
                probe = builder.probe(index)
            except (EvaluationLimit, InterpolationLimit):
                blocked.add(index)
                continue
            pending[index] = probe.terms, _block_rms(probe.terms), probe.new_locations
        selectable = [(index, values) for index, values in pending.items()
                      if len(values[0]) + len(builder.terms) <= work.samples.support]
        if not selectable:
            stop = 'work_limit'
            break
        best, (terms, rms, new_locations) = min(selectable, key=lambda item: (-max(item[1][1]), item[0]))
        if max(rms) <= tolerance:
            if blocked or len(selectable) < len(pending):
                stop = 'work_limit'
            elif not any(values[2] for values in pending.values()):
                stop = 'no_new_locations'
            else:
                stop = 'frontier_tolerance'
            break
        builder.accept(best, terms)
        del pending[best]
        steps.append(InterpolationStep(best, rms, len(builder.samples.values), len(builder.terms)))
    return AdaptiveSurrogate(builder.finish(), tuple(steps),
                             tuple((index, pending[index][1]) for index in sorted(pending)),
                             tuple(sorted(blocked)), stop)
