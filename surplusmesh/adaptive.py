"""Dimension-adaptive downset growth with auditable measured frontier."""
from math import isfinite
from .budget import Budget
from .cache import Samples
from .frontier import frontier
from .indicator import active_indicator
from .measurement import measure
from .recipes import Candidate
from .selection import choose
from .settings import caps_for, scales_for
from .status import Result, Stop
from .vector import weighted_sum

def adaptive(domain, function, tolerance=1e-7, caps=None, scales=None, index_limit=64,
             budget=Budget(), batch=False, minimum_indices=3):
    if not isfinite(tolerance) or tolerance < 0 or not 1 <= minimum_indices <= index_limit <= 2048:
        raise ValueError('invalid adaptive stopping limits')
    caps = caps_for(len(domain.limits), caps)
    start = (0,) * len(caps)
    samples = Samples(function, domain, budget, batch)
    root = measure(start, samples)
    scales = scales_for(samples.dimensions, scales)
    accepted = {start: root}
    known = {}
    while True:
        order = frontier(accepted.keys(), caps)
        skipped = {}
        for index in order:
            if index not in known:
                measured = measure(index, samples)
                if isinstance(measured, Candidate):
                    known[index] = measured
                else:
                    skipped[index] = measured
        visible = tuple(known[index] for index in order if index in known)
        indicator = active_indicator((item.surplus for item in visible), scales)
        if not order:
            reason = Stop.LEVELS
        elif not skipped and len(accepted) >= minimum_indices and indicator <= tolerance:
            reason = Stop.INDICATOR
        elif len(accepted) >= index_limit:
            reason = Stop.INDICES
        elif not visible:
            reason = Stop.SUPPORT if Stop.SUPPORT in skipped.values() else Stop.EVALUATIONS
        else:
            chosen = choose(visible, scales)
            accepted[chosen.index] = known.pop(chosen.index)
            continue
        estimate = weighted_sum([(1.0, item.surplus) for item in accepted.values()], len(scales))
        return Result(estimate, tuple(accepted.values()), visible, tuple(skipped.items()), indicator,
                      len(samples.values), reason)
