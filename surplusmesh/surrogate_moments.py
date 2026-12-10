"""Integrate centered surrogate products and decompose axis sensitivity."""
from dataclasses import dataclass
from math import fsum, prod
from .hat_basis import overlap
from .interpolation import InterpolationLimit, InterpolationWork


@dataclass(frozen=True, slots=True)
class Sensitivity:
    variance: tuple[float, ...]
    first_order: tuple[tuple[float, ...], ...]
    total_effect: tuple[tuple[float, ...], ...]


def _supports(surrogate, selected, work):
    size = len(surrogate.terms)
    if size * (size + 1) // 2 * max(1, len(selected)) > work.pair_checks:
        raise InterpolationLimit('surrogate moment pair budget exceeded')
    for i, left in enumerate(surrogate.terms):
        for j in range(i + 1):
            right = surrogate.terms[j]
            actual = tuple(overlap(a, b) if axis in selected else a.mass * b.mass
                           for axis, (a, b) in enumerate(zip(left.axes, right.axes)))
            centered = prod(actual) - left.mean * right.mean
            if centered:
                yield float(centered), left.coefficients, right.coefficients, i == j


def _axis_set(surrogate, retain):
    dimension = len(surrogate.box.limits)
    selected = frozenset(range(dimension) if retain is None else retain)
    if any(type(axis) is not int or not 0 <= axis < dimension for axis in selected):
        raise ValueError('unknown projected axis')
    return selected


def surrogate_covariance(surrogate, retain=None, *, work=InterpolationWork()):
    """Covariance of conditional means under the uniform distribution on the box."""
    selected = _axis_set(surrogate, retain)
    size = surrogate.components
    term_pairs = len(surrogate.terms) * (len(surrogate.terms) + 1) // 2
    if term_pairs * size * size > work.pair_checks:
        raise InterpolationLimit('surrogate covariance output budget exceeded')
    supports = tuple(_supports(surrogate, selected, work)) if selected else ()
    rows = []
    for a in range(size):
        row = []
        for b in range(size):
            value = fsum(weight * (left[a] * right[b] + (0.0 if diagonal else right[a] * left[b]))
                         for weight, left, right, diagonal in supports)
            row.append(max(0.0, value) if a == b else value)
        rows.append(tuple(row))
    return tuple(rows)


def surrogate_sensitivity(surrogate, *, work=InterpolationWork()):
    """Return first and total Sobol indices for the fitted interpolant."""
    full = _axis_set(surrogate, None)
    size = len(surrogate.terms)
    needed = size * (size + 1) // 2 * (1 + 2 * len(full)) * max(surrogate.components, len(full))
    if needed > work.pair_checks:
        raise InterpolationLimit('surrogate sensitivity pair budget exceeded')

    def variances(axes):
        supports = tuple(_supports(surrogate, axes, work)) if axes else ()
        return tuple(max(0.0, fsum(w * left[c] * right[c] * (1 if diagonal else 2)
                                    for w, left, right, diagonal in supports))
                     for c in range(surrogate.components))

    def ratio(value, scale):
        return min(1.0, max(0.0, value / scale)) if scale else 0.0

    variance = variances(full)
    first, total = [], []
    for axis in sorted(full):
        own = variances({axis})
        opposite = variances(full - {axis})
        first.append(tuple(ratio(value, scale) for value, scale in zip(own, variance)))
        total.append(tuple(ratio(scale - other, scale) for other, scale in zip(opposite, variance)))
    return Sensitivity(variance, tuple(first), tuple(total))
