"""Integrate centered surrogate products and decompose axis sensitivity."""
import sys
from dataclasses import dataclass
from fractions import Fraction
from math import inf
from .hat_basis import overlap
from .interpolation import InterpolationLimit, InterpolationWork


@dataclass(frozen=True, slots=True)
class Sensitivity:
    variance: tuple[float, ...]
    first_order: tuple[tuple[float, ...], ...]
    total_effect: tuple[tuple[float, ...], ...]


def _axis_set(surrogate, retain):
    dimension = len(surrogate.box.limits)
    selected = frozenset(range(dimension) if retain is None else retain)
    if any(type(axis) is not int or not 0 <= axis < dimension for axis in selected):
        raise ValueError('unknown projected axis')
    return selected


def _active(term):
    """Axes on which the basis function varies; a constant hat carries no surplus."""
    return frozenset(axis for axis, hat in enumerate(term.axes) if not hat.constant)


def _negligible(surrogate):
    """Flag terms that are pure roundoff for every output component.

    Hierarchical fitting subtracts values of comparable size, so an exactly
    separable function can leave a few ulps of noise in the coefficients of its
    interaction terms and in otherwise empty single-axis terms.  Those
    residuals carry no representable effect, so they are not charged against the
    pair budget; charging them would let a unit change of an additive surrogate
    exceed the sum of its one-axis allowances.

    They are still integrated exactly below, so the reported moments keep
    matching the fitted coefficients.  A term is flagged only when all of its
    coefficients sit at roundoff level for their own component, measured
    against that component's largest coefficient magnitude, so the test is
    independent of output units.  A genuinely weak axis or weak component keeps
    every coefficient: its contribution is then of the same order as the
    variation it belongs to, not a rounding residual of a larger cancelling
    sum.
    """
    magnitude = [0.0] * surrogate.components
    for term in surrogate.terms:
        for c, value in enumerate(term.coefficients):
            if abs(value) > magnitude[c]:
                magnitude[c] = abs(value)
    threshold = 8 * sys.float_info.epsilon
    return tuple(not any(term.coefficients) or all(
        abs(value) <= threshold * magnitude[c]
        for c, value in enumerate(term.coefficients))
        for term in surrogate.terms)


def _floats(value):
    try:
        return float(value)
    except OverflowError:
        return inf if value > 0 else -inf


def _pairs(surrogate, selected, limit, units, message):
    """Yield contributing centred pairs with their exact weights.

    A pair contributes only if both terms vary together on a retained axis.
    Every other pair integrates to an exact zero: one term is constant on every
    shared axis, so the centred overlap vanishes.

    The budget is charged only for pairs whose terms carry a representable
    coefficient (see ``_negligible``); such pairs are the ones that describe the
    fitted interaction structure.  A multi-axis additive surrogate then costs
    exactly the sum of its one-axis blocks instead of the dense tensor-product
    pair count, and a unit change of its output cannot create extra charges out
    of rounding noise.  Pairs involving roundoff-only terms are still
    integrated, so the reported moments match the stored coefficients exactly.
    """
    terms = surrogate.terms
    dimension = len(surrogate.box.limits)
    active = tuple(_active(term) for term in terms)
    negligible = _negligible(surrogate)
    selected = frozenset(selected)
    charged = 0
    for i, left in enumerate(terms):
        left_active = active[i]
        for j in range(i + 1):
            right = terms[j]
            shared = left_active & active[j]
            if not shared & selected:
                continue
            if not negligible[i] and not negligible[j]:
                charged += units(len(shared))
                if charged > limit:
                    raise InterpolationLimit(message)
            masses = tuple(a.mass * b.mass for a, b in zip(left.axes, right.axes))
            overlapping = {axis: overlap(left.axes[axis], right.axes[axis]) for axis in shared}
            selected_mean = Fraction(1)
            selected_actual = Fraction(1)
            for axis in selected:
                selected_mean *= masses[axis]
                selected_actual *= overlapping[axis] if axis in shared else masses[axis]
            outside = Fraction(1)
            for axis in range(dimension):
                if axis not in selected:
                    outside *= masses[axis]
            weight = (selected_actual - selected_mean) * outside
            if weight:
                yield weight, i, j, i == j, shared, overlapping, masses


def _coefficients(surrogate):
    return tuple(tuple(Fraction(value) for value in term.coefficients)
                 for term in surrogate.terms)


def surrogate_covariance(surrogate, retain=None, *, work=InterpolationWork()):
    """Covariance of conditional means under the uniform distribution on the box."""
    selected = _axis_set(surrogate, retain)
    size = surrogate.components
    if not selected:
        # Nothing is retained, so every conditional mean is constant and the
        # covariance is exactly zero; the usual output budget still applies.
        term_pairs = len(surrogate.terms) * (len(surrogate.terms) + 1) // 2
        if term_pairs * size * size > work.pair_checks:
            raise InterpolationLimit('surrogate covariance output budget exceeded')
        return tuple((0.0,) * size for _ in range(size))
    pairs = _pairs(surrogate, selected, work.pair_checks,
                   lambda shared: size * size,
                   'surrogate covariance output budget exceeded')
    coefficients = _coefficients(surrogate)
    rows = [[Fraction(0) for _ in range(size)] for _ in range(size)]
    for weight, i, j, diagonal, _, _, _ in pairs:
        left, right = coefficients[i], coefficients[j]
        for a in range(size):
            for b in range(size):
                value = left[a] * right[b]
                if not diagonal:
                    value += right[a] * left[b]
                if value:
                    rows[a][b] += weight * value
    result = []
    for a, row in enumerate(rows):
        result.append(tuple(0.0 if a == b and value <= 0 else _floats(value)
                            for b, value in enumerate(row)))
    return tuple(result)


def surrogate_sensitivity(surrogate, *, work=InterpolationWork()):
    """Return first and total Sobol indices for the fitted interpolant."""
    dimension = len(surrogate.box.limits)
    components = surrogate.components
    selected = frozenset(range(dimension))
    pairs = _pairs(surrogate, selected, work.pair_checks,
                   lambda shared: components * (1 + shared),
                   'surrogate sensitivity pair budget exceeded')
    coefficients = _coefficients(surrogate)
    variance = [Fraction(0)] * components
    first = [[Fraction(0)] * components for _ in range(dimension)]
    total = [[Fraction(0)] * components for _ in range(dimension)]
    for weight, i, j, diagonal, shared, overlapping, masses in pairs:
        left, right = coefficients[i], coefficients[j]
        factor = 1 if diagonal else 2
        for axis in shared:
            difference = overlapping[axis] - masses[axis]
            # The first-order weight marginalises every other axis; the total
            # effect keeps the overlapping contribution of the remaining axes.
            # Both are accumulated directly, so the weak axis never appears as
            # the difference of two nearly equal variances.
            first_weight = difference
            total_weight = difference
            for other, mass in enumerate(masses):
                if other == axis:
                    continue
                first_weight *= mass
                total_weight *= overlapping[other] if other in shared else mass
            for c in range(components):
                value = factor * left[c] * right[c]
                if value:
                    first[axis][c] += first_weight * value
                    total[axis][c] += total_weight * value
        for c in range(components):
            value = factor * left[c] * right[c]
            if value:
                variance[c] += weight * value

    scales = [value if value > 0 else Fraction(0) for value in variance]

    def ratio(value, scale):
        if not scale or value <= 0:
            return 0.0
        if value >= scale:
            return 1.0
        return float(value / scale)

    first_order = tuple(tuple(ratio(value, scale) for value, scale in zip(first[axis], scales))
                        for axis in range(dimension))
    total_effect = tuple(tuple(ratio(value, scale) for value, scale in zip(total[axis], scales))
                         for axis in range(dimension))
    return Sensitivity(tuple(_floats(value) for value in scales), first_order, total_effect)
