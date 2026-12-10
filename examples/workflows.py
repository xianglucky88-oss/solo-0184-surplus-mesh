"""Reproducible examples for sparse quadrature of deterministic functions."""
from fractions import Fraction
from math import isclose
from surplusmesh import (Box, Budget, EvaluationLimit, Stop, adaptive, build_grid, convergence, grid_audit,
                         integrate, integrate_pieces, level_profile, level_set, moment_integrand,
                         normalized_moments, replay, section, split_box, transformed)


def mixed_moment():
    """Recover a two-axis mixed polynomial from exact symbolic node weights."""
    grid = build_grid(level_set((1, 1), 2), 2)
    moment = grid_audit(grid, (2, 3))
    assert moment['total_weight'] == 1 and moment['moment'] == moment['analytic'] == Fraction(1, 12)
    return moment


def affine_volume():
    """Scale signed vector components using the physical integration volume."""
    domain = Box(((1, 3), (-2, 2)))
    grid = build_grid(((0, 0),), 2)
    result, calls = integrate(grid, domain, lambda p: (1, p[0], p[1]))
    assert result == (8, 16, 0) and calls == 1
    return result, calls


def cached_levels():
    """Refine nested rules while accounting for each new physical evaluation."""
    box = Box(((0, 1),))
    levels = [level_set((1,), depth) for depth in (0, 1, 2)]
    records = convergence(box, lambda p: p[0] ** 4, levels)
    assert [count for _, count, _ in records] == [1, 2, 2]
    assert abs(records[-1][0][0] - 1 / 5) < abs(records[0][0][0] - 1 / 5)
    return records


def adaptive_replay():
    """Replay accepted adaptive terms from a clean exact grid and compare values."""
    box = Box(((0, 1), (0, 1)))
    def evaluate(p):
        return p[0] ** 4 * p[1] ** 2 + p[1]
    result = adaptive(box, evaluate, tolerance=1e-7, caps=(5, 5), index_limit=32)
    fixed, delta, calls = replay(result, box, evaluate, Budget())
    assert abs(delta[0]) < 1e-13 and abs(fixed[0] - (1 / 15 + .5)) < 1e-5
    assert calls <= result.evaluations and level_profile(result)
    return result.stop, result.indicator, result.evaluations, fixed


def vector_callbacks():
    """Compare point and ordered batch evaluation of the same vector function."""
    domain = Box(((0, 1), (0, 1)))
    grid = build_grid(level_set((1, 1), 1), 2)
    def evaluate(p):
        return p[0] * p[1], p[0] - p[1]
    point = integrate(grid, domain, evaluate)
    batched = integrate(grid, domain, lambda points: [evaluate(p) for p in points], batch=True)
    assert point == batched and isclose(point[0][0], .25) and abs(point[0][1]) < 1e-15
    return batched


def conditional_section():
    """Fix interior coordinates and integrate the surviving physical axis."""
    box = Box(((0, 2), (1, 3), (0, 1)))
    projected, evaluate = section(box, lambda p: p[0] + p[1] * p[2], {0: 1, 2: .5})
    result, calls = integrate(build_grid(((0,),), 1), projected, evaluate)
    assert isclose(result[0], 4) and calls == 1
    return result


def density_moments():
    """Compute mass, mean and variance of a triangular one-dimensional density."""
    box = Box(((0, 1),))
    moments, _ = integrate(build_grid(((0,), (1,)), 1), box, moment_integrand(lambda p: 2*p[0], 0))
    mass, mean, variance = normalized_moments(moments)
    assert isclose(mass, 1) and isclose(mean, 2 / 3) and isclose(variance, 1 / 18)
    return mass, mean, variance


def domain_map():
    """Integrate through a nonlinear map with its explicit absolute Jacobian."""
    box = Box(((0, 1),))
    mapped = transformed(lambda p: p[0], lambda p: ((p[0] ** 2,), 2 * p[0]))
    value, _ = integrate(build_grid(((0,), (1,)), 1), box, mapped)
    assert isclose(value[0], 0.5)
    return value


def split_domain():
    """Add all piece estimates with exactly one physical volume factor per piece."""
    domain = Box(((0, 2), (0, 1)))
    grid = build_grid(((0, 0),), 2)
    pieces = split_box(domain, 0, (.25, 1.5))
    value, calls = integrate_pieces(grid, pieces, lambda p: p[0] * p[1])
    assert isclose(value[0], 1) and calls == 3
    return value, calls


def exhausted_frontier():
    """Distinguish a measured estimate with remaining candidates from a full refusal."""
    domain = Box(((0, 1),))
    result = adaptive(domain, lambda p: p[0] ** 4, budget=Budget(evaluations=1))
    assert result.stop == Stop.EVALUATIONS and result.evaluations == 1 and result.skipped_frontier
    try:
        integrate(build_grid(((0,), (1,)), 1), domain, lambda p: p[0], Budget(evaluations=2))
    except EvaluationLimit:
        return result.stop, result.skipped_frontier
    raise AssertionError('oversized fixed operator was evaluated')


def downward_closure():
    """Refuse a mixed-level grid whose one-axis predecessors are absent."""
    try:
        build_grid(((0, 0), (1, 1)), 2)
    except ValueError as error:
        return str(error)
    raise AssertionError('accepted a grid missing parent indices')



def _interaction(point):
    x, y = point
    return x + 2 * y + x * y


def surrogate_values():
    from surplusmesh import Box, interpolate, level_set

    box = Box(((1, 3), (2, 6)))
    approximation = interpolate(box, _interaction, level_set((1, 1), 2, (1, 1)))
    query = (1.4, 5.5)
    value, = approximation.evaluate(query)
    assert abs(value - _interaction(query)) < 1e-12
    assert all(abs(a - b) < 1e-12 for a, b in zip(approximation.gradient(query)[0], (6.5, 3.4)))
    return value, approximation.gradient(query), approximation.integral()


def adaptive_surplus():
    from surplusmesh import Box, adaptive_interpolate

    calls = []

    def evaluate(point):
        calls.append(point)
        return abs(point[0] - .25)

    result = adaptive_interpolate(Box(((0, 1),)), evaluate, 1e-12, caps=(4,))
    assert len(calls) == len(set(calls)) == result.surrogate.evaluations
    assert abs(result.surrogate.evaluate((.1,))[0] - .15) < 1e-12
    return result.stop, result.surrogate.evaluations, result.surrogate.integral()


def conditional_surrogate():
    from surplusmesh import Box, interpolate, level_set

    approximation = interpolate(Box(((0, 1),) * 2), _interaction, level_set((1, 1), 2, (1, 1)))
    fixed, = approximation.conditional_mean({1: .8})
    assert abs(fixed - 2.5) < 1e-12
    return fixed, approximation.mean()


def surrogate_variance():
    from surplusmesh import Box, interpolate, level_set, surrogate_covariance, surrogate_sensitivity

    def evaluate(point):
        x, y = (2 * u - 1 for u in point)
        return x * y, x + y

    approximation = interpolate(Box(((0, 1),) * 2), evaluate, level_set((1, 1), 2, (1, 1)))
    covariance = surrogate_covariance(approximation)
    effects = surrogate_sensitivity(approximation)
    assert abs(covariance[0][0] - 1 / 9) < 1e-12 and abs(covariance[1][1] - 2 / 3) < 1e-12
    assert abs(effects.first_order[0][0]) < 1e-12 and abs(effects.total_effect[0][0] - 1) < 1e-12
    return covariance, effects.first_order, effects.total_effect

WORKFLOWS = (mixed_moment, affine_volume, cached_levels, adaptive_replay, vector_callbacks,
             conditional_section, density_moments, domain_map, split_domain, exhausted_frontier, downward_closure)

WORKFLOWS += (surrogate_values, adaptive_surplus, conditional_surrogate, surrogate_variance,)

def main():
    from argparse import ArgumentParser
    choices = {workflow.__name__.replace('_', '-'): workflow for workflow in WORKFLOWS}
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('workflow', choices=(*choices, 'all'), default='all', nargs='?')
    selected = parser.parse_args().workflow
    cases = choices if selected == 'all' else {selected: choices[selected]}
    for label, run in cases.items():
        print(label, run())


if __name__ == '__main__':
    main()
