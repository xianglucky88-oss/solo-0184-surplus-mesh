"""Integrate density mass and raw coordinate moments in one vector."""
from math import isfinite

def moment_integrand(density, axis):
    if type(axis) is not int or axis < 0:
        raise ValueError('invalid moment axis')
    def evaluate(point):
        value = density(point)
        if not isfinite(value) or value < 0:
            raise ValueError('density must be finite and nonnegative')
        x = point[axis]
        return value, value * x, (value * x) * x
    return evaluate

def normalized_moments(values):
    mass, first, second = values
    if mass <= 0:
        raise ValueError('nonpositive integrated mass')
    mean = first / mass
    variance = second / mass - mean * mean
    if variance < -1e-12 * max(mean * mean, abs(second / mass)):
        raise ArithmeticError('quadrature produced negative variance')
    return mass, mean, max(0.0, variance)
