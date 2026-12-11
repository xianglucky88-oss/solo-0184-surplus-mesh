"""Honor exact point identities and check batch output cardinality and order."""
from .vector import components

def evaluate(function, domain, keys, batch):
    return evaluate_points(function, tuple(domain.point(key) for key in keys), batch)

def evaluate_points(function, points, batch):
    results = tuple(function(points)) if batch else tuple(function(point) for point in points)
    if len(results) != len(points):
        raise ValueError('integrand batch cardinality mismatch')
    return tuple(components(value) for value in results)
