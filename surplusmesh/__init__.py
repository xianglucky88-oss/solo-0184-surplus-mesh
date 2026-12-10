"""Deterministic sparse quadrature and auditable adaptive evaluation."""
from .adaptive import adaptive
from .anisotropy import level_set
from .audit_grid import grid_audit
from .budget import Budget, EvaluationLimit
from .comparison import replay
from .convergence import convergence
from .domain import Box
from .grid import build_grid, integrate
from .level_profile import level_profile
from .marginal import section
from .moments import moment_integrand, normalized_moments
from .piecewise import integrate_pieces
from .splitbox import split_box
from .status import Stop
from .transform import transformed

from .adaptive_interpolation import adaptive_interpolate
from .interpolation import InterpolationLimit, InterpolationWork, interpolate
from .surrogate_moments import surrogate_covariance, surrogate_sensitivity
