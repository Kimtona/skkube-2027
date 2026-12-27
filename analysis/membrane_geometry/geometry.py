"""Coordinate-only geometry. Units are Å and degrees.

Planes represent a declared extracellular surface, not a lipid simulation.
Normals point from each cell into extracellular space.
"""
from dataclasses import dataclass
import numpy as np

EPS = 1e-10


def vector(value):
    a = np.asarray(value, dtype=float)
    if a.shape != (3,) or not np.all(np.isfinite(a)):
        raise ValueError("Expected a finite three-dimensional vector")
    return a


def unit(value):
    a = vector(value)
    norm = np.linalg.norm(a)
    if norm < EPS:
        raise ValueError("Zero-length direction")
    return a / norm


@dataclass(frozen=True)
class Transform:
    # Column-vector convention: x_target = R @ x_reference + t.
    rotation: np.ndarray
    translation: np.ndarray
    rmsd: float

    def point(self, point):
        return self.rotation @ vector(point) + self.translation

    def direction(self, direction):
        return unit(self.rotation @ unit(direction))


def rigid_fit(reference, target):
    """Least-squares proper rigid transform on explicit matched coordinates."""
    x, y = np.asarray(reference, float), np.asarray(target, float)
    if x.shape != y.shape or x.ndim != 2 or x.shape[1] != 3 or len(x) < 3:
        raise ValueError("At least three matched 3D points are required")
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
        raise ValueError("Non-finite matched coordinates")
    xc, yc = x - x.mean(axis=0), y - y.mean(axis=0)
    if np.linalg.matrix_rank(xc) < 2 or np.linalg.matrix_rank(yc) < 2:
        raise ValueError("Matched coordinates must not be collinear")
    u, _, vt = np.linalg.svd(xc.T @ yc)
    correction = np.eye(3)
    correction[-1, -1] = 1 if np.linalg.det(vt.T @ u.T) >= 0 else -1
    rotation = vt.T @ correction @ u.T
    translation = y.mean(axis=0) - rotation @ x.mean(axis=0)
    residual = (x @ rotation.T + translation) - y
    return Transform(rotation, translation, float(np.sqrt(np.mean(np.sum(residual**2, axis=1)))))


@dataclass(frozen=True)
class Plane:
    point: np.ndarray
    normal: np.ndarray

    def __post_init__(self):
        object.__setattr__(self, "point", vector(self.point))
        object.__setattr__(self, "normal", unit(self.normal))

    def signed_height(self, point):
        return float(np.dot(vector(point) - self.point, self.normal))

    def project(self, point):
        p = vector(point)
        return p - self.signed_height(p) * self.normal

    def transformed(self, fit):
        return Plane(fit.point(self.point), fit.direction(self.normal))


def measure(b_plane, t_plane, b_anchor, t_anchor):
    """Report anchor distance, opposing-normal angle, and a *local* signed gap.

    The local gap projects the difference between anchor projections onto the
    bisector of opposed normals. Tilted infinite planes have no unique spacing.
    A same-direction pair has no opposed-normal bisector and yields no gap.
    """
    b, t = vector(b_anchor), vector(t_anchor)
    q_b, q_t = b_plane.project(b), t_plane.project(t)
    delta = q_t - q_b
    n_b, n_t = b_plane.normal, t_plane.normal
    opposition = float(np.clip(np.dot(n_b, -n_t), -1, 1))
    angle = float(np.degrees(np.arccos(opposition)))
    height_b = float(np.dot(delta, n_b))
    height_t = float(np.dot(-delta, n_t))
    facing = bool(height_b > EPS and height_t > EPS)
    bisector = n_b - n_t
    gap = float(np.dot(delta, unit(bisector))) if np.linalg.norm(bisector) > EPS else None
    # Treat only numerically parallel, oppositely oriented planes as parallel;
    # no biological angular threshold is implied.
    parallel = bool(np.linalg.norm(n_b + n_t) <= 1e-7)
    return {
        "anchor_distance_A": float(np.linalg.norm(t-b)),
        "surface_anchor_distance_A": float(np.linalg.norm(delta)),
        "opposing_normal_angle_deg": angle,
        "b_to_t_signed_height_A": height_b,
        "t_to_b_signed_height_A": height_t,
        "local_facing": facing,
        "local_projected_gap_A": gap,
        "parallel_plane_gap_A": gap if parallel and facing else None,
        "b_surface_anchor": q_b.tolist(),
        "t_surface_anchor": q_t.tolist(),
    }


def behind_surface(plane, points, tolerance_A):
    """Count selected extracellular atom centers behind the declared plane.

    This is a half-space diagnostic, not a molecular clash or lipid simulation.
    """
    xyz = np.asarray(points, float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or len(xyz) == 0 or not np.all(np.isfinite(xyz)):
        raise ValueError("Expected nonempty finite extracellular coordinates")
    tol = float(tolerance_A)
    if not np.isfinite(tol) or tol < 0:
        raise ValueError("tolerance_A must be finite and nonnegative")
    signed = (xyz - plane.point) @ plane.normal
    return {"n_atoms": len(xyz), "behind_surface_count": int(np.sum(signed < -tol)),
            "minimum_signed_height_A": float(signed.min()), "tolerance_A": tol}
