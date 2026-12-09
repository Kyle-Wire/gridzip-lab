"""Grid terms (Protocol 30, 9 Dec 2026): how a model's error can follow the shape and orientation of its cells.

Kyle (9 Dec 2026) asked whether square cells are the right shape for every SPARC engine. These terms let the
compressor say whether a model's misses line up with its grid instead of with physics. Conventions: θ is the angle
between the flow (fire heading, channel axis, wind) and the grid's first axis, radians; residual r is the model's
relative error (model / exact - 1) or the library's usual residual for the case.

Sources (opened 9 Dec 2026): Sullivan 2009 review (arXiv 0706.4130), Ball & Guertin 1992 and Trunfio 2004 via that
review (square lattices draw angular fires, hexagons remove the square's spurious symmetries); HEC-RAS face alignment
(ras-commander flowline refinement page: aligned faces cut cross-channel momentum diffusion); Chen et al. on lattice
isotropy (arXiv 0709.1464: D3Q19 is 4th-order isotropic, enough for isothermal Navier-Stokes).
"""
import numpy as np

from .engine import Term


def _v(c, k): return np.asarray(c[k], np.float64)


GRID_TERMS = [
    Term("square_aniso", "grid", "b · cos 4θ (+ sin 4θ)",
         "the error repeats every 90 degrees: square-cell anisotropy (4-fold symmetry of the lattice)", ("theta",),
         lambda c: np.c_[np.cos(4 * _v(c, "theta")), np.sin(4 * _v(c, "theta"))], group="lattice"),
    Term("hex_aniso", "grid", "b · cos 6θ (+ sin 6θ)",
         "the error repeats every 60 degrees: hexagonal-cell anisotropy", ("theta",),
         lambda c: np.c_[np.cos(6 * _v(c, "theta")), np.sin(6 * _v(c, "theta"))], group="lattice"),
    Term("off_axis", "grid", "b · |sin 2θ|",
         "the error grows as the flow leaves the grid axes (largest at 45 degrees): staircase or zig-zag paths",
         ("theta",), lambda c: np.abs(np.sin(2 * _v(c, "theta"))), group="orient"),
    Term("near_axis", "grid", "b · [0 < θ mod 90° < 20°]",
         "the error peaks just off a grid axis: a thin feature at a shallow angle smears across one row of cells",
         ("theta",), lambda c: ((np.degrees(_v(c, "theta")) % 90 > 1) & (np.degrees(_v(c, "theta")) % 90 < 20)).astype(float),
         group="orient"),
    Term("resolution", "grid", "b · 1 / N",
         "the error falls with the number of cells across the feature (flank width, channel width): first-order "
         "convergence, a resolution problem rather than a shape problem", ("n_cells",), lambda c: 1.0 / np.maximum(_v(c, "n_cells"), 0.5)),
    Term("staircase", "grid", "b · |sin 2θ| / N",
         "staircase loss: off-axis and few cells across, both together (walls drawn as steps of whole cells)",
         ("theta", "n_cells"), lambda c: np.abs(np.sin(2 * _v(c, "theta"))) / np.maximum(_v(c, "n_cells"), 0.5)),
    Term("stencil_gap", "grid", "b · gap / (π / k)",
         "the flow runs between the directions a cell can pass fire or water to (gap = angle to the nearest stencil "
         "direction, k directions): the error of a fixed-direction (cellular or shortest-path) model", ("gap", "k_dirs"),
         lambda c: _v(c, "gap") / (np.pi / _v(c, "k_dirs"))),
    Term("courant_frac", "grid", "b · Σ_axes f(1 − f), f = fractional cells moved per step",
         "semi-Lagrangian linear interpolation smears by f(1-f) per axis per step: a time-step/direction bias",
         ("frac_x", "frac_y"), lambda c: _v(c, "frac_x") * (1 - _v(c, "frac_x")) + _v(c, "frac_y") * (1 - _v(c, "frac_y"))),
]
