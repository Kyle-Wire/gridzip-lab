"""Rollout terms (Protocol 45G, 10 Dec 2026): how a step-forward model's error grows with lead time.

Kyle (10 Dec 2026) asked how teacher forcing, diffusion forcing and related training recipes from image and video
generation apply to SPARC's emulators and the hazard world model. Those recipes all treat one fault: a model that is
trained on true past states but run on its own past outputs. These terms let the compressor say which kind of growth a
model's error shows, because each kind points at a different fix. Conventions: `lead` is the number of model steps (or
hours) since the start; the residual is the model's error at that lead (a distance, an RMSE, or a signed miss), one row
per (start, lead). Code residuals as AR(1) along each start (`prev=`) and judge with a group-aware null (groups =
starts), as Protocol 37 found for any grouped table.

Sources (opened 10 Dec 2026): Brandstetter, Worrall & Welling 2022 (arXiv 2202.03376: the solver sees its own pushed-
forward outputs, not the training distribution; pushforward trick); Lippe et al. 2023 PDE-Refiner (arXiv 2308.05732:
long rollouts fail through neglected low-amplitude components; pushforward did not help there); Chen et al. 2024
Diffusion Forcing (arXiv 2407.01392: independent noise level per token); Huang et al. 2025 Self Forcing
(arXiv 2506.08009: train on the model's own rollouts); Park et al. 2026 Atlas (arXiv 2612.12474: teacher forcing beat
diffusion forcing at matched compute; sliding-window rollouts drift, keyframes-then-infill hold).
"""
import numpy as np

from .engine import Term


def _L(c): return np.asarray(c["lead"], np.float64)


ROLLOUT_TERMS = [
    Term("drift", "rollout", "b · L",
         "the error grows by the same amount every step: a steady bias in each step (fix the mean, or conserve the "
         "quantity; a training recipe will not remove it)", ("lead",), lambda c: _L(c), group="growth"),
    Term("walk", "rollout", "b · sqrt(L)",
         "the error grows like a random walk: step errors are independent and do not feed back (an ensemble or "
         "averaging helps; rollout training buys little)", ("lead",), lambda c: np.sqrt(_L(c)), group="growth"),
    Term("feedback", "rollout", "b · (exp(L / τ) − 1)",
         "the error grows on itself, doubling every 0.69 τ: the model's own outputs push it off the states it was "
         "trained on, or the physics is chaotic (train on rollouts or noised inputs; compare τ with the reference's)",
         ("lead",), lambda c: (lambda tau: np.expm1(np.minimum(_L(c) / tau, 50.0))), family=(0.5, 400.0, True),
         group="growth", unit="steps"),
    Term("saturate", "rollout", "b · (1 − exp(−L / τ))",
         "the error rises fast and then levels off: after about 2 τ the model has lost the start and sits at its own "
         "climate (nothing a training recipe fixes; shorten the lead or add fresh observations)", ("lead",),
         lambda c: (lambda tau: -np.expm1(-_L(c) / tau)), family=(0.5, 400.0, True), group="growth", unit="steps"),
    Term("accel", "rollout", "b · L²",
         "the error grows with the square of lead: a bias in a rate (a speed or a flux), integrated twice", ("lead",),
         lambda c: _L(c) ** 2, group="growth"),
    Term("through", "rollout", "b · cumulative throughput",
         "the error follows how much water (or heat, or fuel) has passed, not the clock: a books problem, fix by "
         "predicting exchanges between cells so the total is conserved", ("through",), lambda c: np.asarray(c["through"], np.float64)),
]
