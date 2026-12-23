# -*- coding: utf-8 -*-
"""
Anderson acceleration of fixed-point problems x = g(x), shared by the turbine models (2026-12-23, Basile: moved out of
AxialTurbineMeanLineDesign, code unchanged).
"""

import numpy as np


class AndersonMixer:
    """
    Anderson acceleration (type-I) for fixed-point problems x = g(x).
    Designed for small vectors (here: 2D). Stable and fast.
    """
    def __init__(self, m=2, beta=0.5, damping=0.3, reg=1e-10):
        self.m = int(m)            # history size
        self.beta = float(beta)    # relaxation on AA step
        self.damping = float(damping)  # fallback Picard damping
        self.reg = float(reg)      # Tikhonov regularization
        self.reset()

    def reset(self):
        self.x_hist = []
        self.f_hist = []
        self.k = 0

    def step(self, xk, gk):
        """Return next iterate given x_k and g(x_k)."""
        fk = gk - xk

        # first step: simple damped Picard
        if self.k == 0:
            x_next = (1.0 - self.damping) * xk + self.damping * gk
            self.x_hist = [xk.copy()]
            self.f_hist = [fk.copy()]
            self.k = 1
            return x_next

        # build ΔF and ΔX columns from last m steps
        x_stack = self.x_hist[-self.m:] + [xk]
        f_stack = self.f_hist[-self.m:] + [fk]
        dF_cols, dX_cols = [], []
        for j in range(1, len(f_stack)):
            dF_cols.append(f_stack[j] - f_stack[j-1])
            dX_cols.append(x_stack[j] - x_stack[j-1])

        if not dF_cols:  # safety
            return (1.0 - self.damping) * xk + self.damping * gk

        dF = np.column_stack(dF_cols)
        dX = np.column_stack(dX_cols)

        # solve (dF^T dF + reg I) alpha = dF^T f_k
        AtA = dF.T @ dF
        rhs = dF.T @ fk
        AtA.flat[::AtA.shape[0] + 1] += self.reg  # regularize

        try:
            alpha = np.linalg.solve(AtA, rhs)
            x_aa = gk - dX @ alpha               # AA-I formula
            x_next = (1.0 - self.beta) * gk + self.beta * x_aa
        except np.linalg.LinAlgError:
            x_next = (1.0 - self.damping) * xk + self.damping * gk

        # update history
        self.x_hist.append(xk.copy())
        self.f_hist.append(fk.copy())
        if len(self.x_hist) > self.m + 1:
            self.x_hist = self.x_hist[-(self.m+1):]
            self.f_hist = self.f_hist[-(self.m+1):]
        self.k += 1
        return x_next
