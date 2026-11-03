"""Prototype: cross-only two-particle energy with exact CIC gradient."""
from __future__ import annotations

import math

import numpy as np

from config import SimConfig
from pm import PMBox
from bulk import BulkSolver
import stage3


def cic_gradient(box, u, x=None):
    if x is None:
        x = box.x
    n = box.n
    xg = np.mod(x, box.L) / box.dx
    i = np.floor(xg).astype(np.int64)
    f = xg - i
    g = np.zeros((x.shape[0], 3))
    for dx_ in (0, 1):
        for dy_ in (0, 1):
            for dz_ in (0, 1):
                s = (dx_, dy_, dz_)
                w = np.ones(x.shape[0])
                for a in range(3):
                    w *= np.where(s[a], f[:, a], 1.0 - f[:, a])
                idx = ((i[:, 0] + dx_) % n) * n * n + \
                      ((i[:, 1] + dy_) % n) * n + \
                      ((i[:, 2] + dz_) % n)
                for a in range(3):
                    wd = np.ones(x.shape[0])
                    for b in range(3):
                        if b == a:
                            continue
                        wd *= np.where(s[b], f[:, b], 1.0 - f[:, b])
                    wd *= (1.0 if s[a] else -1.0) / box.dx
                    g[:, a] += wd * u.reshape(-1)[idx]
    return -g


def run(dt, T=2.0, central=False):
    cfg = SimConfig(grid=64, nside=2, G=0.25)
    A = PMBox(cfg, 1)
    B = PMBox(cfg, 2)
    A.green_rff[:] = 0.0
    B.green_rff[:] = 0.0
    A.m = 1.0
    B.m = 1.0
    A.x = np.array([[0.375, 0.5, 0.5]])
    B.x = np.array([[0.625, 0.5, 0.5]])
    A.v = np.zeros_like(A.x)
    B.v = np.zeros_like(B.x)
    bulk = BulkSolver(64, cfg.dx, 16, 0.3, 3.0, G=0.25, gamma=1.0,
                      pad_efolds=6.0)

    def fields():
        rA = stage3.deposit_mass(A)
        rB = stage3.deposit_mass(B)
        uAB = bulk.field(rB, src="B", dst="A")
        uBA = bulk.field(rA, src="A", dst="B")
        if central:
            aA = A.gather_positions(bulk.accel_field(uAB))
            aB = B.gather_positions(bulk.accel_field(uBA))
        else:
            aA = cic_gradient(A, uAB)
            aB = cic_gradient(B, uBA)
        U = 0.5 * (float(np.sum(rA * uAB)) + float(np.sum(rB * uBA)))
        return aA, aB, U

    aA, aB, U = fields()
    F = float(np.linalg.norm(aA[0]))
    v = math.sqrt(F * 0.25 / 2.0)
    A.v = np.array([[0.0, -v, 0.0]])
    B.v = np.array([[0.0, v, 0.0]])

    n = int(round(T / dt))
    E = 0.5 * A.m * float(np.sum(A.v ** 2)) + 0.5 * B.m * float(np.sum(B.v ** 2)) + U
    E0 = E
    scale = 0.5 * A.m * float(np.sum(A.v ** 2)) + 0.5 * B.m * float(np.sum(B.v ** 2)) + abs(U)
    mx = 0.0
    for _ in range(n):
        A.v += 0.5 * dt * aA
        B.v += 0.5 * dt * aB
        A.x = np.mod(A.x + dt * A.v, 1.0)
        B.x = np.mod(B.x + dt * B.v, 1.0)
        aA, aB, U = fields()
        A.v += 0.5 * dt * aA
        B.v += 0.5 * dt * aB
        E = 0.5 * A.m * float(np.sum(A.v ** 2)) + 0.5 * B.m * float(np.sum(B.v ** 2)) + U
        mx = max(mx, abs(E - E0))
    return F, v, mx / scale, mx, scale


for central in (False, True):
    print("central" if central else "exact cic")
    for dt in (0.02, 0.01, 0.005):
        print(dt, run(dt, T=1.0, central=central))
