"""Prototype: bandlimited (spectral-delta) two-particle cross energy."""
from __future__ import annotations

import math

import numpy as np

from config import SimConfig
from bulk import BulkSolver


N = 48
DX = 1.0 / N
F = np.fft.fftfreq(N) * N
KX, KY, KZ = np.meshgrid(F, F, F, indexing="ij")
K2 = (2 * math.pi) ** 2 * (KX ** 2 + KY ** 2 + KZ ** 2)
KX = 2 * math.pi * KX
KY = 2 * math.pi * KY
KZ = 2 * math.pi * KZ


def delta_grid(x, m=1.0):
    phase = KX * x[0] + KY * x[1] + KZ * x[2]
    return np.fft.ifftn(m * np.exp(-1j * phase)).real


def interp_grad(u, x):
    uh = np.fft.fftn(u)
    phase = KX * x[0] + KY * x[1] + KZ * x[2]
    e = np.exp(1j * phase)
    val = np.mean(uh * e).real
    g = np.array([np.mean(uh * (1j * KX) * e).real,
                  np.mean(uh * (1j * KY) * e).real,
                  np.mean(uh * (1j * KZ) * e).real])
    return val, g


def run(dt, T=1.0, gamma=1.0, zsep=0.3, kw=3.0, r0=0.25):
    bulk = BulkSolver(N, DX, 16, zsep, kw, G=0.25, gamma=gamma, pad_efolds=6.0)
    xA = np.array([0.5 - r0 / 2, 0.5, 0.5])
    xB = np.array([0.5 + r0 / 2, 0.5, 0.5])

    def fields(xA, xB):
        rA = delta_grid(xA)
        rB = delta_grid(xB)
        uAB = bulk.field(rB, src="B", dst="A")
        uBA = bulk.field(rA, src="A", dst="B")
        vAB, gAB = interp_grad(uAB, xA)
        vBA, gBA = interp_grad(uBA, xB)
        U = 0.5 * (float(np.sum(rA * uAB)) + float(np.sum(rB * uBA)))
        return -gAB, -gBA, U, vAB, vBA

    aA, aB, U, vA, vB = fields(xA, xB)
    F0 = np.linalg.norm(aA)
    print("  U", U, "vAB", vA, "vBA", vB, "F", F0)
    v = math.sqrt(F0 * r0 / 2.0)
    vA = np.array([0.0, -v, 0.0])
    vB = np.array([0.0, v, 0.0])
    E = 0.5 * np.dot(vA, vA) + 0.5 * np.dot(vB, vB) + U
    E0 = E
    scale = E + abs(U) + 1e-30
    n = int(round(T / dt))
    mx = 0.0
    for _ in range(n):
        vA += 0.5 * dt * aA
        vB += 0.5 * dt * aB
        xA = (xA + dt * vA) % 1.0
        xB = (xB + dt * vB) % 1.0
        aA, aB, U, _, _ = fields(xA, xB)
        vA += 0.5 * dt * aA
        vB += 0.5 * dt * aB
        E = 0.5 * np.dot(vA, vA) + 0.5 * np.dot(vB, vB) + U
        mx = max(mx, abs(E - E0))
    return F0, v, mx / scale, mx


for dt in (0.02, 0.01, 0.005, 0.0025):
    print("dt", dt, run(dt, T=0.5))
