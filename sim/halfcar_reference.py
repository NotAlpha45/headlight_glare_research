"""
Reference copy of the 4-DOF half-car used before the full-car model (commit bcd6771).

Kept only so that tests/test_fullcar.py can check the full-car model against it.  The
functions are unchanged except that `simulate` takes the anti-pitch fraction and CG height
from the parameter set.  results/results_halfcar.json holds the results of that version.
"""

from typing import Any

import numpy as np
from scipy.signal import cont2discrete

DT = 0.01

# the former author-assumed "mid-size" set, per axle
MIDSIZE = dict(
    M=1500.0,
    I=2600.0,
    Lf=1.15,
    Lr=1.55,
    kf=60e3,
    kr=55e3,
    cf=4500.0,
    cr=4200.0,
    mu=80.0,
    kt=400e3,
    anti_pitch=0.5,
    h_cg=0.55,
)
G = 9.81


def state_space(p):
    """x = [zs, th, zu1, zu2, dzs, dth, dzu1, dzu2]; u = [zr1, zr2, Fz, My]."""
    M, I, Lf, Lr = p["M"], p["I"], p["Lf"], p["Lr"]
    kf, kr, cf, cr, mu, kt = p["kf"], p["kr"], p["cf"], p["cr"], p["mu"], p["kt"]
    Mm = np.diag([M, I, mu, mu])
    # suspension: front deflection = zs + Lf th - zu1, rear = zs - Lr th - zu2
    Tf = np.array([1.0, Lf, -1.0, 0.0])
    Tr = np.array([1.0, -Lr, 0.0, -1.0])
    K = kf * np.outer(Tf, Tf) + kr * np.outer(Tr, Tr)
    C = cf * np.outer(Tf, Tf) + cr * np.outer(Tr, Tr)
    K[2, 2] += kt
    K[3, 3] += kt
    Bq = np.zeros((4, 4))
    Bq[2, 0] = kt
    Bq[3, 1] = kt
    Bq[0, 2] = 1.0
    Bq[1, 3] = 1.0
    Mi = np.linalg.inv(Mm)
    A = np.block([[np.zeros((4, 4)), np.eye(4)], [-Mi @ K, -Mi @ C]])
    B = np.vstack([np.zeros((4, 4)), Mi @ Bq])
    return A, B, K, Bq


def simulate(p, T, S, Acc, gamma, Fz, My, zr_fun):
    A, B, K, Bq = state_space(p)
    sysd: Any = cont2discrete((A, B, np.eye(8), np.zeros((8, 4))), DT, method="zoh")
    Ad, Bd = sysd[0], sysd[1]
    zr1 = zr_fun(S + p["Lf"])
    zr2 = zr_fun(S - p["Lr"])
    # inertial + grade load transfer, reduced by the anti-pitch fraction
    My_tot = My + (1 - p["anti_pitch"]) * p["M"] * (Acc + G * np.sin(gamma)) * p["h_cg"]
    U = np.stack([zr1, zr2, Fz, My_tot], axis=1)
    x = np.zeros(8)
    x[:4] = np.linalg.solve(K, Bq @ U[0])
    X = np.empty((T.size, 8))
    BdU = U @ Bd.T
    for i in range(T.size):
        X[i] = x
        x = Ad @ x + BdU[i]
    dX = (X[1:] - X[:-1]) / DT
    return X, np.vstack([dX, dX[-1]])
