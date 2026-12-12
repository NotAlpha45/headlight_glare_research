#!/usr/bin/env python3
"""
Simulation validation of low-cost headlamp levelling strategies on a
Calgary-style route.  SIMULATION ONLY - every number produced here depends on
the stated assumptions (see ASSUMPTIONS dict and the paper's Sec. V).

Model
-----
* 4-DOF linear half-car (body heave zs, body pitch th [nose-up +], front and rear
  unsprung masses).  Body/suspension parameters default to the MathWorks
  "Automotive Suspension" example (M=1200 kg, Iyy=2100 kg m^2, Lf=0.9 m,
  Lr=1.2 m, kf=28 kN/m, kr=21 kN/m, cf=2.5 kN s/m, cr=2.0 kN s/m).  Unsprung mass
  (40 kg/axle) and tyre stiffness (200 kN/m) follow the quarter-car values in
  arXiv:2605.05235.  A "midsize" variant scales springs x2.5 (dampers x sqrt 2.5)
  to give production-like static load pitch.
* Road = large-scale geometry (grades + parabolic vertical curves, Calgary DGSS
  2012 / Alberta HGDG K values) + ISO 8608 random roughness (class B or C,
  w = 2, high-passed at 20 m wavelength) + speed humps + potholes.
* Longitudinal dynamics: pitch moment (1-anti)*M*ax*h_cg, anti-pitch 0.5.
* Loads (trunk 250 kg, snow 50 kg, 2 rear passengers) enter as external forces.
* MEMS accelerometer: ST AIS2IH-like error model (offset, temperature drift
  +-0.2 mg/degC, 90 ug/sqrt(Hz) noise, +-10 % sensitivity, +-0.4 % cross-axis).
* Monte-Carlo over N_MC sensor units.

Run:  python3 levelling_sim.py   (writes figures to ../figs and results to ./results)
"""
import json
import os
import time

import numpy as np
from scipy.signal import cont2discrete

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "..", "figs")
RES = os.path.join(HERE, "results")
os.makedirs(FIG, exist_ok=True)
os.makedirs(RES, exist_ok=True)

G = 9.81
DT = 0.01            # 100 Hz
N_MC = 300           # sensor units per scenario
DEC = 5              # decimation for storing/evaluating error series (20 Hz)
RNG = np.random.default_rng(20261211)
DEG = np.pi / 180.0

ASSUMPTIONS = dict(
    h_cg=0.55, anti_pitch=0.5, mu=40.0, kt=200e3,
    trunk_behind_rear_axle=0.8, snow_behind_rear_axle=0.6, rear_seat_ahead_rear_axle=0.5,
    sensor_ahead_front_axle=0.7, plausibility_deg=10.0,
    v_cutoff=0.56,            # wheel-speed sensor reads 0 below ~2 km/h
    tick_res=0.04,            # wheel-tick odometry resolution (m)
    temp_comp_residual=0.25,  # fraction of drift coefficient left after per-unit thermal cal
    actuator_step_deg=0.05,
    T_hot=30.0, T_cold=-30.0, tau_heat=600.0, tau_cool=1200.0,
    hump_len=3.7, hump_h=0.075, pothole_len=0.6, pothole_depth=0.05,
)


# ---------------------------------------------------------------- vehicle model
def vehicle(variant="mathworks"):
    if variant == "mathworks":      # MathWorks Automotive Suspension example defaults
        p = dict(M=1200.0, I=2100.0, Lf=0.9, Lr=1.2, kf=28e3, kr=21e3, cf=2500.0, cr=2000.0)
    else:                            # "midsize": author-assumed production-like sedan
        p = dict(M=1500.0, I=2600.0, Lf=1.15, Lr=1.55, kf=60e3, kr=55e3, cf=4500.0, cr=4200.0)
    p.update(mu=ASSUMPTIONS["mu"], kt=ASSUMPTIONS["kt"])
    a = ASSUMPTIONS
    p["x"] = dict(trunk=-(p["Lr"] + a["trunk_behind_rear_axle"]),
                  snow=-(p["Lr"] + a["snow_behind_rear_axle"]),
                  pass_=-(p["Lr"] - a["rear_seat_ahead_rear_axle"]))
    p["x_s"] = p["Lf"] + a["sensor_ahead_front_axle"]
    return p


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


def static_pitch(p, mass, x):
    """Static body pitch (rad) for a point mass at longitudinal position x (CG = 0)."""
    _, _, K, Bq = state_space(p)
    F = -mass * G
    q = np.linalg.solve(K, Bq @ np.array([0, 0, F, F * x]))
    return q[1], q


# ---------------------------------------------------------------- road geometry
def build_geometry():
    """Return station list and PVIs: (station_m, grade_after_%, K) and route length."""
    # grade changes at PVIs, with K for the vertical curve centred on the PVI
    pvis = [
        (0, 0.0, None),
        (1700, 7.0, 10),      # sag, 60 km/h min K (Calgary)
        (2500, 4.0, 15),      # crest, 60 km/h (Calgary)
        (2950, 0.0, 15),
        (3300, -12.0, 7),     # crest onto 12 % residential hill (K=7, 50 km/h)
        (3750, 0.0, 6),       # sag at the bottom (K=6, 50 km/h)
        (4150, 8.0, 6),       # sag onto 8 % residential street
        (4485, 14.0, 2),      # driveway ramp break (+6 %), short transition
        (4510, 8.0, 2),
        (4700, -4.0, 7),      # crest K=7 (50 km/h)
        (5400, 0.0, 6),
        (6400, 5.0, 23),      # 70 km/h arterial, Alberta sag (headlight) K=23
        (7300, -5.0, 17),     # crest K=17 (70 km/h)
        (8300, 0.0, 23),
        (9400, -6.0, 17),
        (10200, 6.0, 23),     # sag
        (11000, 0.0, 17),
    ]
    length = 12000.0
    return pvis, length


def grade_profile(s, pvis):
    """Geometric grade (fraction) and elevation at stations s (parabolic curves)."""
    g = np.zeros_like(s)
    g[:] = pvis[0][1] / 100.0
    for i in range(1, len(pvis)):
        st, ga, K = pvis[i]
        gb = pvis[i - 1][1]
        A = ga - gb
        L = abs(A) * K
        s0, s1 = st - L / 2, st + L / 2
        ramp = np.clip((s - s0) / max(L, 1e-6), 0.0, 1.0)
        g = g + (A / 100.0) * ramp
    ds = np.diff(s, prepend=s[0])
    z = np.cumsum(g * ds)
    return g, z


def iso8608_profile(n_pts, ds, gd0, rng, n_hp=0.05):
    """ISO 8608 random profile via inverse FFT (w = 2), high-passed at n_hp cycles/m."""
    N = n_pts
    n = np.fft.rfftfreq(N, ds)
    n0 = 0.1
    Gd = np.zeros_like(n)
    m = n >= n_hp
    Gd[m] = gd0 * (n[m] / n0) ** -2.0
    dn = n[1] - n[0]
    amp = np.sqrt(2.0 * Gd * dn)                     # single-sided cosine amplitudes
    phase = rng.uniform(0, 2 * np.pi, size=n.size)
    spec = amp * np.exp(1j * phase) * N / 2.0
    z = np.fft.irfft(spec, n=N)
    return z


def discrete_events(s, humps, potholes):
    z = np.zeros_like(s)
    a = ASSUMPTIONS
    for c in humps:
        u = (s - (c - a["hump_len"] / 2)) / a["hump_len"]
        m = (u >= 0) & (u <= 1)
        z[m] += a["hump_h"] * 4 * u[m] * (1 - u[m])   # parabolic hump
    for c in potholes:
        u = (s - (c - a["pothole_len"] / 2)) / a["pothole_len"]
        m = (u >= 0) & (u <= 1)
        z[m] -= a["pothole_depth"] * np.sin(np.pi * u[m]) ** 0.5
    # tyre-footprint smoothing (~0.2 m moving average)
    k = max(1, int(round(0.2 / (s[1] - s[0]))))
    z = np.convolve(z, np.ones(k) / k, mode="same")
    return z


# ---------------------------------------------------------------- drive cycle
STOPS = [
    # station, dwell (s), engine_off, events [(t_rel, kind, mass, x, ramp_s)], creep_m
    dict(st=900, dwell=35),
    dict(st=1500, dwell=45),
    dict(st=2200, dwell=25),                     # stop on +7 % grade (signal on hill)
    dict(st=2900, dwell=40),                     # 4 % intersection approach
    dict(st=3900, dwell=20),
    dict(st=4480, dwell=900, engine_off=True, creep=6.0,   # parking on 8 % street -> driveway
         events=[(120, "trunk", 250.0, 20.0),
                 (60, "snow", 50.0, 780.0)]),
    dict(st=5200, dwell=30),
    dict(st=5900, dwell=60, events=[(20, "pass_", 150.0, 15.0)]),
    dict(st=6700, dwell=30),
    dict(st=7600, dwell=35),
    dict(st=8600, dwell=30),
    dict(st=9600, dwell=120, events=[(30, "trunk", -250.0, 30.0)]),
    dict(st=10600, dwell=40),
    dict(st=11300, dwell=30, events=[(10, "pass_", -150.0, 10.0)]),
    dict(st=11990, dwell=30),
]
SPEED_ZONES = [(0, 60), (3200, 40), (4600, 50), (6200, 70), (11200, 50)]   # km/h
SNOW_SLIDE_STATION = 8100.0   # 50 kg of snow slides off the trunk lid while moving
HUMPS = [3450, 3600, 3900 + 120, 4250, 5000, 5100]
POTHOLES = [1200, 2050, 3700, 5600, 6900, 7750, 9100, 10400, 11650]


def zone_speed(s):
    v = SPEED_ZONES[0][1]
    for st, kmh in SPEED_ZONES:
        if s >= st:
            v = kmh
    return v / 3.6


def drive_cycle():
    """Time-domain speed profile with stops, a creep move and load events."""
    a_acc, a_dec = 1.5, 2.0
    t, s, v = 0.0, 0.0, 0.0
    T, S, V, A = [], [], [], []
    stop_info = []
    idx = 0
    stops = STOPS + [dict(st=12000.0, dwell=5)]
    while idx < len(stops):
        target = stops[idx]["st"]
        while s < target - 1e-3:
            vz = zone_speed(s)
            dist = target - s
            v_brake = np.sqrt(max(2 * 1.8 * max(dist - 0.2, 0.0), 0.0))
            if v_brake <= v and dist < 250:
                acc = -min(v * v / (2 * max(dist - 0.1, 0.05)), 3.0)   # constant-decel stop
            elif v < vz:
                acc = min(a_acc, (vz - v) / DT)
            else:
                acc = max(-a_dec, (vz - v) / DT)
            v_new = max(v + acc * DT, 0.0)
            if v_new == 0.0 and dist > 0.05:
                v_new = 0.05
            acc = (v_new - v) / DT
            s += 0.5 * (v + v_new) * DT
            v = v_new
            t += DT
            T.append(t); S.append(s); V.append(v); A.append(acc)
            if dist < 0.3 and v < 0.4:
                break
        # final standstill
        v = 0.0
        st = stops[idx]
        n_dw = int(st["dwell"] / DT)
        t_stop0 = t
        creep = st.get("creep", 0.0)
        creep_t0 = 30.0  # creep starts 30 s into the stop
        creep_v = 0.3
        for k in range(n_dw):
            tr = k * DT
            vv = 0.0
            if creep > 0 and creep_t0 <= tr < creep_t0 + creep / creep_v:
                vv = creep_v
            s += vv * DT
            t += DT
            T.append(t); S.append(s); V.append(vv); A.append(0.0)
        stop_info.append(dict(t0=t_stop0, t1=t, station=st["st"], engine_off=st.get("engine_off", False),
                              events=st.get("events", []), creep=creep))
        idx += 1
    return (np.array(T), np.array(S), np.array(V), np.array(A), stop_info)


# ---------------------------------------------------------------- loads & temperature
def load_timeline(T, S, stop_info, p):
    """Return arrays of added-mass force Fz and moment My vs time, plus event log."""
    Fz = np.zeros_like(T)
    My = np.zeros_like(T)
    for si in stop_info:
        for (tr, kind, m, ramp) in si["events"]:
            x = p["x"][kind]
            ts = si["t0"] + tr
            frac = np.clip((T - ts) / ramp, 0, 1)
            Fz += -m * G * frac
            My += -m * G * x * frac
    # snow slides off while moving
    i_slide = np.argmax(S >= SNOW_SLIDE_STATION)
    frac = np.clip((T - T[i_slide]) / 0.5, 0, 1)
    m, x = 50.0, p["x"]["snow"]
    Fz -= -m * G * frac
    My -= -m * G * x * frac
    return Fz, My


def temperature(T, stop_info):
    a = ASSUMPTIONS
    off = np.zeros_like(T, dtype=bool)
    for si in stop_info:
        if si["engine_off"]:
            off |= (T >= si["t0"] + 5) & (T < si["t1"] - 5)
    Tt = np.empty_like(T)
    x = a["T_cold"]
    for i in range(T.size):
        if off[i]:
            x += (a["T_cold"] - x) * DT / a["tau_cool"]
        else:
            x += (a["T_hot"] - x) * DT / a["tau_heat"]
        Tt[i] = x
    return Tt


# ---------------------------------------------------------------- simulate
def simulate(p, T, S, V, Acc, Fz, My, zr_fun):
    A, B, _, _ = state_space(p)
    Ad, Bd, *_ = cont2discrete((A, B, np.eye(8), np.zeros((8, 4))), DT, method="zoh")
    zr1 = zr_fun(S + p["Lf"])
    zr2 = zr_fun(S - p["Lr"])
    My_tot = My + (1 - ASSUMPTIONS["anti_pitch"]) * p["M"] * Acc * ASSUMPTIONS["h_cg"]
    U = np.stack([zr1, zr2, Fz, My_tot], axis=1)
    # initialise at static equilibrium on the initial road
    _, _, K, Bq = state_space(p)
    x = np.zeros(8)
    x[:4] = np.linalg.solve(K, Bq @ np.array([zr1[0], zr2[0], Fz[0], My_tot[0]]))
    X = np.empty((T.size, 8))
    BdU = U @ Bd.T
    for i in range(T.size):
        X[i] = x
        x = Ad @ x + BdU[i]
    dX = (X[1:] - X[:-1]) / DT
    dX = np.vstack([dX, dX[-1]])
    return X, dX


# ---------------------------------------------------------------- strategies
def quantize(c, step):
    return np.round(c / step) * step


def accel_tilt(X, dX, Acc, theta_glob, unit, Tt, x_s):
    """Measured tilt (rad) from a body-mounted 2-axis accelerometer at x_s ahead of CG."""
    zdd = np.gradient(dX[:, 0], DT) + x_s * np.gradient(dX[:, 1], DT)
    fh = Acc
    fv = zdd + G
    th = theta_glob
    fbx = fh * np.cos(th) + fv * np.sin(th)
    fbz = -fh * np.sin(th) + fv * np.cos(th)
    n = T_len = fbx.size
    sig = unit["noise"] * G
    dT = Tt - 20.0
    mx = (1 + unit["sx"]) * fbx + unit["cxz"] * fbz + (unit["bx"] + unit["dx"] * dT) * G \
        + unit["rng"].normal(0, sig, n)
    mz = (1 + unit["sz"]) * fbz + (unit["bz"] + unit["dz"] * dT) * G \
        + unit["rng"].normal(0, sig, n)
    return np.arctan2(mx, mz), mx, mz


def make_unit(rng):
    return dict(
        bx=rng.uniform(-20e-3, 20e-3), bz=rng.uniform(-20e-3, 20e-3),
        dx=rng.uniform(-0.2e-3, 0.2e-3), dz=rng.uniform(-0.2e-3, 0.2e-3),
        sx=rng.uniform(-0.10, 0.10), sz=rng.uniform(-0.10, 0.10),
        cxz=rng.uniform(-0.004, 0.004),
        noise=90e-6 * np.sqrt(50.0),     # 90 ug/sqrt(Hz) over a 50 Hz bandwidth
        tcomp_err=rng.uniform(-ASSUMPTIONS["temp_comp_residual"], ASSUMPTIONS["temp_comp_residual"]),
        cam_bias=rng.normal(0, 0.1) * DEG,
        rng=np.random.default_rng(rng.integers(1 << 31)),
    )


def stop_windows(T, V, S, stop_info):
    """Standstill segments as seen by the ECU (speed signal reads 0 below the cut-off)."""
    vrep = np.where(V > ASSUMPTIONS["v_cutoff"], V, 0.0)
    zero = vrep == 0
    # find contiguous zero runs
    d = np.diff(zero.astype(int), prepend=0, append=0)
    starts = np.where(d == 1)[0]
    ends = np.where(d == -1)[0]
    return [(a, b) for a, b in zip(starts, ends) if (b - a) * DT > 3.0]


def run_stop_referenced(T, V, S, theta_meas, Tt, unit, runs, mode):
    """mode: 'naive' or dict of gating options {'settle':bool,'tcomp':bool,'gate':bool}."""
    c = np.zeros_like(T)
    corr = 0.0
    step = ASSUMPTIONS["actuator_step_deg"] * DEG
    th = theta_meas.copy()
    if mode != "naive" and mode.get("tcomp", True):
        # subtract estimated thermal drift of the measured tilt (first-order in offsets)
        est = (unit["dx"] * (1 + unit["tcomp_err"]))
        estz = (unit["dz"] * (1 + unit["tcomp_err"]))
        dT = Tt - 20.0
        # tilt ~ atan2(fx, fz): d(tilt) ~ (dfx*cos - dfz*sin)/|f|
        th = th - (est * dT * np.cos(th) - estz * dT * np.sin(th))
    seg_bounds = []
    tick = ASSUMPTIONS["tick_res"]
    for (a, b) in runs:
        if mode == "naive":
            i_ref = min(a + int(1.0 / DT), b - 1)   # 1 s after speed reads zero
            i_end = b - 1   # last sample before the vehicle physically starts to move
            while i_end > i_ref and V[i_end] > 0:
                i_end -= 1
            delta = th[i_end] - th[i_ref]
            corr -= delta
            corr_q = quantize(corr, step)
            seg_bounds.append((i_ref, corr_q))
            continue
        settle = mode.get("settle", True)
        gate = mode.get("gate", True)
        # sub-segments without wheel-tick motion (creep detection)
        if gate:
            moving = V[a:b] > 0.0
            dist = np.cumsum(V[a:b] * DT)
            ticks = np.floor(dist / tick)
            still = np.concatenate([[True], np.diff(ticks) == 0]) & ~moving
            dd = np.diff(still.astype(int), prepend=0, append=0)
            ss = np.where(dd == 1)[0] + a
            ee = np.where(dd == -1)[0] + a
            subs = [(x, y) for x, y in zip(ss, ee) if (y - x) * DT > 3.5]
        else:
            subs = [(a, b)]
        for (x0, x1) in subs:
            if settle:
                r0, r1 = x0 + int(2.5 / DT), x0 + int(3.5 / DT)
                ref = th[r0:r1].mean()
                # last stable 1 s window before departure
                e1 = x1
                fin = None
                while e1 - int(1.0 / DT) > r1:
                    w = th[e1 - int(1.0 / DT):e1]
                    if w.std() < 0.1 * DEG:
                        fin = w.mean()
                        break
                    e1 -= int(0.5 / DT)
                if fin is None:
                    continue
            else:
                r1 = min(x0 + int(1.0 / DT), x1 - 1)
                ref = th[r1]
                e1 = x1
                fin = th[x1 - 1]
            delta = fin - ref
            if gate:
                if abs(delta) > ASSUMPTIONS["plausibility_deg"] * DEG:
                    continue
            corr -= delta
            seg_bounds.append((e1 - 1, quantize(corr, step)))
    # build piecewise-constant correction; updates take effect at the end of the stop
    for (i, val) in seg_bounds:
        c[i:] = val
    return c


def run_axle_sensor(T, X, p, phi_cal_ratio):
    """Rear-only ride-height sensor, semi-static (tau 3 s), deadband 0.1 deg."""
    d_r = (X[:, 0] - p["Lr"] * X[:, 1]) - X[:, 3]      # rear suspension deflection
    meas = d_r + RNG.normal(0, 0.3e-3, d_r.size)         # 0.3 mm sensor noise
    phi_hat = phi_cal_ratio * meas
    tau = 3.0
    alpha = DT / (tau + DT)
    y = np.empty_like(phi_hat)
    acc = 0.0
    for i in range(phi_hat.size):
        acc += alpha * (phi_hat[i] - acc)
        y[i] = acc
    c = np.empty_like(y)
    cur = 0.0
    step = ASSUMPTIONS["actuator_step_deg"] * DEG
    for i in range(y.size):
        if abs(-y[i] - cur) > 0.1 * DEG:
            cur = quantize(-y[i], step)
        c[i] = cur
    return c


def run_camera(T, V, Acc, phi_true, unit):
    """Camera FOE pitch: available only when v>8 m/s and |ax|<1 m/s^2; first-order
    low-pass (tau 10 s) on valid samples, held otherwise (assumed model)."""
    from scipy.signal import lfilter
    ok = (V > 8.0) & (np.abs(Acc) < 1.0)
    meas = phi_true[ok] + unit["cam_bias"] + unit["rng"].normal(0, 0.1 * DEG, ok.sum())
    alpha = DT / (10.0 + DT)
    y = lfilter([alpha], [1.0, -(1.0 - alpha)], meas)
    idx = np.where(ok, np.arange(ok.size), -1)
    idx = np.maximum.accumulate(idx)
    pos = np.cumsum(ok) - 1
    est = np.where(idx >= 0, y[np.clip(pos, 0, None)] if y.size else 0.0, 0.0)
    return quantize(-est, ASSUMPTIONS["actuator_step_deg"] * DEG)


def run_manual(T, phi_qs, stop_info):
    """Ideal manual thumbwheel use: at each stop with a load change, the driver selects
    the nearest of five detents (0, -0.5, ..., -2.0 deg)."""
    detents = -np.arange(0, 3.01, 0.6) * DEG      # six detents, 0..-3 deg
    c = np.zeros_like(T)
    cur = 0.0
    for si in stop_info:
        i1 = np.searchsorted(T, si["t1"]) - 1
        if si["events"]:
            target = -phi_qs[i1]
            cur = detents[np.argmin(np.abs(detents - target))]
            c[i1:] = cur
    return c


# ---------------------------------------------------------------- metrics
def m_aim(e_deg):
    """Eye-illuminance multiplier from upward aim error (fit to Bullough DVN 2025,
    valid 0-1 deg; clipped at 1.5 deg; downward errors use the linear term only)."""
    e = np.clip(e_deg, -1.5, 1.5)
    up = np.where(e > 0, 0.327 * e + 0.714 * e ** 2, 0.327 * e)
    return 10 ** up


def stats(e_rad, mask):
    e = e_rad[..., mask] / DEG if e_rad.ndim > 1 else e_rad[mask] / DEG
    a = np.abs(e).ravel()
    up = e.ravel()
    M95 = m_aim(np.percentile(up, 95))
    return dict(
        rms=float(np.sqrt(np.mean(a ** 2))),
        p95=float(np.percentile(a, 95)),
        p95_up=float(np.percentile(up, 95)),
        p05=float(np.percentile(up, 5)),
        out025=float(100 * np.mean(a > 0.25)),
        out030=float(100 * np.mean(a > 0.30)),
        M_p95=float(M95),
        dW_p95=float(-2 * np.log10(M95)),
        M_mean=float(np.mean(m_aim(up))),
    )


# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    pvis, length = build_geometry()
    ds = 0.05
    s_grid = np.arange(-20.0, length + 40.0, ds)
    grade, elev = grade_profile(s_grid, pvis)
    T, S, V, Acc, stop_info = drive_cycle()
    print(f"drive cycle: {T[-1]:.0f} s, {S[-1]:.0f} m, {len(stop_info)} stops, {T.size} samples")
    Tt = temperature(T, stop_info)
    gamma = np.interp(S, s_grid, np.arctan(grade))

    road_classes = {"B": 64e-6, "C": 256e-6}
    rough = {k: iso8608_profile(s_grid.size, ds, v, np.random.default_rng(7 + i))
             for i, (k, v) in enumerate(road_classes.items())}
    ev_B = discrete_events(s_grid, HUMPS, [])
    ev_C = discrete_events(s_grid, HUMPS, POTHOLES)

    results = {}
    keep = {}
    drive_mask = V > 1.0
    t_slide = T[np.argmax(S >= SNOW_SLIDE_STATION)]
    pre_mask = drive_mask & (T < t_slide)
    # overnight key-off (+30 C) -> key-on (-30 C) reference comparison, per unit (analytic MC)
    ur = np.random.default_rng(5)
    dx = ur.uniform(-0.2e-3, 0.2e-3, 100000)
    resid = ur.uniform(-ASSUMPTIONS["temp_comp_residual"], ASSUMPTIONS["temp_comp_residual"], 100000)
    e_unc = np.degrees(np.abs(dx) * 60.0)
    e_cmp = np.degrees(np.abs(dx * resid) * 60.0)
    overnight = dict(uncomp_p95=float(np.percentile(e_unc, 95)), uncomp_max=float(e_unc.max()),
                     uncomp_frac_gt025=float(np.mean(e_unc > 0.25)),
                     comp_p95=float(np.percentile(e_cmp, 95)), comp_max=float(e_cmp.max()),
                     comp_frac_gt025=float(np.mean(e_cmp > 0.25)))
    for variant in ["mathworks", "midsize"]:
        p = vehicle(variant)
        Fz, My = load_timeline(T, S, stop_info, p)
        # quasi-static load pitch history (exact, from static solve with the load forces)
        _, _, K, Bq = state_space(p)
        Kinv_B = np.linalg.solve(K, Bq)
        q_load = (np.stack([np.zeros_like(Fz), np.zeros_like(Fz), Fz, My], 1) @ Kinv_B.T)
        phi_qs = q_load[:, 1]
        # axle-sensor calibration: rear-seat 150 kg reference case
        th_c, q_c = static_pitch(p, 150.0, p["x"]["pass_"])
        d_r_c = (q_c[0] - p["Lr"] * q_c[1]) - q_c[3]
        ratio = th_c / d_r_c
        for rc in ["B", "C"]:
            z_rough = rough[rc] + (ev_B if rc == "B" else ev_C)
            zfull = elev + z_rough
            zr_fun = lambda x, zf=zfull: np.interp(x, s_grid, zf)
            X, dX = simulate(p, T, S, V, Acc, Fz, My, zr_fun)
            theta_glob = X[:, 1]
            phi = theta_glob - gamma             # body pitch relative to geometric road
            key = f"{variant}_{rc}"
            print(f"[{key}] max|phi| {np.max(np.abs(phi))/DEG:.2f} deg; "
                  f"max load pitch {np.max(np.abs(phi_qs))/DEG:.2f} deg ({time.time()-t0:.1f}s)")
            strat = {}
            strat["None"] = np.zeros((1, T[::DEC].size))
            strat["Oracle semi-static (ideal)"] = -phi_qs[None, ::DEC]
            strat["Manual (ideal use)"] = run_manual(T, phi_qs, stop_info)[None, ::DEC]
            strat["Axle sensor (rear, semi-static)"] = run_axle_sensor(T, X, p, ratio)[None, ::DEC]
            runs = stop_windows(T, V, S, stop_info)
            n_mc = N_MC if (variant == "midsize") else N_MC // 2
            names = ["SR naive", "SR gated", "SR gated + EOL sens. cal.", "SR gated, no temp. comp.",
                     "SR gated, no settling", "SR gated, no motion gate", "Camera FOE (assumed)"]
            nd = T[::DEC].size
            for nm in names:
                strat[nm] = np.empty((n_mc, nd), dtype=np.float32)
            urng = np.random.default_rng(99)
            for k in range(n_mc):
                unit = make_unit(urng)
                th_meas, _, _ = accel_tilt(X, dX, Acc, theta_glob, unit, Tt, p["x_s"])
                strat["SR naive"][k] = run_stop_referenced(T, V, S, th_meas, Tt, unit, runs, "naive")[::DEC]
                strat["SR gated"][k] = run_stop_referenced(T, V, S, th_meas, Tt, unit, runs, {})[::DEC]
                u2 = dict(unit); u2["sx"] *= 0.1; u2["sz"] *= 0.1; u2["cxz"] *= 0.1
                u2["rng"] = np.random.default_rng(k + 12345)
                th2, _, _ = accel_tilt(X, dX, Acc, theta_glob, u2, Tt, p["x_s"])
                strat["SR gated + EOL sens. cal."][k] = run_stop_referenced(
                    T, V, S, th2, Tt, u2, runs, {})[::DEC]
                strat["SR gated, no temp. comp."][k] = run_stop_referenced(
                    T, V, S, th_meas, Tt, unit, runs, {"tcomp": False})[::DEC]
                strat["SR gated, no settling"][k] = run_stop_referenced(
                    T, V, S, th_meas, Tt, unit, runs, {"settle": False})[::DEC]
                strat["SR gated, no motion gate"][k] = run_stop_referenced(
                    T, V, S, th_meas, Tt, unit, runs, {"gate": False})[::DEC]
                strat["Camera FOE (assumed)"][k] = run_camera(T, V, Acc, phi, unit)[::DEC]
            res = {}
            for nm, c in strat.items():
                e_lvl = phi_qs[None, ::DEC] + c
                e_tot = phi[None, ::DEC] + c
                res[nm] = dict(level=stats(e_lvl, drive_mask[::DEC]), total=stats(e_tot, drive_mask[::DEC]),
                               level_pre=stats(e_lvl, pre_mask[::DEC]), total_pre=stats(e_tot, pre_mask[::DEC]))
            results[key] = res
            if key in ("midsize_B", "midsize_C", "mathworks_C"):
                keep[key] = dict(T=T[::DEC], V=V[::DEC], phi=phi[::DEC].astype(np.float32),
                                 phi_qs=phi_qs[::DEC].astype(np.float32),
                                 c={nm: (c[0] if c.shape[0] >= 1 else c) for nm, c in strat.items()},
                                 cP={nm: c for nm, c in strat.items() if c.shape[0] > 1})
    # static load pitch table
    loadtab = {}
    for variant in ["mathworks", "midsize"]:
        p = vehicle(variant)
        loadtab[variant] = {
            "trunk 250 kg": float(static_pitch(p, 250, p["x"]["trunk"])[0] / DEG),
            "snow 50 kg": float(static_pitch(p, 50, p["x"]["snow"])[0] / DEG),
            "2 rear passengers 150 kg": float(static_pitch(p, 150, p["x"]["pass_"])[0] / DEG),
        }
        A, _, _, _ = state_space(p)
        ev = np.linalg.eigvals(A)
        wn = np.abs(ev)
        zeta = -ev.real / wn
        loadtab[variant]["modes_Hz"] = sorted({(round(float(w / 2 / np.pi), 2), round(float(z), 2))
                                               for w, z in zip(wn, zeta)})
    # braking pitch check (stiff, 0.75 g)
    for variant in ["mathworks", "midsize"]:
        p = vehicle(variant)
        _, _, K, Bq = state_space(p)
        Mb = (1 - ASSUMPTIONS["anti_pitch"]) * p["M"] * (-0.75 * G) * ASSUMPTIONS["h_cg"]
        q = np.linalg.solve(K, Bq @ np.array([0, 0, 0, Mb]))
        loadtab[variant]["braking_0.75g_deg"] = float(q[1] / DEG)

    # ------------------------------------------------ vertical-curve geometry
    Ks = {"Calgary crest 50 km/h (K=7)": (7, "crest"), "Calgary sag 50 km/h (K=6)": (6, "sag"),
          "Calgary crest 60 km/h (K=15)": (15, "crest"), "Alberta crest 70 km/h (K=17)": (17, "crest"),
          "Alberta sag 70 km/h (K=23)": (23, "sag"), "Alberta sag 100 km/h (K=45)": (45, "sag"),
          "Alberta crest 100 km/h (K=52)": (52, "crest")}
    ssd = lambda V: 0.2778 * V * 2.5 + 0.0386 * V ** 2 / 3.4   # Alberta HGDG SSD (m)
    SSD = {7: 65, 6: 65, 15: 85, 17: ssd(70), 23: ssd(70), 45: ssd(100), 52: ssd(100)}
    vc = {}
    for nm, (K, kind) in Ks.items():
        S_ = SSD[K]
        S_los = np.sqrt(200 * K) * (np.sqrt(0.6) + np.sqrt(1.08)) if kind == "crest" else None
        vc[nm] = dict(K=K, kind=kind, S=S_, rel_pitch_deg=float(np.degrees(S_ / (100 * K))),
                      eye_shift_deg=float(np.degrees(S_ / (200 * K))),
                      flat_eye_elev_deg=float(np.degrees(np.arctan(0.48 / S_))),
                      S_lamp_eye_los=(float(S_los) if S_los else None))

    out = dict(assumptions=ASSUMPTIONS, n_mc=N_MC, duration_s=float(T[-1]), length_m=float(S[-1]),
               n_stops=len(stop_info), results=results, overnight_60C=overnight, t_slide=float(t_slide), loads=loadtab, vertical_curves=vc,
               temp_range=[float(Tt.min()), float(Tt.max())])
    with open(os.path.join(RES, "results.json"), "w") as f:
        json.dump(out, f, indent=1)
    np.savez_compressed(os.path.join(RES, "timeseries.npz"), T=T, S=S, V=V, Acc=Acc, Tt=Tt,
                        gamma=gamma, Fz=Fz, My=My)
    make_figures(T, S, V, Tt, gamma, s_grid, elev, grade, stop_info, keep, results, vc, Fz)
    print(f"done in {time.time()-t0:.1f} s")


# ---------------------------------------------------------------- figures
def make_figures(T, S, V, Tt, gamma, s_grid, elev, grade, stop_info, keep, results, vc, Fz):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 7.5, "font.family": "serif", "axes.linewidth": 0.6,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.color": "#e4e4e4", "grid.linewidth": 0.5,
                         "lines.linewidth": 1.2, "legend.frameon": False, "savefig.dpi": 300})
    C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
    GRAY = "#555555"

    # Fig 1: route grade, speed, temperature, added load (four panels, one scale each)
    fig, ax = plt.subplots(4, 1, figsize=(7.16, 4.2), sharex=True)
    tm = T / 60
    ax[0].plot(tm, 100 * np.tan(gamma), color=C[0])
    ax[0].set_ylabel("Grade (%)")
    ax[1].plot(tm, V * 3.6, color=GRAY, lw=0.8)
    ax[1].set_ylabel("Speed (km/h)")
    ax[2].plot(tm, Tt, color=C[1])
    ax[2].set_ylabel("Sensor temp. (°C)")
    ax[3].plot(tm, -Fz / G, color=C[6])
    ax[3].set_ylabel("Added load (kg)")
    ax[3].set_xlabel("Time (min)")
    for t_, yy, lab in [(11.3, 330, "trunk 250 kg + snow (parked, engine off)"), (21.8, 420, "+2 passengers"),
                        (31.0, 425, "snow slides off (moving)"), (34.0, 230, "trunk unloaded")]:
        ax[3].text(t_, yy, lab, fontsize=6, color=GRAY)
    fig.align_ylabels(ax)
    fig.tight_layout(pad=0.3)
    fig.savefig(os.path.join(FIG, "fig_route.pdf")); fig.savefig(os.path.join(FIG, "fig_route.png"))
    plt.close(fig)

    # Fig 2: levelling error time history, stiff vehicle, class C, one unit
    k = keep["midsize_C"]
    tm = k["T"] / 60
    show = ["SR naive", "Axle sensor (rear, semi-static)", "SR gated", "SR gated + EOL sens. cal.", "Camera FOE (assumed)"]
    cols = {"SR naive": C[2], "Axle sensor (rear, semi-static)": C[1], "SR gated": C[3],
            "SR gated + EOL sens. cal.": C[0], "Camera FOE (assumed)": C[4], "None": C[6]}
    drv = np.where(k["V"] > 1.0, 1.0, np.nan)
    fig, ax = plt.subplots(2, 1, figsize=(7.16, 3.6), sharex=True,
                           gridspec_kw=dict(height_ratios=[1, 1.4]))
    ax[0].plot(tm, np.degrees(k["phi"]), color=GRAY, lw=0.5, label="body pitch rel. road (dynamic)")
    ax[0].plot(tm, np.degrees(k["phi_qs"]), color=C[6], lw=1.2, label="quasi-static load pitch")
    ax[0].set_ylabel("Pitch (deg)")
    ax[0].legend(loc="upper left", ncol=2)
    for j, nm in enumerate(show):
        e = np.degrees(k["phi_qs"] + k["c"][nm]) * drv
        ax[1].plot(tm, e, color=cols[nm], lw=1.1, label=nm,
                   ls=(0, (3, 1.5)) if "EOL" in nm else "-")
    ax[1].axhspan(-0.25, 0.25, color="#cfe3f8", alpha=0.6, lw=0)
    ax[1].set_ylabel("Levelling error (deg)\n+ = beam high")
    ax[1].set_xlabel("Time (min)")
    ax[1].set_ylim(-3.2, 1.3)
    ax[1].legend(loc="lower left", ncol=2, fontsize=6.5, bbox_to_anchor=(0.0, 0.08))
    ax[1].text(0.25, 0.97, "gaps = vehicle stopped (not plotted)", transform=ax[1].transAxes,
               va="top", color=GRAY, fontsize=6.5)
    ax[1].text(0.995, 0.53, "±0.25° target band", transform=ax[1].transAxes, ha="right", color=GRAY)
    fig.align_ylabels(ax)
    fig.tight_layout(pad=0.3)
    fig.savefig(os.path.join(FIG, "fig_timeseries.pdf")); fig.savefig(os.path.join(FIG, "fig_timeseries.png"))
    plt.close(fig)

    # Fig 3: P95 |levelling error| and % time outside +-0.25 by strategy (stiff B, stiff C, default C)
    order = ["None", "Manual (ideal use)", "Axle sensor (rear, semi-static)", "SR naive", "SR gated",
             "SR gated + EOL sens. cal.",
             "SR gated, no temp. comp.", "SR gated, no settling", "SR gated, no motion gate",
             "Camera FOE (assumed)"]
    keys = [("midsize_B", "Mid-size, ISO B"), ("midsize_C", "Mid-size, ISO C + potholes"), ("mathworks_C", "MathWorks defaults, ISO C + potholes")]
    fig, ax = plt.subplots(1, 2, figsize=(7.16, 3.2), sharey=True)
    y = np.arange(len(order))
    h = 0.26
    for j, (kk, lab) in enumerate(keys):
        p95 = [results[kk][nm]["level"]["p95"] for nm in order]
        out = [results[kk][nm]["level"]["out025"] for nm in order]
        ax[0].barh(y + (j - 1) * h, np.minimum(p95, 4.0), height=h - 0.03, color=C[j], label=lab)
        for yy, vv in zip(y + (j - 1) * h, p95):
            if vv > 4.0:
                ax[0].text(3.95, yy, f"{vv:.1f}", va="center", ha="right", fontsize=5.5, color="white")
        ax[1].barh(y + (j - 1) * h, out, height=h - 0.03, color=C[j], label=lab)
    ax[0].axvline(0.25, color=GRAY, lw=0.8, ls="--")
    ax[0].axvline(0.30, color=GRAY, lw=0.8, ls=":")
    ax[0].set_xlim(0, 4.0)
    ax[0].set_xlabel("P95 |levelling error| (deg; bars clipped at 4)")
    ax[1].set_xlabel("Driving time outside ±0.25° (%)")
    ax[0].set_yticks(y)
    ax[0].set_yticklabels(order)
    ax[0].invert_yaxis()
    ax[0].grid(axis="y", visible=False); ax[1].grid(axis="y", visible=False)
    handles, labels = ax[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, fontsize=6.5, bbox_to_anchor=(0.6, 1.0))
    fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(FIG, "fig_strategies.pdf")); fig.savefig(os.path.join(FIG, "fig_strategies.png"))
    plt.close(fig)

    # Fig 4: vertical-curve geometry vs levelling residual
    fig, ax = plt.subplots(figsize=(3.5, 2.6))
    Sx = np.linspace(5, 200, 400)
    styles = {"crest": "-", "sag": "--"}
    plotK = [("Calgary crest 50 km/h (K=7)", 0), ("Calgary sag 50 km/h (K=6)", 1),
             ("Calgary crest 60 km/h (K=15)", 2), ("Alberta sag 70 km/h (K=23)", 3),
             ("Alberta crest 100 km/h (K=52)", 6)]
    for nm, j in plotK:
        K = vc[nm]["K"]; kind = vc[nm]["kind"]
        yv = np.degrees(Sx / (200 * K))
        if kind == "crest":
            m = Sx <= vc[nm]["S_lamp_eye_los"]
        else:
            m = np.ones_like(Sx, bool)
        ax.plot(Sx[m], yv[m], styles[kind], color=C[j], label=nm.replace(" km/h", ""))
    ax.plot(Sx, np.degrees(np.arctan(0.48 / Sx)), color=GRAY, lw=0.8, ls=":", label="flat-road eye elevation")
    p95g = results["midsize_C"]["SR gated"]["level"]["p95"]
    ax.axhspan(0, p95g, color="#cfe3f8", alpha=0.8, lw=0)
    ax.text(198, p95g * 1.1, f"SR-gated P95 = {p95g:.2f}°", ha="right", va="bottom", color=GRAY, fontsize=6.5)
    ax.set_yscale("log")
    ax.set_ylim(0.03, 20)
    ax.set_xlim(0, 200)
    ax.set_xlabel("Separation S (m)")
    ax.set_ylabel("Eye shift rel. beam axis, S/(200K) (deg)")
    ax.legend(fontsize=5.6, loc="upper right", ncol=1)
    fig.tight_layout(pad=0.3)
    fig.savefig(os.path.join(FIG, "fig_vcurves.pdf")); fig.savefig(os.path.join(FIG, "fig_vcurves.png"))
    plt.close(fig)

    # Fig 5: CDF of upward total aim error (glare side) pooled over units, stiff C
    fig, ax = plt.subplots(figsize=(3.5, 2.4))
    for j, nm in enumerate(show):
        cc = k["cP"].get(nm, k["c"][nm][None])
        e = np.degrees(k["phi_qs"][None, :] + cc)[:, k["V"] > 1.0].ravel()
        e = np.sort(e[:: max(1, e.size // 200000)])
        ax.plot(e, 1 - np.arange(e.size) / e.size, color=cols[nm], label=nm)
    ax.axvline(0.25, color=GRAY, lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1)
    ax.set_xlim(-2.5, 2.0)
    ax.set_xlabel("Levelling error e (deg, + = beam high)")
    ax.set_ylabel("Fraction of driving time > e")
    ax.legend(fontsize=5.6, loc="lower left")
    fig.tight_layout(pad=0.3)
    fig.savefig(os.path.join(FIG, "fig_exceedance.pdf")); fig.savefig(os.path.join(FIG, "fig_exceedance.png"))
    plt.close(fig)


if __name__ == "__main__":
    main()
