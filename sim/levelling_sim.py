#!/usr/bin/env python3
"""
Simulation study of low-cost headlamp levelling strategies on a Calgary-style
route.  SIMULATION ONLY - nothing here has been validated against a measurement.
Every number depends on the stated assumptions (ASSUMPTIONS dict, paper Sec. V).

Model
-----
* 4-DOF linear half-car (body heave zs, body pitch th [nose-up +], front and rear
  unsprung masses).  All stiffnesses, dampings, unsprung masses and tyre
  stiffnesses are stored PER AXLE (two wheels).
    - "mathworks": MathWorks "Automotive Suspension" example.  That model writes the
      axle forces as 2*Kf*(...) + 2*Cf*(...), so its 28/21 kN/m and 2.5/2.0 kN s/m
      are per-wheel values and are doubled here.  (Check: its stored initial heave,
      -0.1201 m, equals -M*g/(2*Kf + 2*Kr).)
    - "midsize": author-assumed production-like sedan, specified per axle.
  Unsprung mass (40 kg) and tyre stiffness (200 kN/m) are quarter-car values from
  arXiv:2605.05235 and are doubled to per-axle values.
* Road = grades + parabolic vertical curves (Calgary DGSS 2012 / Alberta HGDG K
  values) + ISO 8608 roughness (class B or C) + speed humps + potholes.
* Longitudinal load transfer: pitch moment (1-anti)*M*(ax + g sin(grade))*h_cg.
* Loads enter as external forces.  Standstill disturbances (suspension stiction,
  brake-hold release, occupant movement) are added to the measured tilt.
* MEMS accelerometer: ST AIS2IH-like error model.
* Glare: de Boer change from MEASURED low-beam photometry of 10 vehicle models
  (NHTSA FMVSS 108 compliance reports, data/low_beam_photometry.csv).

Run:  python levelling_sim.py   (writes figures to ../figs and results to ./results)
"""

import csv
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import numpy as np
from scipy.signal import cont2discrete, lfilter

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "..", "figs")
RES = os.path.join(HERE, "results")
PHOTOMETRY = os.path.join(HERE, "data", "low_beam_photometry.csv")

G = 9.81
DT = 0.01  # 100 Hz
N_MC = 300  # sensor units, mid-size car (half as many for MathWorks)
N_DRIVES = 60  # randomised drives
N_UNITS_PER_DRIVE = 10
DEC = 5  # decimation for storing/evaluating error series (20 Hz)
DEG = np.pi / 180.0

ASSUMPTIONS = dict(
    h_cg=0.55,
    anti_pitch=0.5,
    mu_wheel=40.0,
    kt_wheel=200e3,  # per wheel; doubled per axle
    trunk_behind_rear_axle=0.8,
    snow_behind_rear_axle=0.6,
    rear_seat_ahead_rear_axle=0.5,
    sensor_ahead_front_axle=0.7,
    plausibility_margin=1.2,  # limit = 1.2 x full-load pitch of the vehicle
    v_cutoff=0.56,  # wheel-speed sensor reads 0 below ~2 km/h
    tick_res=0.04,  # wheel-tick odometry resolution (m)
    temp_comp_residual=0.25,  # fraction of drift left after per-unit thermal cal
    eol_sens_residual=0.1,  # +-10 % -> +-1 % sensitivity after EOL calibration
    actuator_step_deg=0.05,
    stick_deg=0.10,  # standstill attitude scatter (stiction, brake hold): U(+-)
    stick_prob=0.5,  # chance of one attitude shift in a stop without a load event
    sway_deg=0.02,  # rms slow occupant movement at standstill
    door_lead_s=1.0,  # door/tailgate opens this long before the load changes
    no_door_threshold_deg=0.15,  # door-aware variant: smaller changes need a door event
    T_hot=30.0,
    T_cold=-30.0,
    tau_heat=600.0,
    tau_cool=1200.0,
    hump_len=3.7,
    hump_h=0.075,
    pothole_len=0.6,
    pothole_depth=0.05,
)


# ---------------------------------------------------------------- vehicle model
def vehicle(variant="mathworks") -> dict[str, Any]:
    """Parameter set; springs, dampers, unsprung mass and tyres are per axle."""
    if variant == "mathworks":  # per-wheel values of the example, doubled
        p: dict[str, Any] = dict(
            M=1200.0,
            I=2100.0,
            Lf=0.9,
            Lr=1.2,
            kf=2 * 28e3,
            kr=2 * 21e3,
            cf=2 * 2500.0,
            cr=2 * 2000.0,
        )
    else:  # "midsize": author-assumed, already per axle
        p = dict(
            M=1500.0, I=2600.0, Lf=1.15, Lr=1.55, kf=60e3, kr=55e3, cf=4500.0, cr=4200.0
        )
    a = ASSUMPTIONS
    p.update(mu=2 * a["mu_wheel"], kt=2 * a["kt_wheel"])
    p["x"] = dict(
        trunk=-(p["Lr"] + a["trunk_behind_rear_axle"]),
        snow=-(p["Lr"] + a["snow_behind_rear_axle"]),
        pass_=-(p["Lr"] - a["rear_seat_ahead_rear_axle"]),
    )
    p["x_s"] = p["Lf"] + a["sensor_ahead_front_axle"]
    full = sum(
        static_pitch(p, m, p["x"][k])[0]
        for k, m in (("trunk", 250.0), ("pass_", 150.0))
    )
    p["plaus"] = a["plausibility_margin"] * full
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
        (1700, 7.0, 10),  # sag, 60 km/h min K (Calgary)
        (2500, 4.0, 15),  # crest, 60 km/h (Calgary)
        (2950, 0.0, 15),
        (3300, -12.0, 7),  # crest onto 12 % residential hill (K=7, 50 km/h)
        (3750, 0.0, 6),  # sag at the bottom (K=6, 50 km/h)
        (4150, 8.0, 6),  # sag onto 8 % residential street
        (4485, 14.0, 2),  # driveway ramp break (+6 %), short transition
        (4510, 8.0, 2),
        (4700, -4.0, 7),  # crest K=7 (50 km/h)
        (5400, 0.0, 6),
        (6400, 5.0, 23),  # 70 km/h arterial, Alberta sag (headlight) K=23
        (7300, -5.0, 17),  # crest K=17 (70 km/h)
        (8300, 0.0, 23),
        (9400, -6.0, 17),
        (10200, 6.0, 23),  # sag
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
        s0 = st - L / 2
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
    amp = np.sqrt(2.0 * Gd * dn)  # single-sided cosine amplitudes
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
        z[m] += a["hump_h"] * 4 * u[m] * (1 - u[m])  # parabolic hump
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
    dict(st=2200, dwell=25),  # stop on +7 % grade (signal on hill)
    dict(st=2900, dwell=40),  # 4 % intersection approach
    dict(st=3900, dwell=20),
    dict(
        st=4480,
        dwell=900,
        engine_off=True,
        creep=6.0,  # parking on 8 % street -> driveway
        events=[(120, "trunk", 250.0, 20.0), (60, "snow", 50.0, 780.0)],
    ),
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
SPEED_ZONES = [(0, 60), (3200, 40), (4600, 50), (6200, 70), (11200, 50)]  # km/h
SNOW_SLIDE_STATION = 8100.0  # 50 kg of snow slides off the trunk lid while moving
HUMPS = [3450, 3600, 3900 + 120, 4250, 5000, 5100]
POTHOLES = [1200, 2050, 3700, 5600, 6900, 7750, 9100, 10400, 11650]


def zone_speed(s):
    v = SPEED_ZONES[0][1]
    for st, kmh in SPEED_ZONES:
        if s >= st:
            v = kmh
    return v / 3.6


def drive_cycle(stop_list=None):
    """Time-domain speed profile with stops, a creep move and load events."""
    a_acc, a_dec = 1.5, 2.0
    t, s, v = 0.0, 0.0, 0.0
    T, S, V, A = [], [], [], []
    stop_info = []
    idx = 0
    stops = (STOPS if stop_list is None else stop_list) + [dict(st=12000.0, dwell=5)]
    while idx < len(stops):
        target = stops[idx]["st"]
        while s < target - 1e-3:
            vz = zone_speed(s)
            dist = target - s
            v_brake = np.sqrt(max(2 * 1.8 * max(dist - 0.2, 0.0), 0.0))
            if v_brake <= v and dist < 250:
                acc = -min(
                    v * v / (2 * max(dist - 0.1, 0.05)), 3.0
                )  # constant-decel stop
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
            T.append(t)
            S.append(s)
            V.append(v)
            A.append(acc)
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
            T.append(t)
            S.append(s)
            V.append(vv)
            A.append(0.0)
        stop_info.append(
            dict(
                t0=t_stop0,
                t1=t,
                station=st["st"],
                engine_off=st.get("engine_off", False),
                events=st.get("events", []),
                creep=creep,
            )
        )
        idx += 1
    return (np.array(T), np.array(S), np.array(V), np.array(A), stop_info)


# ---------------------------------------------------------------- loads & temperature
def load_timeline(T, S, stop_info, p, snow_slides=True):
    """Arrays of added-load force Fz (N) and pitch moment My (N m) versus time."""
    Fz = np.zeros_like(T)
    My = np.zeros_like(T)
    snow = 0.0
    for si in stop_info:
        for tr, kind, m, ramp in si["events"]:
            x = p["x"][kind]
            frac = np.clip((T - si["t0"] - tr) / ramp, 0, 1)
            Fz += -m * G * frac
            My += -m * G * x * frac
            snow += m if kind == "snow" else 0.0
    if snow and snow_slides:  # snow slides off while moving
        frac = np.clip((T - T[np.argmax(S >= SNOW_SLIDE_STATION)]) / 0.5, 0, 1)
        Fz -= -snow * G * frac
        My -= -snow * G * p["x"]["snow"] * frac
    return Fz, My


def door_times(stop_info):
    """Door/tailgate openings (s).  Snow has no door signal."""
    lead = ASSUMPTIONS["door_lead_s"]
    return np.array(
        sorted(
            si["t0"] + max(e[0] - lead, 0.0)
            for si in stop_info
            for e in si["events"]
            if e[1] != "snow"
        )
    )


def temperature(T, stop_info):
    a = ASSUMPTIONS
    off = np.zeros_like(T, dtype=bool)
    for si in stop_info:
        if si["engine_off"]:
            off |= (T >= si["t0"] + 5) & (T < si["t1"] - 5)
    Tt = np.empty_like(T)
    x = a["T_cold"]
    for i in range(T.size):
        x += (
            (a["T_cold"] - x) * DT / a["tau_cool"]
            if off[i]
            else (a["T_hot"] - x) * DT / a["tau_heat"]
        )
        Tt[i] = x
    return Tt


def temperature_overnight(T, stop_info):
    """Key-off case: module warm (T_hot) until the parking reference has been taken, then a
    full soak to T_cold before key-on, i.e. 60 K between reference and final reading."""
    a = ASSUMPTIONS
    si = next(s for s in stop_info if s["engine_off"])
    t_c, t_h = si["t0"] + 60.0, si["t1"] - 5.0
    cool = a["T_cold"] + (a["T_hot"] - a["T_cold"]) * np.exp(
        -np.clip(T - t_c, 0, None) / 100.0
    )
    warm = a["T_hot"] + (a["T_cold"] - a["T_hot"]) * np.exp(
        -np.clip(T - t_h, 0, None) / a["tau_heat"]
    )
    return np.where(T < t_h, cool, warm)


# ---------------------------------------------------------------- simulate
def simulate(p, T, S, Acc, gamma, Fz, My, zr_fun):
    A, B, K, Bq = state_space(p)
    sysd: Any = cont2discrete((A, B, np.eye(8), np.zeros((8, 4))), DT, method="zoh")
    Ad, Bd = sysd[0], sysd[1]
    zr1 = zr_fun(S + p["Lf"])
    zr2 = zr_fun(S - p["Lr"])
    # inertial + grade load transfer, reduced by the anti-pitch fraction
    My_tot = (
        My
        + (1 - ASSUMPTIONS["anti_pitch"])
        * p["M"]
        * (Acc + G * np.sin(gamma))
        * ASSUMPTIONS["h_cg"]
    )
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


# ---------------------------------------------------------------- sensor
def accel_tilt(X, dX, Acc, unit, Tt, x_s, rng):
    """Measured tilt (rad) of a body-mounted 2-axis accelerometer at x_s ahead of the CG."""
    fv = np.gradient(dX[:, 0], DT) + x_s * np.gradient(dX[:, 1], DT) + G
    th = X[:, 1]
    fbx = Acc * np.cos(th) + fv * np.sin(th)
    fbz = -Acc * np.sin(th) + fv * np.cos(th)
    sig = unit["noise"] * G
    dT = Tt - 20.0
    mx = (
        (1 + unit["sx"]) * fbx
        + unit["cxz"] * fbz
        + (unit["bx"] + unit["dx"] * dT) * G
        + rng.normal(0, sig, th.size)
    )
    mz = (
        (1 + unit["sz"]) * fbz
        + (unit["bz"] + unit["dz"] * dT) * G
        + rng.normal(0, sig, th.size)
    )
    return np.arctan2(mx, mz)


def make_unit(rng):
    """One sensor unit.  Offset and drift limits are the datasheet's TYPICAL values."""
    return dict(
        bx=rng.uniform(-20e-3, 20e-3),
        bz=rng.uniform(-20e-3, 20e-3),
        dx=rng.uniform(-0.2e-3, 0.2e-3),
        dz=rng.uniform(-0.2e-3, 0.2e-3),
        sx=rng.uniform(-0.10, 0.10),
        sz=rng.uniform(-0.10, 0.10),
        cxz=rng.uniform(-0.004, 0.004),
        noise=90e-6 * np.sqrt(50.0),
        tcomp_err=rng.uniform(-1, 1) * ASSUMPTIONS["temp_comp_residual"],
        cam_bias=rng.normal(0, 0.1) * DEG,
        seed=int(rng.integers(1 << 31)),
    )


def eol_calibrated(unit):
    """End-of-line two-position calibration: reduces the sensitivity error only."""
    r = ASSUMPTIONS["eol_sens_residual"]
    return dict(unit, sx=unit["sx"] * r, sz=unit["sz"] * r)


def standstill_disturbance(T, stop_info, rng, stick_deg=None):
    """Pseudo-tilt (rad) at standstill.  Suspension stiction and brake hold park the body
    slightly away from equilibrium; that offset is redrawn at each load event, and in half of
    the other stops once at a random time.  Slow occupant sway is added.  Driving shakes the
    body back to equilibrium, so a redrawn offset becomes an error of a stop-referenced
    estimate."""
    a = ASSUMPTIONS
    amp = (a["stick_deg"] if stick_deg is None else stick_deg) * DEG
    D = np.zeros_like(T)
    for si in stop_info:
        i0, i1 = np.searchsorted(T, [si["t0"], si["t1"]])
        seg = np.full(i1 - i0, rng.uniform(-amp, amp))
        times = [e[0] + e[3] for e in si["events"]]
        if not times and rng.random() < a["stick_prob"]:
            times = [rng.uniform(4.0, max(si["t1"] - si["t0"] - 2.0, 5.0))]
        for t in times:
            seg[int(t / DT) :] = rng.uniform(-amp, amp)
        if stick_deg != 0:
            b = DT / (2.0 + DT)
            w = np.asarray(lfilter([b], [1, -(1 - b)], rng.normal(0, 1, seg.size)))
            seg = seg + w * a["sway_deg"] * DEG * np.sqrt((2 - b) / b)
        D[i0:i1] = seg
    return D


# ---------------------------------------------------------------- strategies
PRE_LAUNCH = 0.5  # s; final-sample lead for estimators without a settling window


def quantize(c, step):
    return np.round(c / step) * step


def stop_windows(V):
    """Standstills as the ECU sees them (speed signal reads 0 below the cut-off)."""
    zero = V <= ASSUMPTIONS["v_cutoff"]
    d = np.diff(zero.astype(int), prepend=0, append=0)
    return [
        (a, b)
        for a, b in zip(np.where(d == 1)[0], np.where(d == -1)[0])
        if (b - a) * DT > 3.0
    ]


def run_naive(V, th, runs):
    """Single samples: reference 1 s after speed reads zero, final one PRE_LAUNCH s before the
    speed signal becomes non-zero (from a buffer; later samples contain the launch)."""
    step = ASSUMPTIONS["actuator_step_deg"] * DEG
    c = np.zeros_like(V)
    corr = 0.0
    for a, b in runs:
        i_ref = min(a + int(1.0 / DT), b - 1)
        i_end = max(b - 1 - int(PRE_LAUNCH / DT), i_ref)
        corr -= th[i_end] - th[i_ref]
        c[i_ref:] = quantize(corr, step)
    return c


def run_gated(
    V,
    th,
    Tt,
    unit,
    runs,
    plaus,
    settle=True,
    tcomp=True,
    gate=True,
    plausible=True,
    doors=None,
):
    """Gated stop-referenced estimator (Algorithm 1).  `doors`: opening times (s) enable the
    door-aware variant."""
    a_ = ASSUMPTIONS
    step = a_["actuator_step_deg"] * DEG
    n1 = int(1.0 / DT)
    if tcomp:
        k = 1 + unit["tcomp_err"]
        dT = Tt - 20.0
        th = th - k * dT * (unit["dx"] * np.cos(th) - unit["dz"] * np.sin(th))
    c = np.zeros_like(V)
    corr = 0.0
    for a, b in runs:
        if (
            gate
        ):  # wheel ticks only: the ECU has no other motion signal below the cut-off
            ticks = np.floor(np.cumsum(V[a:b] * DT) / a_["tick_res"])
            still = np.concatenate([[True], np.diff(ticks) == 0])
            dd = np.diff(still.astype(int), prepend=0, append=0)
            subs = [
                (x + a, y + a)
                for x, y in zip(np.where(dd == 1)[0], np.where(dd == -1)[0])
                if (y - x) * DT > 3.5
            ]
        else:
            subs = [(a, b)]
        for x0, x1 in subs:
            door = None
            if doors is not None:
                inside = doors[(doors / DT >= x0 - n1) & (doors / DT < x1)]
                door = inside[0] if inside.size else None
            if settle:
                r0, r1 = x0 + int(2.5 / DT), x0 + int(3.5 / DT)
                if (
                    door is not None and door / DT < r1
                ):  # door opens before the body has settled:
                    r0 = max(
                        x0, int(door / DT)
                    )  # take the reference now, before the load
                    r1 = r0 + n1
                ref = th[r0:r1].mean()
                e1, fin = x1, None
                while e1 - n1 > r1:  # last stable 1 s window before departure
                    w = th[e1 - n1 : e1]
                    if w.std() < 0.1 * DEG:
                        fin = w.mean()
                        break
                    e1 -= n1 // 2
                if fin is None:
                    continue
            else:
                e1 = x1
                ref, fin = (
                    th[min(x0 + n1, x1 - 1)],
                    th[max(x1 - 1 - int(PRE_LAUNCH / DT), x0)],
                )
            delta = fin - ref
            if plausible and abs(delta) > plaus:
                continue
            if (
                doors is not None
                and door is None
                and abs(delta) < a_["no_door_threshold_deg"] * DEG
            ):
                continue
            corr -= delta
            c[e1 - 1 :] = quantize(corr, step)
    return c


def _semi_static(phi_hat, tau=3.0):
    """First-order low-pass, 0.1 deg deadband, actuator quantisation."""
    al = DT / (tau + DT)
    y = np.asarray(lfilter([al], [1.0, -(1.0 - al)], phi_hat))
    step = ASSUMPTIONS["actuator_step_deg"] * DEG
    c = np.empty_like(y)
    cur = 0.0
    for i in range(y.size):
        if abs(-y[i] - cur) > 0.1 * DEG:
            cur = quantize(-y[i], step)
        c[i] = cur
    return c


def rear_ratio(p, mass, where):
    """Calibration of a rear-only ride-height sensor: true pitch / rear deflection."""
    th, q = static_pitch(p, mass, p["x"][where])
    return th / (q[0] - p["Lr"] * q[1] - q[3])


def run_rear_sensor(X, p, ratio, rng):
    d_r = X[:, 0] - p["Lr"] * X[:, 1] - X[:, 3]
    return _semi_static(ratio * (d_r + rng.normal(0, 0.3e-3, d_r.size)))


def run_dual_sensor(X, p, rng):
    """Front + rear ride-height sensors: difference over wheelbase (misses tyre deflection)."""
    d_f = X[:, 0] + p["Lf"] * X[:, 1] - X[:, 2] + rng.normal(0, 0.3e-3, X.shape[0])
    d_r = X[:, 0] - p["Lr"] * X[:, 1] - X[:, 3] + rng.normal(0, 0.3e-3, X.shape[0])
    return _semi_static((d_f - d_r) / (p["Lf"] + p["Lr"]))


def run_camera(V, Acc, phi_true, unit, rng):
    """ILLUSTRATIVE camera model (no published accuracy): valid above 8 m/s, tau 10 s."""
    ok = (V > 8.0) & (np.abs(Acc) < 1.0)
    meas = phi_true[ok] + unit["cam_bias"] + rng.normal(0, 0.1 * DEG, ok.sum())
    al = DT / (10.0 + DT)
    y = lfilter([al], [1.0, -(1.0 - al)], meas)
    idx = np.maximum.accumulate(np.where(ok, np.arange(ok.size), -1))
    est = np.where(idx >= 0, y[np.clip(np.cumsum(ok) - 1, 0, None)], 0.0)
    return quantize(-est, ASSUMPTIONS["actuator_step_deg"] * DEG)


def run_manual(T, phi_qs, stop_info):
    """Ideal thumbwheel use: at each stop with a load change the driver selects the nearest
    of six detents (0, -0.6, ..., -3.0 deg)."""
    detents = -np.arange(0, 3.01, 0.6) * DEG
    c = np.zeros_like(T)
    for si in stop_info:
        if si["events"]:
            i1 = np.searchsorted(T, si["t1"]) - 1
            c[i1:] = detents[np.argmin(np.abs(detents + phi_qs[i1]))]
    return c


# ---------------------------------------------------------------- glare: measured photometry
BETA = np.array([2.0, 1.0, 0.5, 0.0, -0.86])  # deg above the beam axis
BETA_COLS = ["2.0U_4L", "1.0U_1.5L-L", "0.5U_1.5L-L", "H_4L", "0.86D_3.5L"]


def load_photometry(path=PHOTOMETRY):
    """{vehicle: dict(source, n, cd)}; cd = median over samples at the BETA angles."""
    rows = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            rows.setdefault((r["vehicle"], r["source"]), []).append(
                [float(r[c]) for c in BETA_COLS]
            )
    return {
        v: dict(source=s, n=len(x), cd=np.median(np.array(x), axis=0))
        for (v, s), x in rows.items()
    }


def eye_angle(d, dh=0.48, aim_deg=0.0):
    """Elevation of the oncoming eye above the beam axis (deg).  aim_deg < 0 = aimed down."""
    return np.degrees(np.arctan(dh / d)) - aim_deg


def intensity(cd, beta):
    """Intensity toward elevation beta; linear in log10(cd) between measured points and held
    constant outside them."""
    return 10 ** np.interp(-np.asarray(beta, float), -BETA, np.log10(cd))


def delta_w(dtheta, source, lamps, d=50.0, dh=0.48, aim_deg=0.0):
    """de Boer change for an upward aim error dtheta (deg): (median, worst, best) over models."""
    b0 = eye_angle(d, dh, aim_deg)
    dw = np.array(
        [
            -2
            * np.log10(
                intensity(l["cd"], b0 - np.asarray(dtheta)) / intensity(l["cd"], b0)
            )
            for l in lamps.values()
            if l["source"] == source
        ]
    )
    return np.median(dw, 0), dw.min(0), dw.max(0)


def w_scb(E, L_A=1.0, theta_arcmin=300.0):
    """Schmidt-Clausen--Bindels de Boer rating for one source."""
    return 5.0 - 2 * np.log10(
        E / (0.003 * (1 + np.sqrt(L_A / 0.04)) * theta_arcmin**0.46)
    )


def photometry_tables(lamps):
    out: dict[str, Any] = dict(
        models={
            v: dict(source=l["source"], n=l["n"], cd=l["cd"].tolist())
            for v, l in lamps.items()
        }
    )
    dth = [0.25, 0.5, 0.75, 1.0, 1.4]
    sens = {}
    for tag, d, aim in (
        ("50m", 50.0, 0.0),
        ("100m", 100.0, 0.0),
        ("50m_aim-1.25%", 50.0, -np.degrees(np.arctan(0.0125))),
    ):
        sens[tag] = dict(eye_angle=float(eye_angle(d, aim_deg=aim)))
        for s in ("halogen", "LED", "HID"):
            sens[tag][s] = {
                str(x): [
                    float(np.round(v, 3)) for v in delta_w(x, s, lamps, d, 0.48, aim)
                ]
                for x in dth
            }
    out["dW"] = sens
    worked = {}
    for s in ("halogen", "LED", "HID"):
        for x in (0.0, 0.5, 1.0, 1.4):
            E = np.median(
                [
                    2 * intensity(l["cd"], eye_angle(50.0) - x) / 2500.0
                    for l in lamps.values()
                    if l["source"] == s
                ]
            )
            worked[f"{s}_{x}"] = dict(E=float(E), W=float(w_scb(E)))
    out["worked_50m"] = worked
    out["W_sensitivity_1lx"] = {
        f"L_A={la},theta={th}": float(w_scb(1.0, la, th))
        for la in (0.02, 0.1, 1.0)
        for th in (120, 240, 300)
    }
    return out


# ---------------------------------------------------------------- metrics
def stats(e_rad, mask, lamps=None):
    e = (e_rad[..., mask] / DEG).ravel()
    a = np.abs(e)
    up = float(np.percentile(e, 95))
    r = dict(
        rms=float(np.sqrt(np.mean(a**2))),
        p95=float(np.percentile(a, 95)),
        p95_up=up,
        p05=float(np.percentile(e, 5)),
        out025=float(100 * np.mean(a > 0.25)),
        out030=float(100 * np.mean(a > 0.30)),
    )
    if lamps is not None:
        for s in ("halogen", "LED"):
            r[f"dW_{s}"] = float(delta_w(max(up, 0.0), s, lamps)[0])
        r["dW_is_bound"] = bool(up > eye_angle(50.0) + 0.86)
    return r


def cutoff_reach(p05_deg, lamp_h=0.6, aim=0.0125):
    """Road intercept (m) of the cutoff of a lamp aimed at -1.25 %, shifted by the P5 error."""
    return lamp_h / np.tan(np.arctan(aim) - min(p05_deg, 0.0) * DEG)


# ---------------------------------------------------------------- experiments
STRATEGIES = [
    "None",
    "Oracle semi-static (ideal)",
    "Manual (ideal use)",
    "Rear sensor, rear-seat cal.",
    "Rear sensor, trunk cal.",
    "Front + rear sensors",
    "SR naive",
    "SR gated",
    "SR gated + EOL",
    "SR gated + EOL + door",
    "EOL, no temp. comp.",
    "EOL, no settling",
    "EOL, no motion gate",
    "EOL, no plausibility",
    "Camera FOE (illustrative)",
]
SHOW = [
    "SR naive",
    "Rear sensor, rear-seat cal.",
    "SR gated",
    "SR gated + EOL",
    "SR gated + EOL + door",
]
CORE = ["SR naive", "SR gated", "SR gated + EOL", "SR gated + EOL + door"]
_S = {}


def road_setup() -> dict[str, Any]:
    pvis, length = build_geometry()
    ds = 0.05
    s_grid = np.arange(-20.0, length + 40.0, ds)
    grade, elev = grade_profile(s_grid, pvis)
    rough = {
        "B": iso8608_profile(s_grid.size, ds, 64e-6, np.random.default_rng(7))
        + discrete_events(s_grid, HUMPS, []),
        "C": iso8608_profile(s_grid.size, ds, 256e-6, np.random.default_rng(8))
        + discrete_events(s_grid, HUMPS, POTHOLES),
    }
    return dict(s=s_grid, grade=grade, elev=elev, rough=rough)


def drive(variant, rc, stop_list=None, overnight=False, rough=None) -> dict[str, Any]:
    """One vehicle simulation; returns everything the estimators and metrics need."""
    if "road" not in _S:
        _S["road"] = road_setup()
    road = _S["road"]
    T, S, V, Acc, si = drive_cycle(stop_list)
    p = vehicle(variant)
    gamma = np.interp(S, road["s"], np.arctan(road["grade"]))
    Fz, My = load_timeline(T, S, si, p)
    z = road["elev"] + (road["rough"][rc] if rough is None else rough)
    X, dX = simulate(p, T, S, Acc, gamma, Fz, My, lambda x: np.interp(x, road["s"], z))
    _, _, K, Bq = state_space(p)
    phi_qs = (np.stack([0 * Fz, 0 * Fz, Fz, My], 1) @ np.linalg.solve(K, Bq).T)[:, 1]
    return dict(
        p=p,
        T=T,
        S=S,
        V=V,
        Acc=Acc,
        si=si,
        gamma=gamma,
        Fz=Fz,
        X=X,
        dX=dX,
        phi_qs=phi_qs,
        phi=X[:, 1] - gamma,
        Tt=(temperature_overnight if overnight else temperature)(T, si),
        runs=stop_windows(V),
        doors=door_times(si),
    )


def run_units(D, n, names, seed=99, stick_deg=None):
    """Monte Carlo over sensor units; returns {strategy: [n x time] correction (rad)}."""
    p, V, Tt, runs = D["p"], D["V"], D["Tt"], D["runs"]
    out = {nm: np.empty((n, D["T"][::DEC].size), dtype=np.float32) for nm in names}
    urng = np.random.default_rng(seed)
    opts = {
        "SR gated + EOL": {},
        "SR gated + EOL + door": dict(doors=D["doors"]),
        "EOL, no temp. comp.": dict(tcomp=False),
        "EOL, no settling": dict(settle=False),
        "EOL, no motion gate": dict(gate=False),
        "EOL, no plausibility": dict(plausible=False),
    }
    for k in range(n):
        u = make_unit(urng)
        rng = np.random.default_rng(u["seed"])
        dist = standstill_disturbance(D["T"], D["si"], rng, stick_deg)
        raw = (
            accel_tilt(
                D["X"],
                D["dX"],
                D["Acc"],
                u,
                Tt,
                p["x_s"],
                np.random.default_rng(u["seed"] + 1),
            )
            + dist
        )
        ue = eol_calibrated(u)
        cal = (
            accel_tilt(
                D["X"],
                D["dX"],
                D["Acc"],
                ue,
                Tt,
                p["x_s"],
                np.random.default_rng(u["seed"] + 1),
            )
            + dist
        )
        for nm in names:
            if nm == "SR naive":
                c = run_naive(V, raw, runs)
            elif nm == "SR gated":
                c = run_gated(V, raw, Tt, u, runs, p["plaus"])
            elif nm == "Camera FOE (illustrative)":
                c = run_camera(V, D["Acc"], D["phi"], u, rng)
            else:
                c = run_gated(V, cal, Tt, ue, runs, p["plaus"], **opts[nm])
            out[nm][k] = c[::DEC]
    return out


def slide_time(D):
    return D["T"][np.argmax(D["S"] >= SNOW_SLIDE_STATION)]


def case_main(args):
    """Main scripted drive: every strategy, one vehicle/road case."""
    variant, rc, n = args
    lamps = load_photometry()
    D = drive(variant, rc)
    p, q = D["p"], D["phi_qs"]
    rng = np.random.default_rng(20261212)
    c = {
        "None": 0 * q,
        "Oracle semi-static (ideal)": -q,
        "Manual (ideal use)": run_manual(D["T"], q, D["si"]),
        "Rear sensor, rear-seat cal.": run_rear_sensor(
            D["X"], p, rear_ratio(p, 150.0, "pass_"), rng
        ),
        "Rear sensor, trunk cal.": run_rear_sensor(
            D["X"], p, rear_ratio(p, 250.0, "trunk"), rng
        ),
        "Front + rear sensors": run_dual_sensor(D["X"], p, rng),
    }
    c = {k: v[None, ::DEC] for k, v in c.items()}
    c.update(run_units(D, n, [s for s in STRATEGIES if s not in c]))
    drv = (D["V"] > 1.0)[::DEC]
    pre = drv & (D["T"][::DEC] < slide_time(D))
    res = {}
    for nm in STRATEGIES:
        e = q[None, ::DEC] + c[nm]
        tot = D["phi"][None, ::DEC] + c[nm]
        res[nm] = dict(
            level=stats(e, drv), level_pre=stats(e, pre), total=stats(tot, drv, lamps)
        )
        res[nm]["reach"] = float(cutoff_reach(res[nm]["level"]["p05"]))
    keep = None
    if (variant, rc) == ("midsize", "C"):
        keep = dict(
            T=D["T"][::DEC],
            V=D["V"][::DEC],
            phi=D["phi"][::DEC],
            phi_qs=q[::DEC],
            c={k: c[k] for k in SHOW},
        )
    # how the scripted creep is read by an estimator without a motion gate
    i = int(np.argmax([s["creep"] for s in D["si"]]))
    a, b = np.searchsorted(D["T"], [D["si"][i]["t0"] + 25.0, D["si"][i]["t0"] + 55.0])
    creep = dict(
        grade_before=float(100 * np.tan(D["gamma"][a])),
        grade_after=float(100 * np.tan(D["gamma"][b])),
        tilt_change=float(np.degrees(D["X"][b, 1] - D["X"][a, 1])),
    )
    return f"{variant}_{rc}", res, keep, creep


def p95_core(D, n, seed=99, stick_deg=None, names=CORE):
    """P95 |levelling error| (deg), whole route and before the snow slide ("... [pre]")."""
    drv = (D["V"] > 1.0)[::DEC]
    pre = drv & (D["T"][::DEC] < slide_time(D))
    q = D["phi_qs"][None, ::DEC]
    c = {"None": np.zeros_like(q), **run_units(D, n, names, seed, stick_deg)}
    r = {}
    for tag, m in (("", drv), (" [pre]", pre)):
        r.update(
            {
                k + tag: float(np.percentile(np.abs((q + v)[:, m]) / DEG, 95))
                for k, v in c.items()
            }
        )
    return r


def shifted_loads(delay):
    """Main schedule with the three post-parking load events starting `delay` s after standstill."""
    out = []
    for st in STOPS:
        st = dict(st)
        if "events" in st and not st.get("engine_off"):
            st["events"] = [(delay, k, m, 3.0) for (_, k, m, _) in st["events"]]
        out.append(st)
    return out


def with_creep(length):
    return [dict(st, creep=length) if "creep" in st else st for st in STOPS]


def case_sweep(args):
    kind, x, n = args
    if kind == "creep":
        return kind, x, p95_core(drive("midsize", "C", with_creep(x)), n)
    if kind == "delay":
        return kind, x, p95_core(drive("midsize", "C", shifted_loads(x)), n)
    if kind == "stick":
        return kind, x, p95_core(drive("midsize", "C"), n, stick_deg=x)
    # "soak": x = 1 -> 60 K key-off/key-on swing across the parking stop
    return (
        kind,
        x,
        p95_core(
            drive("midsize", "C", overnight=bool(x)),
            n,
            names=["SR gated + EOL", "EOL, no temp. comp."],
        ),
    )


def random_stops(rng):
    """Randomised schedule: load size and timing, creep (half the drives), snow (half)."""

    def logu(a, b):
        return float(np.exp(rng.uniform(np.log(a), np.log(b))))

    trunk = float(rng.uniform(50, 250))
    people = float(rng.choice([75.0, 150.0, 225.0]))
    creep = float(rng.uniform(1, 6)) if rng.random() < 0.5 else 0.0
    out = []
    for st in STOPS:
        st = dict(st)
        if st.get("engine_off"):
            st["creep"] = creep
            t = logu(0.5, 60.0) + (55.0 if creep else 0.0)
            st["events"] = [(t, "trunk", trunk, float(rng.uniform(3, 20)))]
            if rng.random() < 0.5:
                st["events"].append((60, "snow", 50.0, 780.0))
        elif "events" in st:
            kind, sgn = st["events"][0][1], np.sign(st["events"][0][2])
            st["dwell"] = max(st["dwell"], 70)
            st["events"] = [
                (
                    logu(0.5, 40.0),
                    kind,
                    float(sgn * (trunk if kind == "trunk" else people)),
                    float(rng.uniform(3, 15)),
                )
            ]
        out.append(st)
    return out


def case_random(k):
    rng = np.random.default_rng(5000 + k)
    if "road" not in _S:
        _S["road"] = road_setup()
    s = _S["road"]["s"]
    rough = iso8608_profile(s.size, 0.05, 256e-6, rng) + discrete_events(
        s, HUMPS, POTHOLES
    )
    stops = random_stops(rng)
    D = drive("midsize", "C", stops, rough=rough)
    drv = (D["V"] > 1.0)[::DEC]
    q = D["phi_qs"][None, ::DEC]
    e = {"None": np.abs(q[:, drv]) / DEG}
    e.update(
        {
            nm: np.abs((q + c)[:, drv]) / DEG
            for nm, c in run_units(D, N_UNITS_PER_DRIVE, CORE, seed=9000 + k).items()
        }
    )
    creep = next(s["creep"] for s in stops if "creep" in s)
    return dict(
        creep=creep, err={nm: x[:, ::5].astype(np.float32) for nm, x in e.items()}
    )


def summarise_random(runs, seed=1):
    """Pooled P95 and time outside the band, with 95 % bootstrap intervals over drives."""
    rng = np.random.default_rng(seed)
    out = {}
    none95 = np.array([np.percentile(r["err"]["None"], 95) for r in runs])
    has_creep = np.array([r["creep"] > 0 for r in runs])
    for nm in ["None"] + CORE:
        errs = [r["err"][nm].ravel() for r in runs]
        idx = rng.integers(0, len(errs), (300, len(errs)))
        boot = [np.percentile(np.concatenate([errs[i] for i in ii]), 95) for ii in idx]
        per = np.array([np.percentile(x, 95) for x in errs])
        pool = np.concatenate(errs)
        out[nm] = dict(
            p95=float(np.percentile(pool, 95)),
            ci=[float(v) for v in np.percentile(boot, [2.5, 97.5])],
            out025=float(100 * np.mean(pool > 0.25)),
            out030=float(100 * np.mean(pool > 0.30)),
            median_drive_p95=float(np.median(per)),
            p95_creep=float(
                np.percentile(
                    np.concatenate([e for e, h in zip(errs, has_creep) if h]), 95
                )
            ),
            p95_no_creep=float(
                np.percentile(
                    np.concatenate([e for e, h in zip(errs, has_creep) if not h]), 95
                )
            ),
            pct_drives_worse_than_none=float(100 * np.mean(per > none95)),
            pct_creep_drives_worse_than_none=float(
                100 * np.mean((per > none95)[has_creep])
            ),
        )
    out["n_creep"] = int(has_creep.sum())
    return out


def multi_week(days=60, n=4000, seed=11, gaussian_drift=False):
    """Event-level model of accumulated error over weeks (no vehicle dynamics).

    Each day: one overnight key-off/key-on comparison with a soak of U(10, 60) K, two
    load/unload pairs, 10 stops without load change, and a 2 % chance of an in-motion load
    shift U(+-0.3 deg).  Errors per event follow the route simulation's assumptions.  The
    in-motion correction uses the example values of US RE49,609 (resolution 0.04, threshold
    0.1, step 0.03 deg), evaluated 20 times a day (assumed)."""
    a = ASSUMPTIONS
    rng = np.random.default_rng(seed)
    dx = rng.normal(0, 0.2e-3, n) if gaussian_drift else rng.uniform(-0.2e-3, 0.2e-3, n)
    kres = rng.uniform(-1, 1, n) * a["temp_comp_residual"]
    sens = rng.uniform(-0.01, 0.01, n)

    def u():
        return rng.uniform(-a["stick_deg"], a["stick_deg"], n)

    var = {
        "No temp. comp.": dict(tc=False),
        "Temp. comp.": dict(tc=True),
        "Temp. comp. + door rule": dict(tc=True, door=True),
        "+ in-motion correction": dict(tc=True, door=True, fix=True),
    }
    err = {k: np.zeros(n) for k in var}
    hist = {k: [] for k in var}
    for _ in range(days):
        therm = np.degrees(dx * rng.uniform(10, 60, n))
        ev = [(True, (u() - u()) + sens * m) for m in (1.5, -1.5, 0.5, -0.5)]
        ev += [
            (False, np.where(rng.random(n) < a["stick_prob"], u() - u(), 0.0))
            for _ in range(10)
        ]
        shift = np.where(rng.random(n) < 0.02, rng.uniform(-0.3, 0.3, n), 0.0)
        night = u() - u()
        noise = rng.normal(0, 0.04, (20, n))
        for k, o in var.items():
            e = err[k]
            for has_door, d in [
                (False, therm * (kres if o["tc"] else 1.0) + night)
            ] + ev:
                if o.get("door") and not has_door:
                    d = np.where(np.abs(d) < a["no_door_threshold_deg"], 0.0, d)
                e -= d
            e += shift
            if o.get("fix"):
                for z in noise:
                    m = e + z
                    e -= np.where(np.abs(m) > 0.1, 0.03 * np.sign(m), 0.0)
            hist[k].append(float(np.percentile(np.abs(e), 95)))
    return hist


def overnight(n=100_000):
    """One warm-to-cold (60 K) reference comparison; uniform and Gaussian drift spread."""
    r = np.random.default_rng(5)
    resid = r.uniform(-1, 1, n) * ASSUMPTIONS["temp_comp_residual"]
    out = {}
    for nm, dx in (
        ("uniform", r.uniform(-0.2e-3, 0.2e-3, n)),
        ("gaussian", r.normal(0, 0.2e-3, n)),
    ):
        for tag, e in (
            ("uncomp", np.degrees(np.abs(dx) * 60)),
            ("comp", np.degrees(np.abs(dx * resid) * 60)),
        ):
            out[f"{nm}_{tag}"] = dict(
                p95=float(np.percentile(e, 95)),
                max=float(e.max()),
                pct_gt025=float(100 * np.mean(e > 0.25)),
                pct_gt015=float(100 * np.mean(e > 0.15)),
            )
    return out


# ---------------------------------------------------------------- vertical curves
CURVES = {
    "Calgary crest 50 km/h (K=7)": (7, "crest", 50, 65.0),
    "Calgary sag 50 km/h (K=6)": (6, "sag", 50, 65.0),
    "Calgary crest 60 km/h (K=15)": (15, "crest", 60, 85.0),
    "Alberta crest 70 km/h (K=17)": (17, "crest", 70, None),
    "Alberta sag 70 km/h (K=23)": (23, "sag", 70, None),
    "Alberta sag 100 km/h (K=45)": (45, "sag", 100, None),
    "Alberta crest 100 km/h (K=52)": (52, "crest", 100, None),
}


def eye_shift(S, K, A=None):
    """Largest displacement (deg) of the eye from the beam axis for two vehicles S apart.
    A = grade change (%).  S/(200K) needs both vehicles on the curve, i.e. A >= S/K; on a
    shorter curve, of length AK < S, the maximum is (A/100)(1 - AK/(2S))."""
    if A is None or A >= S / K:
        return float(np.degrees(S / (200 * K)))
    return float(np.degrees(A / 100.0 * (1 - A * K / (2 * S))))


def vertical_curves():
    out = {}
    for nm, (K, kind, v, S_) in CURVES.items():
        S_ = S_ or 0.2778 * v * 2.5 + 0.0386 * v**2 / 3.4  # Alberta HGDG SSD (m)
        out[nm] = dict(
            K=K,
            kind=kind,
            S=S_,
            A_needed=S_ / K,
            rel_pitch_deg=float(np.degrees(S_ / (100 * K))),
            shift_max_deg=eye_shift(S_, K),
            shift_A4_deg=eye_shift(S_, K, 4.0),
            closing_time_s=S_ / (2 * v / 3.6),
            S_los=(
                float(np.sqrt(200 * K) * (np.sqrt(0.6) + np.sqrt(1.08)))
                if kind == "crest"
                else None
            ),
        )
    pv, _ = build_geometry()
    out["route_crests"] = [
        dict(station=pv[i][0], A=pv[i - 1][1] - pv[i][1], K=pv[i][2])
        for i in range(1, len(pv))
        if pv[i][1] < pv[i - 1][1]
    ]
    return out


def vehicle_table():
    out = {}
    for v in ("mathworks", "midsize"):
        p = vehicle(v)
        A, _, K, Bq = state_space(p)
        ev = np.linalg.eigvals(A)

        def sp(m, k):
            return float(static_pitch(p, m, p["x"][k])[0] / DEG)

        def mom(g):
            My = (1 - ASSUMPTIONS["anti_pitch"]) * p["M"] * G * ASSUMPTIONS["h_cg"] * g
            return float(np.linalg.solve(K, Bq @ np.array([0, 0, 0, My]))[1] / DEG)

        out[v] = {
            "trunk 250 kg": sp(250, "trunk"),
            "snow 50 kg": sp(50, "snow"),
            "passengers 150 kg": sp(150, "pass_"),
            "braking 0.75 g": mom(-0.75),
            "7 % grade": mom(np.sin(np.arctan(0.07))),
            "plausibility limit": float(p["plaus"] / DEG),
            "modes (Hz, zeta)": sorted(
                {
                    (
                        round(float(abs(e)) / 2 / np.pi, 2),
                        round(float(-e.real / abs(e)), 2),
                    )
                    for e in ev
                }
            ),
        }
    return out


# ---------------------------------------------------------------- main
def run_all(workers=None):
    """Run every experiment in parallel.  Returns (results dict, plot data, main drive)."""
    t0 = time.time()
    cases = [
        (v, r, N_MC if v == "midsize" else N_MC // 2)
        for v in ("mathworks", "midsize")
        for r in ("B", "C")
    ]
    sweeps = (
        [("creep", x, 100) for x in (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0)]
        + [("delay", x, 100) for x in (0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0)]
        + [("stick", x, 100) for x in (0.0, 0.05, 0.1, 0.2)]
        + [("soak", x, 100) for x in (0, 1)]
    )
    results, keep, creep, sw = {}, None, None, {}
    with ProcessPoolExecutor(
        workers or max(1, min(8, (os.cpu_count() or 2) - 2))
    ) as ex:
        fm = [ex.submit(case_main, c) for c in cases]
        fs = [ex.submit(case_sweep, s) for s in sweeps]
        rnd = list(ex.map(case_random, range(N_DRIVES)))
        for f in fs:
            kind, x, r = f.result()
            sw.setdefault(kind, {})[str(x)] = r
        for f in fm:
            key, r, k, cr = f.result()
            results[key] = r
            keep = k or keep
            creep = cr if key == "midsize_C" else creep
    D = drive("midsize", "C")
    out = dict(
        assumptions=ASSUMPTIONS,
        n_mc=N_MC,
        duration_s=float(D["T"][-1]),
        length_m=float(D["S"][-1]),
        n_stops=len(D["si"]),
        t_slide=float(slide_time(D)),
        temp_range=[float(D["Tt"].min()), float(D["Tt"].max())],
        vehicles=vehicle_table(),
        results=results,
        creep_event=creep,
        sweeps=sw,
        random_drives=dict(
            n=N_DRIVES, units=N_UNITS_PER_DRIVE, **summarise_random(rnd)
        ),
        multi_week=dict(uniform=multi_week(), gaussian=multi_week(gaussian_drift=True)),
        overnight_60K=overnight(),
        vertical_curves=vertical_curves(),
        photometry=photometry_tables(load_photometry()),
    )
    print(f"experiments finished in {time.time() - t0:.0f} s")
    return out, keep, D


def save_results(out):
    os.makedirs(RES, exist_ok=True)
    with open(os.path.join(RES, "results.json"), "w") as f:
        json.dump(out, f, indent=1)


def main():
    out, keep, D = run_all()
    save_results(out)
    make_figures(out, keep, D)


# ---------------------------------------------------------------- figures
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
GRAY = "#555555"
COL = {
    "None": C[6],
    "SR naive": C[2],
    "Rear sensor, rear-seat cal.": C[1],
    "SR gated": C[3],
    "SR gated + EOL": C[0],
    "SR gated + EOL + door": C[5],
}
STY = {
    "None": ":",
    "SR naive": "-.",
    "Rear sensor, rear-seat cal.": (0, (1, 1)),
    "SR gated": "-",
    "SR gated + EOL": (0, (4, 1.5)),
    "SR gated + EOL + door": "-",
}
MRK = {
    "None": "x",
    "SR naive": "s",
    "SR gated": "^",
    "SR gated + EOL": "o",
    "SR gated + EOL + door": "D",
}


def use_style():
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.size": 7.5,
            "font.family": "serif",
            "axes.linewidth": 0.6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": "#e4e4e4",
            "grid.linewidth": 0.5,
            "lines.linewidth": 1.2,
            "legend.frameon": False,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.02,
        }
    )
    return plt


def fig_beam(lamps):
    """Measured intensity on the oncoming side of the beam, one line per vehicle model."""
    plt = use_style()
    fig, ax = plt.subplots(figsize=(3.5, 2.7))
    col = dict(halogen=C[0], LED=C[1], HID=C[5])
    sty = dict(halogen="-", LED="--", HID="-.")
    mk = dict(halogen="o", LED="s", HID="D")
    seen = set()
    for l in lamps.values():
        s = l["source"]
        n = sum(x["source"] == s for x in lamps.values())
        ax.plot(
            BETA,
            l["cd"],
            ls=sty[s],
            marker=mk[s],
            ms=3,
            lw=0.9,
            color=col[s],
            alpha=0.85,
            label=None if s in seen else f"{s} ({n} model{'s' if n > 1 else ''})",
        )
        seen.add(s)
    for d, ha, pre, post in ((50, "left", " ", ""), (100, "right", "", " ")):
        b = eye_angle(d)
        ax.axvline(b, color=GRAY, lw=0.8, ls=":")
        ax.text(b, 88, f"{pre}eye at {d} m{post}", fontsize=6, color=GRAY, ha=ha)
    ax.annotate(
        "beam pitches up",
        xy=(-0.2, 2.7e4),
        xytext=(0.5, 2.7e4),
        fontsize=6.5,
        color=GRAY,
        va="center",
        arrowprops=dict(arrowstyle="->", color=GRAY, lw=0.8),
    )
    ax.set_yscale("log")
    ax.set_ylim(80, 4e4)
    ax.set_xlim(-1.0, 2.1)
    ax.set_xlabel("Elevation above beam axis (deg)")
    ax.set_ylabel("Intensity per lamp (cd)")
    ax.legend(fontsize=6.3, loc="upper right", bbox_to_anchor=(1.0, 0.88))
    fig.tight_layout(pad=0.3)
    return fig


def fig_route(D):
    plt = use_style()
    tm = D["T"] / 60
    fig, ax = plt.subplots(4, 1, figsize=(7.16, 4.2), sharex=True)
    for a, y, lab, c in zip(
        ax,
        (100 * np.tan(D["gamma"]), D["V"] * 3.6, D["Tt"], -D["Fz"] / G),
        ("Grade (%)", "Speed (km/h)", "Sensor temp. (°C)", "Added load (kg)"),
        (C[0], GRAY, C[1], C[6]),
    ):
        a.plot(tm, y, color=c, lw=1.0)
        a.set_ylabel(lab)
    ax[3].set_xlabel("Time (min)")
    ax[3].set_ylim(0, 520)
    for t_, yy, lab, ha in [
        (11.3, 330, "trunk 250 kg + snow (parked, engine off)", "left"),
        (24.0, 465, "+2 passengers", "right"),
        (31.0, 465, "snow slides off (moving)", "left"),
        (34.4, 230, "trunk unloaded", "left"),
    ]:
        ax[3].text(t_, yy, lab, fontsize=6, color=GRAY, ha=ha)
    fig.align_ylabels(ax)
    fig.tight_layout(pad=0.3)
    return fig


def fig_timeseries(k, unit=0):
    plt = use_style()
    tm = k["T"] / 60
    drv = np.where(k["V"] > 1.0, 1.0, np.nan)
    fig, ax = plt.subplots(
        2, 1, figsize=(7.16, 3.8), sharex=True, gridspec_kw=dict(height_ratios=[1, 1.5])
    )
    ax[0].plot(
        tm,
        np.degrees(k["phi"]),
        color=GRAY,
        lw=0.5,
        label="body pitch rel. road (dynamic)",
    )
    ax[0].plot(
        tm, np.degrees(k["phi_qs"]), color=C[6], lw=1.2, label="quasi-static load pitch"
    )
    ax[0].set_ylabel("Pitch (deg)")
    ax[0].legend(loc="upper left", ncol=2)
    ax[1].axhspan(-0.25, 0.25, color="#cfe3f8", alpha=0.6, lw=0)
    for nm in SHOW:
        c = k["c"][nm]
        ax[1].plot(
            tm,
            np.degrees(k["phi_qs"] + c[min(unit, c.shape[0] - 1)]) * drv,
            color=COL[nm],
            ls=STY[nm],
            lw=1.1,
            label=nm,
        )
    ax[1].set_ylabel("Levelling error (deg)\n+ = beam high")
    ax[1].set_xlabel("Time (min)")
    ax[1].legend(loc="lower left", ncol=2, fontsize=6.5)
    ax[1].set_ylim(-3.3, 1.2)
    ax[1].text(
        0.30,
        0.93,
        "shaded: ±0.25° target; gaps: vehicle stopped",
        transform=ax[1].transAxes,
        ha="left",
        color=GRAY,
        fontsize=6.5,
    )
    fig.align_ylabels(ax)
    fig.tight_layout(pad=0.3)
    return fig


def fig_strategies(results):
    plt = use_style()
    order = [s for s in STRATEGIES if not s.startswith("Oracle")]
    keys = [
        ("midsize_B", "Mid-size, ISO B"),
        ("midsize_C", "Mid-size, ISO C + potholes"),
        ("mathworks_B", "MathWorks, ISO B"),
        ("mathworks_C", "MathWorks, ISO C + potholes"),
    ]
    fig, ax = plt.subplots(1, 2, figsize=(7.16, 4.0), sharey=True)
    y = np.arange(len(order))
    h = 0.2
    for j, (kk, lab) in enumerate(keys):
        for a, f in zip(ax, ("p95", "out025")):
            a.barh(
                y + (j - 1.5) * h,
                [results[kk][n]["level"][f] for n in order],
                height=h - 0.03,
                color=C[[0, 1, 2, 6][j]],
                label=lab,
            )
    ax[0].axvline(0.25, color=GRAY, lw=0.8, ls="--")
    ax[0].set_xlabel("P95 |levelling error|, whole route (deg)")
    ax[1].set_xlabel("Driving time outside ±0.25° (%)")
    ax[0].set_yticks(y)
    ax[0].set_yticklabels(order)
    ax[0].invert_yaxis()
    for a in ax:
        a.grid(axis="y", visible=False)
    hd, lb = ax[0].get_legend_handles_labels()
    fig.legend(
        hd, lb, loc="upper center", ncol=4, fontsize=6.5, bbox_to_anchor=(0.55, 1.0)
    )
    fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.95))
    return fig


def fig_robust(out):
    plt = use_style()
    fig, ax = plt.subplots(1, 3, figsize=(7.16, 2.5))
    for a, kind, xl in (
        (ax[0], "creep", "(a) Undetected creep length (m)"),
        (ax[1], "delay", "(b) Load starts after standstill (s)"),
    ):
        d = out["sweeps"][kind]
        x = [float(k) for k in d]
        for nm in ["None"] + CORE:
            a.plot(
                x,
                [v[nm] for v in d.values()],
                color=COL[nm],
                ls=STY[nm],
                marker=MRK[nm],
                ms=3,
                label=nm,
            )
        a.set_xlabel(xl)
        a.set_ylim(0, None)
        a.axhline(0.25, color=GRAY, lw=0.7, ls="--")
    ax[0].set_ylabel("P95 |levelling error| (deg)")
    h = out["multi_week"]["uniform"]
    for (nm, y), c, s in zip(
        h.items(), (C[1], C[0], C[5], "#111111"), ("-.", (0, (4, 1.5)), "-", ":")
    ):
        ax[2].plot(np.arange(1, len(y) + 1), y, color=c, ls=s, label=nm)
    ax[2].axhline(0.25, color=GRAY, lw=0.7, ls="--")
    ax[2].set_yscale("log")
    ax[2].set_ylim(0.03, 900)
    ax[2].set_xlabel("(c) Days without re-zeroing")
    ax[2].legend(fontsize=5.8, loc="upper left")
    hd, lb = ax[0].get_legend_handles_labels()
    fig.legend(
        hd,
        lb,
        loc="upper left",
        ncol=5,
        fontsize=6.0,
        bbox_to_anchor=(0.03, 1.0),
        columnspacing=1.0,
    )
    fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.92))
    return fig


def fig_vcurves(out):
    plt = use_style()
    fig, ax = plt.subplots(figsize=(3.5, 3.0))
    Sx = np.linspace(5, 200, 400)
    for nm, j in [
        ("Calgary crest 50 km/h (K=7)", 0),
        ("Calgary crest 60 km/h (K=15)", 2),
        ("Alberta crest 100 km/h (K=52)", 6),
    ]:
        K, los = CURVES[nm][0], out["vertical_curves"][nm]["S_los"]
        sx = Sx[Sx <= los]
        ax.plot(
            sx,
            [eye_shift(s, K) for s in sx],
            color=C[j],
            label=f"{nm.replace(' km/h', '')}, bound",
        )
        ax.plot(
            sx,
            [eye_shift(s, K, 4.0) for s in sx],
            color=C[j],
            ls="--",
            lw=0.9,
            label="   4% grade change",
        )
    ax.plot(
        Sx,
        np.degrees(np.arctan(0.48 / Sx)),
        color=GRAY,
        lw=0.8,
        ls=":",
        label="flat-road eye elevation",
    )
    g = out["random_drives"]["SR gated + EOL + door"]["p95"]
    ax.axhline(g, color=GRAY, lw=0.8, ls="-.", label=f"levelling P95 ({g:.2f}°)")
    ax.set_yscale("log")
    ax.set_ylim(0.08, 8)
    ax.set_xlim(0, 200)
    ax.set_xlabel("Separation S (m)")
    ax.set_ylabel("Eye shift toward beam (deg)")
    ax.legend(
        fontsize=5.6,
        loc="lower center",
        bbox_to_anchor=(0.45, 1.0),
        ncol=2,
        columnspacing=0.8,
    )
    fig.tight_layout(pad=0.3)
    return fig


def fig_exceedance(k):
    plt = use_style()
    fig, ax = plt.subplots(figsize=(3.5, 2.5))
    for nm in SHOW:
        e = np.sort(
            np.degrees(k["phi_qs"][None, :] + k["c"][nm])[:, k["V"] > 1.0].ravel()
        )
        e = e[:: max(1, e.size // 100000)]
        ax.plot(e, 1 - np.arange(e.size) / e.size, color=COL[nm], ls=STY[nm], label=nm)
    ax.axvline(0.25, color=GRAY, lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1.1)
    ax.set_xlim(-2.5, 1.5)
    ax.set_xlabel("Levelling error e (deg, + = beam high)")
    ax.set_ylabel("Fraction of driving time > e")
    ax.legend(fontsize=5.8, loc="lower left")
    fig.tight_layout(pad=0.3)
    return fig


def make_figures(out, keep, D, show=False):
    """Build and save every paper figure (PDF + PNG)."""
    if not show:
        import matplotlib

        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(FIG, exist_ok=True)
    figs = dict(
        fig_beam=fig_beam(load_photometry()),
        fig_route=fig_route(D),
        fig_timeseries=fig_timeseries(keep),
        fig_strategies=fig_strategies(out["results"]),
        fig_exceedance=fig_exceedance(keep),
        fig_robust=fig_robust(out),
        fig_vcurves=fig_vcurves(out),
    )
    for nm, fig in figs.items():
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(FIG, f"{nm}.{ext}"))
        plt.close(fig)
    return figs


if __name__ == "__main__":
    main()
