#!/usr/bin/env python3
"""
Simulation study of low-cost headlamp levelling strategies on a Calgary-style
route.  SIMULATION ONLY - nothing here has been validated against a measurement.
Every number depends on the stated assumptions (ASSUMPTIONS dict, paper Sec. V).

Model
-----
* 7-DOF linear full car (body heave, pitch, roll and four unsprung masses, anti-roll bars)
  with published parameter sets; model, signs and sources are in fullcar.py.  The earlier
  half-car is kept in halfcar_reference.py for the regression test only.
* Road = grades + parabolic vertical curves (Calgary DGSS 2012 / Alberta HGDG K values)
  + horizontal curves + 2 % crossfall / superelevation + left and right ISO 8608 tracks
  with partial coherence (class B or C) + speed humps + one-wheel potholes.
* Longitudinal load transfer: pitch moment (1-anti)*ms*(ax + g sin(grade))*h_s; cornering:
  roll moment ms*v^2*curvature*(h_s - roll-axis height).
* Loads enter as external forces at their (x, y) positions.  Standstill disturbances
  (suspension stiction, brake-hold release, occupant movement) are added to the measured tilt.
* Aim error is evaluated for each lamp at the eye of an oncoming driver.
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
from scipy.signal import lfilter

import fullcar as fc

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "..", "figs")
RES = os.path.join(HERE, "results")
PHOTOMETRY = os.path.join(HERE, "data", "low_beam_photometry.csv")

G = 9.81
DT = 0.01  # 100 Hz
N_MC = 300  # sensor units, sedan (half as many for the van)
N_DRIVES = 60  # randomised drives
N_UNITS_PER_DRIVE = 10
DEC = 5  # decimation for storing/evaluating error series (20 Hz)
DEG = np.pi / 180.0

ASSUMPTIONS: dict[str, Any] = dict(
    side_load_y=dict(trunk=-0.35, pass_=-0.40, snow=0.0),  # one-sided case (right side)
    mount_deg=1.0,  # sensor yaw and roll mounting error: U(+-)
    plausibility_margin=1.2,  # limit = 1.2 x full-load pitch of the vehicle
    v_cutoff=0.56,  # wheel-speed sensor reads 0 below ~2 km/h
    tick_res=0.04,  # wheel-tick odometry resolution (m)
    temp_comp_residual=0.25,  # fraction of drift left after per-unit thermal cal
    eol_sens_residual=0.1,  # +-10 % -> +-1 % sensitivity after EOL calibration
    actuator_step_deg=0.05,
    stick_deg=0.10,  # standstill attitude scatter (stiction, brake hold): U(+-)
    stick_prob=0.5,  # chance of one attitude shift in a stop without a load event
    sway_deg=0.02,  # rms slow occupant movement at standstill
    # load-event (door/tailgate) signal: opening U(lead) s before each load change (negative:
    # after it starts), missed with p_miss, and a false opening in p_false of the stops without
    # a load change.  door_ideal: one opening exactly 1 s before every load change.
    door=dict(lead=(-1.0, 5.0), p_miss=0.05, p_false=0.5),
    door_ideal=dict(lead=(1.0, 1.0), p_miss=0.0, p_false=0.0),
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
def vehicle(variant="sedan", roll_axis=None) -> dict[str, Any]:
    """Published full-car set (fullcar.py) with the plausibility limit of the estimator."""
    p = fc.vehicle(variant, roll_axis)
    full = sum(static_pitch(p, m, k) for k, m in (("trunk", 250.0), ("pass_", 150.0)))
    p["plaus"] = ASSUMPTIONS["plausibility_margin"] * full
    return p


def static_pitch(p, mass, where):
    return fc.static(p, mass, p["x"][where])[1]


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
# (station, wheel track hit: "LR" both, "L" left or "R" right only)
HUMPS = [
    (3450, "LR"),
    (3600, "LR"),
    (4020, "R"),
    (4250, "LR"),
    (5000, "L"),
    (5100, "LR"),
]
POTHOLES = [
    (1200, "R"),
    (2050, "R"),
    (3700, "L"),
    (5600, "R"),
    (6900, "L"),
    (7750, "R"),
    (9100, "R"),
    (10400, "L"),
    (11650, "R"),
]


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
def load_timeline(T, S, stop_info, p, y_load=None):
    """Added-load force Fz (N), pitch moment My and roll moment Mx (N m) versus time.
    y_load: lateral position (m, left +) of each kind of load; centred by default."""
    L = np.zeros((3, T.size))
    y_load = y_load or {}
    snow = 0.0

    def add(m, kind, frac):
        arm = np.array([1.0, p["x"][kind], y_load.get(kind, 0.0)])
        L[:] += -m * G * arm[:, None] * frac

    for si in stop_info:
        for tr, kind, m, ramp in si["events"]:
            add(m, kind, np.clip((T - si["t0"] - tr) / ramp, 0, 1))
            snow += m if kind == "snow" else 0.0
    if snow:  # snow slides off while moving
        t_slide = T[np.argmax(S >= SNOW_SLIDE_STATION)]
        add(-snow, "snow", np.clip((T - t_slide) / 0.5, 0, 1))
    return L


def door_times(stop_info, rng, lead=(1.0, 1.0), p_miss=0.0, p_false=0.0, false_at=None):
    """Load-event (door/tailgate) signal times (s), drawn per sensor unit.  Snow has none.
    false_at: if a dict, receives {stop index: time of the false opening after standstill}.
    """
    out = []
    for j, si in enumerate(stop_info):
        ev = [e for e in si["events"] if e[1] != "snow"]
        for e in ev:
            dt = rng.uniform(*lead)
            if rng.random() >= p_miss:
                out.append(si["t0"] + max(e[0] - dt, 0.0))
        if not ev and rng.random() < p_false:
            t = rng.uniform(2.0, max(si["t1"] - si["t0"] - 3.0, 2.5))
            out.append(si["t0"] + t)
            if false_at is not None:
                false_at[j] = t
    return np.array(sorted(out))


def temperature(T, stop_info):
    """Sensor temperature: first-order warm-up, and cooling while parked with the engine off."""
    a = ASSUMPTIONS
    out, x = np.empty_like(T), a["T_cold"]
    edges = [(0.0, a["T_hot"], a["tau_heat"])]
    for si in stop_info:
        if si["engine_off"]:
            edges += [(si["t0"] + 5, a["T_cold"], a["tau_cool"])]
            edges += [(si["t1"] - 5, a["T_hot"], a["tau_heat"])]
    for (t0, target, tau), nxt in zip(edges, edges[1:] + [(np.inf, 0, 0)]):
        m = (T >= t0) & (T < nxt[0])
        out[m] = target + (x - target) * np.exp(-(T[m] - t0) / tau)
        x = target + (x - target) * np.exp(-(nxt[0] - t0) / tau)
    return out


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


# ---------------------------------------------------------------- sensor
def accel_tilt(f, unit, dT, noise, three_axis=False):
    """Measured tilt (rad) from the specific force f [3 x n] at the module."""
    m = fc.mounted(f, unit["yaw"], unit["roll"])
    mx = (1 + unit["sx"]) * m[0] + unit["cxz"] * m[2]
    mx += (unit["bx"] + unit["dx"] * dT) * G + noise[0]
    mz = (1 + unit["sz"]) * m[2] + (unit["bz"] + unit["dz"] * dT) * G + noise[1]
    my = None
    if three_axis:
        my = (1 + unit["sy"]) * m[1] + (unit["by"] + unit["dy"] * dT) * G + noise[2]
    return fc.tilt((mx, my, mz), three_axis)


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
        by=rng.uniform(-20e-3, 20e-3),
        dy=rng.uniform(-0.2e-3, 0.2e-3),
        sy=rng.uniform(-0.10, 0.10),
        yaw=rng.uniform(-1, 1) * ASSUMPTIONS["mount_deg"] * DEG,
        roll=rng.uniform(-1, 1) * ASSUMPTIONS["mount_deg"] * DEG,
        seed=int(rng.integers(1 << 31)),
    )


def eol_calibrated(unit):
    """End-of-line two-position calibration: reduces the sensitivity error only."""
    r = ASSUMPTIONS["eol_sens_residual"]
    return dict(unit, sx=unit["sx"] * r, sy=unit["sy"] * r, sz=unit["sz"] * r)


def standstill_disturbance(T, stop_info, rng, stick_deg=None, shift_at=None):
    """Pseudo-tilt (rad) at standstill.  Suspension stiction and brake hold park the body
    slightly away from equilibrium; that offset is redrawn at each load event, and in half of
    the other stops once at a random time.  Slow occupant sway is added.  Driving shakes the
    body back to equilibrium, so a redrawn offset becomes an error of a stop-referenced
    estimate.  shift_at ({stop index: time}, optional): in stops without a load event the
    shift happens 1 s after the given time (a false door opening) and only there; the random
    draws are made as usual, so the rest of the disturbance is unchanged."""
    a = ASSUMPTIONS
    amp = (a["stick_deg"] if stick_deg is None else stick_deg) * DEG
    D = np.zeros_like(T)
    for j, si in enumerate(stop_info):
        i0, i1 = np.searchsorted(T, [si["t0"], si["t1"]])
        seg = np.full(i1 - i0, rng.uniform(-amp, amp))
        times = [e[0] + e[3] for e in si["events"]]
        if not times and rng.random() < a["stick_prob"]:
            times = [rng.uniform(4.0, max(si["t1"] - si["t0"] - 2.0, 5.0))]
        if shift_at is not None and not si["events"]:
            times = [shift_at[j] + 1.0] if j in shift_at else []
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


HEAD, TAIL = 6.0, 60.0  # s kept from the start and end of each standstill


def stop_data(V):
    """Standstills and the samples the estimators read.  runs: (first, last + 1) of each
    standstill; subs: its parts without a wheel tick, the only motion signal below the
    cut-off; idx: samples within HEAD of the start or TAIL of the end of any of them;
    loc: position of a sample in idx."""
    runs, subs = stop_windows(V), []
    for a, b in runs:
        ticks = np.floor(np.cumsum(V[a:b] * DT) / ASSUMPTIONS["tick_res"])
        still = np.concatenate([[True], np.diff(ticks) == 0])
        dd = np.diff(still.astype(int), prepend=0, append=0)
        subs += [
            (x + a, y + a)
            for x, y in zip(np.where(dd == 1)[0], np.where(dd == -1)[0])
            if (y - x) * DT > 3.5
        ]
    use = np.zeros(V.size, dtype=bool)
    for a, b in runs + subs:
        use[a : min(a + int(HEAD / DT), b)] = True
        use[max(b - int(TAIL / DT), a) : b] = True
    return dict(runs=runs, subs=subs, idx=np.where(use)[0], loc=np.cumsum(use) - 1)


def run_naive(th, st):
    """Single samples: reference 1 s after speed reads zero, final one PRE_LAUNCH s before the
    speed signal becomes non-zero (from a buffer; later samples contain the launch).
    Returns [(sample index, new correction)]."""
    step = ASSUMPTIONS["actuator_step_deg"] * DEG
    loc, out, corr = st["loc"], [], 0.0
    for a, b in st["runs"]:
        i_ref = min(a + int(1.0 / DT), b - 1)
        i_end = max(b - 1 - int(PRE_LAUNCH / DT), i_ref)
        corr -= th[loc[i_end]] - th[loc[i_ref]]
        out.append((i_ref, quantize(corr, step)))
    return out


def run_gated(
    th,
    dT,
    unit,
    st,
    plaus,
    settle=True,
    tcomp=True,
    gate=True,
    plausible=True,
    doors=None,
):
    """Gated stop-referenced estimator (Algorithm 1).  `doors`: opening times (s) enable the
    door-aware variant.  Returns [(sample index, new correction)]."""
    a_ = ASSUMPTIONS
    step = a_["actuator_step_deg"] * DEG
    n1 = int(1.0 / DT)
    if tcomp:
        k = 1 + unit["tcomp_err"]
        th = th - k * dT * (unit["dx"] * np.cos(th) - unit["dz"] * np.sin(th))
    loc, out, corr = st["loc"], [], 0.0
    for x0, x1 in st["subs"] if gate else st["runs"]:
        door = None
        if doors is not None:
            inside = doors[(doors / DT >= x0 - n1) & (doors / DT < x1)]
            door = inside[0] if inside.size else None
        if settle:
            r0, r1 = x0 + int(2.5 / DT), x0 + int(3.5 / DT)
            if door is not None and door / DT < r1:
                # door opens before the body has settled: take the reference now
                r0 = max(x0, int(door / DT))
                r1 = r0 + n1
            ref = th[loc[r0] : loc[r0] + r1 - r0].mean()
            e1, fin = x1, None
            first = max(r1, x1 - int(TAIL / DT))
            while e1 - n1 > first:  # last stable 1 s window before departure
                w = th[loc[e1 - n1] : loc[e1 - n1] + n1]
                if w.std() < 0.1 * DEG:
                    fin = w.mean()
                    break
                e1 -= n1 // 2
            if fin is None:
                continue
        else:
            e1 = x1
            ref = th[loc[min(x0 + n1, x1 - 1)]]
            fin = th[loc[max(x1 - 1 - int(PRE_LAUNCH / DT), x0)]]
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
        out.append((e1 - 1, quantize(corr, step)))
    return out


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
    q = fc.static(p, mass, p["x"][where])
    return q[1] / (q[0] - p["Lr"] * q[1] - q[5])


def wheel_travel(X, p, j, rng):
    """Suspension deflection at wheel j (0 FL, 2 RL) from a ride-height sensor."""
    x, y = fc.wheel_xy(p)
    d = X[:, 0] + x[j] * X[:, 1] + y[j] * X[:, 2] - X[:, 3 + j]
    return d + rng.normal(0, 0.3e-3, d.size)


def run_rear_sensor(X, p, ratio, rng):
    """One sensor, at the left rear wheel."""
    return _semi_static(ratio * wheel_travel(X, p, 2, rng))


def run_dual_sensor(X, p, rng):
    """Left front + left rear sensors: difference over wheelbase (misses tyre deflection)."""
    d = wheel_travel(X, p, 0, rng) - wheel_travel(X, p, 2, rng)
    return _semi_static(d / (p["Lf"] + p["Lr"]))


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
# 1.0U and 0.5U are line maxima from 1.5 deg L leftward; in the sample they lie at 1.5 deg L,
# about 2.5 deg inboard of the eye.  NEAR_EYE keeps the three points at 3.5-4 deg L only.
NEAR_EYE = np.array([True, False, False, True, True])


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


def intensity(cd, beta, near_eye=False):
    """Intensity toward elevation beta; linear in log10(cd) between measured points and held
    constant outside them.  near_eye: use only the points at 3.5-4 deg L."""
    m = NEAR_EYE if near_eye else np.ones(BETA.size, bool)
    return 10 ** np.interp(-np.asarray(beta, float), -BETA[m], np.log10(cd[m]))


def delta_w(dtheta, source, lamps, d=50.0, dh=0.48, aim_deg=0.0, near_eye=False):
    """de Boer change for an upward aim error dtheta (deg): (median, worst, best) over models."""
    b0 = eye_angle(d, dh, aim_deg)
    dw = np.array(
        [
            -2
            * np.log10(
                intensity(l["cd"], b0 - np.asarray(dtheta), near_eye)
                / intensity(l["cd"], b0, near_eye)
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
    sens: dict[str, Any] = {}
    near: dict[str, Any] = {}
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
            near.setdefault(tag, {})[s] = {
                str(x): [
                    float(np.round(v, 3))
                    for v in delta_w(x, s, lamps, d, 0.48, aim, near_eye=True)
                ]
                for x in dth
            }
    out["dW"] = sens
    out["dW_near_eye"] = near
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
DIST = (30.0, 50.0, 100.0, 200.0)  # eye distances (m)
D_REF = 50.0  # distance used in the tables
MAX_AZIMUTH = 20.0  # deg; farther to the side (tight curves) the eye is left out


def lamp_errors(p, th, ph, dz0, d=D_REF, y_off=0.0, plane=0.0):
    """Aim error of the left and right lamp at the oncoming eye before any correction, and
    its slope with respect to the levelling correction: {lamp: (e0, k)}, e = e0 + k * c.

    th is pitch relative to the road, ph roll relative to horizontal, dz0 the height change
    of the body above the CG's road point.  The eye is on the opposing lane at distance d:
    y_off is the sideways offset of the road there on a curve, and the lane is
    eye_lateral * plane higher or lower where the road is superelevated."""
    g = fc.GEOMETRY
    pos = dict(
        y_eye=g["eye_lateral"] + y_off,
        h_eye=g["eye_height"] + g["eye_lateral"] * plane,
    )
    out = {}
    for side, y in (("left", p["y_l"]), ("right", -p["y_l"])):
        dz = dz0 + p["x_l"] * th + y * ph
        e0, e1 = (
            fc.eye_error(th, ph, dz, c, d, y, p["z_l"], **pos) for c in (0.0, 1e-3)
        )
        out[side] = (e0, (e1 - e0) / 1e-3)
    return out


def eye_road(road, S, d):
    """Sideways offset of the road d ahead from the tangent at S (small heading angles), slope
    joining the two lanes there, and whether the eye is within MAX_AZIMUTH of the car axis.
    """

    def at(name, x):
        return np.interp(x, road["s"], road[name])

    off = at("side", S + d) - at("side", S) - d * at("heading", S)
    side = fc.GEOMETRY["eye_lateral"] + off
    return off, at("plane", S + d), np.abs(side) <= d * np.tan(MAX_AZIMUTH * DEG)


def worse(a, b):
    return np.where(np.abs(a) >= np.abs(b), a, b)


def apply_correction(lamps_e, c, m):
    """Errors of both lamps and of the worse of the two for corrections c, samples m."""
    e = {k: e0[m] + k1[m] * c[..., m] for k, (e0, k1) in lamps_e.items()}
    return dict(e, worst=worse(e["left"], e["right"]))


def stats(e_rad, lamps=None, dh=0.5):
    e = (e_rad / DEG).ravel()
    a = np.abs(e)
    p05, up = (float(v) for v in np.percentile(e, [5, 95]))
    r: dict[str, Any] = dict(
        rms=float(np.sqrt(np.mean(a**2, dtype=float))),
        p95=float(np.percentile(a, 95)),
        max=float(a.max()),
        p95_up=up,
        p05=p05,
        out025=float(100 * np.mean(a > 0.25)),
        out030=float(100 * np.mean(a > 0.30)),
    )
    if lamps is not None:
        for s in ("halogen", "LED"):
            r[f"dW_{s}"] = float(delta_w(max(up, 0.0), s, lamps, dh=dh)[0])
            r[f"mult_{s}"] = 10 ** (-r[f"dW_{s}"] / 2)
        r["dW_is_bound"] = bool(up > eye_angle(D_REF, dh) + 0.86)
    return r


def unit_bootstrap(errs, n_boot=200, seed=3):
    """Monte Carlo uncertainty of the P95 over sensor units.  errs: {name: [units x time]
    error (rad)}, all on the same units.  Units are resampled together, so differences are
    paired.  Returns {name: standard error (deg)} and {"a - b": [P95 difference, 2.5 %,
    97.5 %] (deg)} for consecutive names."""
    a = {k: np.abs(v) / DEG for k, v in errs.items()}
    n = next(iter(a.values())).shape[0]
    idx = np.random.default_rng(seed).integers(0, n, (n_boot, n))
    boot = {k: np.array([np.percentile(v[i], 95) for i in idx]) for k, v in a.items()}
    names = list(a)
    se = {k: float(b.std(ddof=1)) for k, b in boot.items()}
    diff = {}
    for x, y in zip(names, names[1:]):
        d0 = float(np.percentile(a[x], 95) - np.percentile(a[y], 95))
        lo, hi = np.percentile(boot[x] - boot[y], [2.5, 97.5])
        diff[f"{x} - {y}"] = [d0, float(lo), float(hi)]
    return se, diff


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
    "EOL + door, three-axis",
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
    s = np.arange(-20.0, length + 260.0, 0.05)
    grade, elev = grade_profile(s, pvis)
    return dict(s=s, grade=grade, elev=elev, **horizontal(s, fc.CURVES_H, fc.CROWN))


def horizontal(s, curves, crown):
    kap, cross, plane = fc.alignment(s, curves, crown)
    heading = np.cumsum(kap) * (s[1] - s[0])
    side = np.cumsum(heading) * (s[1] - s[0])
    return dict(kap=kap, cross=cross, plane=plane, heading=heading, side=side)


def track_profiles(s, rc, track, seed=None, rho=fc.RHO):
    """Left and right wheel-track profiles: correlated roughness plus humps and potholes."""
    gd0, sd = dict(B=(64e-6, 7), C=(256e-6, 8))[rc]
    sd = sd if seed is None else seed
    pair = fc.coherent_pair(
        s.size,
        s[1] - s[0],
        gd0,
        np.random.default_rng(sd),
        np.random.default_rng([sd, 1]),
        track,
        rho,
    )
    return [
        z
        + discrete_events(
            s,
            [c for c, w in HUMPS if side in w],
            [c for c, w in POTHOLES if side in w] if rc == "C" else [],
        )
        for z, side in zip(pair, "LR")
    ]


def vehicle_response(p, road, tracks, T, S, V, Acc, L) -> dict[str, Any]:
    """Full-car response on a road.  L = [Fz, My, Mx] of the added loads."""

    def at(name, x):
        return np.interp(x, road["s"], road[name])

    gamma, kap = np.arctan(at("grade", S)), at("kap", S)
    X_w, Y_w = fc.wheel_xy(p)
    U = np.empty((T.size, 7))
    for j in range(4):
        x = S + X_w[j]
        U[:, j] = at("elev", x) + at("cross", x) * Y_w[j]
        U[:, j] += np.interp(x, road["s"], tracks[j % 2])
    U[:, 4:] = L.T
    inertia = p["ms"] * p["h_s"]
    U[:, 5] += (1 - fc.GEOMETRY["anti_pitch"]) * inertia * (Acc + G * np.sin(gamma))
    U[:, 6] += p["ms"] * p["h_roll"] * V**2 * kap
    X, dX = fc.simulate(p, U, DT)
    return dict(
        T=T,
        S=S,
        V=V,
        Acc=Acc,
        gamma=gamma,
        kap=kap,
        X=X,
        phi=X[:, 1] - gamma,
        roll=X[:, 2],
        dz0=X[:, 0] - at("elev", S),
        f=fc.specific_force(p, X, dX, Acc, V, kap, DT),
        road=road,
    )


def add_eye(D):
    """Position of the oncoming eye for every distance (not needed for levelling errors)."""
    return dict(D, eye={d: eye_road(D["road"], D["S"], d) for d in DIST})


def drive(
    variant,
    rc,
    stop_list=None,
    overnight=False,
    seed=None,
    y_load=None,
    rho=fc.RHO,
) -> dict[str, Any]:
    """One vehicle simulation; returns everything the estimators and metrics need."""
    if "road" not in _S:
        _S["road"] = road_setup()
    road = _S["road"]
    if _S.get("stops", 0) != stop_list:  # the same schedule is used for both vehicles
        _S["stops"], _S["cycle"] = stop_list, drive_cycle(stop_list)
    T, S, V, Acc, si = _S["cycle"]
    p = vehicle(variant)
    L = load_timeline(T, S, si, p, y_load)
    tracks = track_profiles(road["s"], rc, (p["Tf"] + p["Tr"]) / 2, seed, rho)
    D = vehicle_response(p, road, tracks, T, S, V, Acc, L)
    _, _, K, Bq = fc.matrices(p)
    q = L.T @ np.linalg.solve(K, Bq[:, 4:]).T  # quasi-static attitude under the loads
    D.update(
        p=p,
        si=si,
        Fz=L[0],
        phi_qs=q[:, 1],
        roll_qs=q[:, 2],
        dz_qs=q[:, 0],
        Tt=(temperature_overnight if overnight else temperature)(T, si),
        stops=stop_data(V),
    )
    # lamp errors under the loads alone, on the decimated time base
    D["level"] = lamp_errors(p, *(q[::DEC, i] for i in (1, 2, 0)))
    return D


def total_errors(D, d):
    """Lamp errors with the complete body motion, on the decimated time base."""
    off, plane, _ = D["eye"][d]
    th, ph, dz = (D[k][::DEC] for k in ("phi", "roll", "dz0"))
    return lamp_errors(D["p"], th, ph, dz, d, off[::DEC], plane[::DEC])


OPTS: dict[str, dict[str, Any]] = {
    "SR gated + EOL": {},
    "SR gated + EOL + door": dict(door=True),
    "EOL + door, three-axis": dict(door=True),
    "EOL, no temp. comp.": dict(tcomp=False),
    "EOL, no settling": dict(settle=False),
    "EOL, no motion gate": dict(gate=False),
    "EOL, no plausibility": dict(plausible=False),
}


def run_units(D, n, names, seed=99, stick_deg=None, door=None):
    """Monte Carlo over sensor units; returns {strategy: [n x time] correction (rad)}.
    door: parameters of the load-event signal (default ASSUMPTIONS["door"]); with
    shift=True a false opening causes the standstill attitude shift of its stop."""
    door = dict(ASSUMPTIONS["door"] if door is None else door)
    shift = door.pop("shift", False)
    p, st = D["p"], D["stops"]
    idx = st["idx"]
    f, dT = D["f"][:, idx], D["Tt"][idx] - 20.0
    out = {nm: np.zeros((n, D["T"][::DEC].size), dtype=np.float32) for nm in names}
    urng = np.random.default_rng(seed)
    for k in range(n):
        u = make_unit(urng)
        units = dict(raw=u, cal=eol_calibrated(u))
        rng = np.random.default_rng(u["seed"])
        f_at: dict[int, float] | None = {} if shift else None
        doors = door_times(
            D["si"], np.random.default_rng([u["seed"], 7]), **door, false_at=f_at
        )
        dist = standstill_disturbance(D["T"], D["si"], rng, stick_deg, f_at)[idx]
        sig = u["noise"] * G
        noise = np.random.default_rng(u["seed"] + 1).normal(0, sig, (3, idx.size))
        th: dict[tuple[str, bool], np.ndarray] = {}
        for nm in names:
            if nm == "Camera FOE (illustrative)":
                out[nm][k] = run_camera(D["V"], D["Acc"], D["phi"], u, rng)[::DEC]
                continue
            cal = "raw" if nm in ("SR naive", "SR gated") else "cal"
            tag = (cal, "three-axis" in nm)
            if tag not in th:
                th[tag] = accel_tilt(f, units[cal], dT, noise, tag[1]) + dist
            if nm == "SR naive":
                steps = run_naive(th[tag], st)
            else:
                o = dict(OPTS.get(nm, {}))
                dr = doors if o.pop("door", False) else None
                steps = run_gated(
                    th[tag], dT, units[cal], st, p["plaus"], doors=dr, **o
                )
            for i, c in steps:
                out[nm][k, -(-i // DEC) :] = c
    return out


def slide_time(D):
    return D["T"][np.argmax(D["S"] >= SNOW_SLIDE_STATION)]


def case_main(args):
    """Main scripted drive: every strategy, one vehicle/road/load case."""
    key, variant, rc, side, n = args
    lamps = load_photometry()
    D = add_eye(drive(variant, rc, y_load=ASSUMPTIONS["side_load_y"] if side else None))
    total = {d: total_errors(D, d) for d in DIST}
    p, q = D["p"], D["phi_qs"]
    dh = fc.GEOMETRY["eye_height"] - p["z_l"]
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
    slow = np.where(drv)[0][
        ::5
    ]  # levelling errors change only at stops: 4 Hz is enough
    pre = slow[D["T"][::DEC][slow] < slide_time(D)]
    res = {}
    for nm in STRATEGIES:
        r: dict[str, Any] = dict(pitch=stats((q[None, ::DEC] + c[nm])[:, slow]))
        for tag, base, m, ph in (
            ("level", D["level"], slow, None),
            ("level_pre", D["level"], pre, None),
            ("total", total[D_REF], drv, lamps),
        ):
            e = apply_correction(base, c[nm], m)
            r[tag] = {k: stats(v, ph, dh) for k, v in e.items()}
        r["reach"] = float(cutoff_reach(r["level"]["worst"]["p05"], p["z_l"]))
        if nm in ("None", "SR gated + EOL + door"):
            r["by_distance"] = {}
            for d, b in total.items():
                e = apply_correction(b, c[nm], drv & D["eye"][d][2][::DEC])
                r["by_distance"][f"{d:g}"] = {k: stats(v) for k, v in e.items()}
        res[nm] = r
    extra = dict(split=motion_split(D, drv))
    core = ["SR gated", "SR gated + EOL", "SR gated + EOL + door"]
    se, diff = unit_bootstrap(
        {k: apply_correction(D["level"], c[k], slow)["worst"] for k in core}
    )
    extra["mc"] = dict(p95_se=se, paired=diff)
    keep = None
    if key == "sedan_C":
        keep = dict(
            T=D["T"][::DEC],
            V=D["V"][::DEC],
            phi=D["phi"][::DEC],
            phi_qs=q[::DEC],
            level=D["level"],
            c={k: c[k] for k in SHOW},
        )
    # how the scripted creep is read by an estimator without a motion gate
    i = int(np.argmax([s["creep"] for s in D["si"]]))
    a, b = np.searchsorted(D["T"], [D["si"][i]["t0"] + 25.0, D["si"][i]["t0"] + 55.0])
    extra["creep"] = dict(
        grade_before=float(100 * np.tan(D["gamma"][a])),
        grade_after=float(100 * np.tan(D["gamma"][b])),
        tilt_change=float(np.degrees(D["X"][b, 1] - D["X"][a, 1])),
    )
    return key, res, keep, extra


def split_error(p, th, ph, dz0, d, y_off=0.0, plane=0.0):
    """Aim error of the left lamp split into pitch, roll (including the height change it causes
    at the lamp) and remaining lamp height change; the parts add up to second order."""
    z = 0.0 * th

    def e(a, b, h):
        return lamp_errors(p, a, b, h, d, y_off, plane)["left"][0]

    return dict(
        pitch=e(th, z, -p["x_l"] * th),
        roll=e(z, ph, z),
        height=e(z, z, dz0 + p["x_l"] * th),
        all=e(th, ph, dz0),
    )


def motion_split(D, drv):
    """Body motion while driving with the load attitude removed, split by cause."""
    m = np.where(drv)[0] * DEC
    th, ph = (D["phi"] - D["phi_qs"])[m], (D["roll"] - D["roll_qs"])[m]
    dz = (D["dz0"] - D["dz_qs"])[m]
    out: dict[str, Any] = dict(pitch_deg=stats(th), roll_deg=stats(ph))
    for d in DIST:
        off, plane, ok = (x[m] for x in D["eye"][d])
        e = split_error(D["p"], th, ph, dz, d, off, plane)
        out[f"{d:g}"] = {k: stats(v[ok]) for k, v in e.items()}
    return out


def coherence_study():
    """Body motion of the sedan on class C for other coherence exponents: the same profile in
    both tracks (0), the range of the fitted roads, and nearly independent tracks (100).
    """
    out = {}
    for rho in (0.0, 3.1, fc.RHO, 5.5, 100.0):
        D = add_eye(drive("sedan", "C", rho=rho))
        r = motion_split(D, (D["V"] > 1.0)[::DEC])
        out[f"{rho:g}"] = {k: r[k] for k in ("pitch_deg", "roll_deg", "50")}
    return out


def p95_core(D, n, seed=99, stick_deg=None, names=CORE):
    """P95 |levelling error| (deg) of the worse lamp, whole route and before the snow slide
    ("... [pre]")."""
    drv = (D["V"] > 1.0)[::DEC]
    pre = drv & (D["T"][::DEC] < slide_time(D))
    c = {"None": np.zeros((1, drv.size)), **run_units(D, n, names, seed, stick_deg)}
    r = {}
    for tag, m in (("", drv), (" [pre]", pre)):
        for k, v in c.items():
            e = apply_correction(D["level"], v, m)["worst"]
            r[k + tag] = float(np.percentile(np.abs(e) / DEG, 95))
    return r


# ---------------------------------------------------------------- single events
EVENTS = [
    "one-wheel pothole",
    "full-width pothole",
    "one-wheel hump",
    "full-width hump",
    "crossfall 2 %",
    "curve, normal crown",
    "curve, superelevated",
]


def event(variant, kind, roll_axis=None) -> dict[str, Any]:
    """One road or cornering event at constant speed on an otherwise smooth road: humps at
    40 km/h, the rest at 50 km/h; one-wheel events hit the left side; left curve, R = 140 m.
    """
    s = np.arange(-20.0, 620.0, 0.05)
    c0, v = 150.0, (40 if "hump" in kind else 50) / 3.6
    e = {"curve, normal crown": None, "curve, superelevated": 0.037}
    curves = [(c0 + 30, 1, 140.0, 35.0, 60.0, e[kind])] if kind in e else []
    level = "hump" in kind or "pothole" in kind
    align = horizontal(s, curves, 0.0 if level else fc.CROWN)
    road = dict(s=s, grade=0 * s, elev=0 * s, **align)
    z = 0 * s
    if level:
        z = discrete_events(s, *(([c0], []) if "hump" in kind else ([], [c0])))
    tracks = [z, z if kind.startswith("full") else 0 * s]
    T = np.arange(0.0, 300.0 / v, DT)
    p = vehicle(variant, roll_axis)
    L = np.zeros((3, T.size))
    D = add_eye(vehicle_response(p, road, tracks, T, v * T, 0 * T + v, 0 * T, L))
    return dict(D, p=p, t=T - c0 / v)


def tilt_error(D, three_axis, yaw):
    """Tilt estimate minus true pitch (rad): raw samples, and channels averaged over 1 s before
    the angle is formed."""
    m = fc.mounted(D["f"], yaw * DEG, 0.0)
    k = np.ones(100) / 100
    av = np.stack([np.convolve(c, k, mode="valid") for c in m])
    th = D["X"][:, 1]
    return fc.tilt(m, three_axis) - th, fc.tilt(av, three_axis) - np.convolve(
        th, k, mode="valid"
    )


def event_study(variant):
    """Peak aim error by cause, and error of the tilt estimates, for single events and static
    loads.  The sensor is perfect except for the stated yaw mounting error (deg)."""
    out: dict[str, Any] = dict(events={}, static={})
    ests = [
        (f"{n}-axis, yaw {y:g}", n == "three", y)
        for y in (0.0, 1.0)
        for n in ("two", "three")
    ]
    for kind in EVENTS:
        D = event(variant, kind)
        p, att = D["p"], (D["phi"], D["roll"], D["dz0"])
        r: dict[str, Any] = dict(
            pitch_deg=float(np.abs(D["phi"]).max() / DEG),
            roll_deg=float(np.abs(D["roll"]).max() / DEG),
            ay_g=float(np.abs(D["V"] ** 2 * D["kap"]).max() / G),
        )
        for d in DIST:
            off, plane, ok = D["eye"][d]
            e = split_error(p, *att, d, off, plane)
            e["right"] = lamp_errors(p, *att, d, off, plane)["right"][0]
            r[f"{d:g}"] = {k: float(np.abs(v[ok]).max() / DEG) for k, v in e.items()}
        for nm, three, yaw in ests:
            x, av = tilt_error(D, three, yaw)
            r[nm] = dict(
                peak=float(np.abs(x).max() / DEG), mean1s=float(np.abs(av).max() / DEG)
            )
        r["time_fz_negative_ms"] = float(1e3 * DT * np.sum(D["f"][2] < 0))
        out["events"][kind] = r
    p, y = vehicle(variant), ASSUMPTIONS["side_load_y"]
    loads = {
        "trunk 250 kg, centred": [(250.0, "trunk", 0.0)],
        "trunk 250 kg + rear seat 150 kg, right side": [
            (250.0, "trunk", y["trunk"]),
            (150.0, "pass_", y["pass_"]),
        ],
    }
    for nm, ls in loads.items():
        q = np.sum([fc.static(p, m, p["x"][k], yy) for m, k, yy in ls], axis=0)
        r = dict(pitch_deg=float(q[1] / DEG), roll_deg=float(q[2] / DEG))
        for d in DIST:
            e = split_error(p, q[1], q[2], q[0], d)
            le = lamp_errors(p, q[1], q[2], q[0], d)
            e["right"] = le["right"][0]
            # what is left when a leveller removes the pitch exactly
            e.update({f"{k}_levelled": a - b * q[1] for k, (a, b) in le.items()})
            r[f"{d:g}"] = {k: float(v / DEG) for k, v in e.items()}
        # tilt change between reference and final reading, parked on a 7 % grade with 2 %
        # crossfall, minus the true pitch change
        for est, three, yaw in ests:
            a = []
            for qq in (0 * q, q):
                R = fc.rotation(np.arctan(0.07) + qq[1], fc.CROWN + qq[2])
                a.append(fc.tilt(fc.mounted(G * R[2], yaw * DEG, 0.0), three))
            r[est] = float((a[1] - a[0] - q[1]) / DEG)
        out["static"][nm] = r
    return out


ROLL_AXES = {"ground (source)": (0.0, 0.0), "0.1 m front, 0.3 m rear": (0.1, 0.3)}


def roll_axis_study():
    """Roll gradient and peak aim error at the 50 m eye in the R = 140 m curve, for the roll
    axis at ground level (source) and raised."""
    out: dict[str, Any] = {}
    for v in fc.VEHICLES:
        for nm, ra in ROLL_AXES.items():
            r: dict[str, Any] = dict(
                roll_per_g=fc.checks(vehicle(v, ra))["roll_per_g"],
                h_roll=vehicle(v, ra)["h_roll"],
            )
            for kind in ("curve, normal crown", "curve, superelevated"):
                D = event(v, kind, ra)
                off, plane, ok = D["eye"][D_REF]
                e = split_error(
                    D["p"], D["phi"], D["roll"], D["dz0"], D_REF, off, plane
                )
                r[kind] = {k: float(np.abs(x[ok]).max() / DEG) for k, x in e.items()}
                r[kind]["roll_deg"] = float(np.abs(D["roll"]).max() / DEG)
            out.setdefault(v, {})[nm] = r
    return out


def _door(lead, p_miss=0.0, p_false=0.0, **kw):
    return dict(lead=(lead, lead), p_miss=p_miss, p_false=p_false, **kw)


DOOR_CASES: dict[str, tuple[dict[str, Any], float | None]] = {
    # name: (load-event signal, start of the three later load changes after standstill (s);
    # None = scripted schedule, 10-120 s)
    "scripted, ideal": (ASSUMPTIONS["door_ideal"], None),
    "scripted, false 50 %": (_door(1.0, p_false=0.5), None),
    "scripted, false 100 %": (_door(1.0, p_false=1.0), None),
    "scripted, default": (ASSUMPTIONS["door"], None),
    # a false opening is someone getting in, out or leaning on the car: it causes the stop's
    # attitude shift (same shift rate as the default, 50 % of stops without a load change)
    "scripted, false 50 %, shift": (_door(1.0, p_false=0.5, shift=True), None),
    "scripted, default, shift": (dict(ASSUMPTIONS["door"], shift=True), None),
}
for _d in (1.0, 0.5):
    DOOR_CASES.update(
        {
            f"{_d:g} s, ideal": (ASSUMPTIONS["door_ideal"], _d),
            f"{_d:g} s, lead 0 s": (_door(0.0), _d),
            f"{_d:g} s, late 1 s": (_door(-1.0), _d),
            f"{_d:g} s, missed 20 %": (_door(1.0, p_miss=0.2), _d),
            f"{_d:g} s, default": (ASSUMPTIONS["door"], _d),
        }
    )


def case_door(args):
    """Load-event signal sensitivity, sedan, class C: worse-lamp levelling error of the door
    variant and of the EOL variant without load-event logic."""
    nm, n = args
    door, delay = DOOR_CASES[nm]
    D = drive("sedan", "C", None if delay is None else shifted_loads(delay))
    drv = (D["V"] > 1.0)[::DEC]
    slow = np.where(drv)[0][::5]
    pre = slow[D["T"][::DEC][slow] < slide_time(D)]
    names = ["SR gated + EOL", "SR gated + EOL + door"]
    c = run_units(D, n, names, door=door)
    r: dict[str, Any] = {}
    for k in names:
        r[k] = {
            tag: stats(apply_correction(D["level"], c[k], m)["worst"])
            for tag, m in (("level", slow), ("level_pre", pre))
        }
    se, diff = unit_bootstrap(
        {k: apply_correction(D["level"], c[k], slow)["worst"] for k in names}
    )
    r["mc"] = dict(p95_se=se, paired=diff)
    return nm, r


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
        return kind, x, p95_core(drive("sedan", "C", with_creep(x)), n)
    if kind == "delay":
        return kind, x, p95_core(drive("sedan", "C", shifted_loads(x)), n)
    if kind == "stick":
        return kind, x, p95_core(drive("sedan", "C"), n, stick_deg=x)
    # "soak": x = 1 -> 60 K key-off/key-on swing across the parking stop
    return (
        kind,
        x,
        p95_core(
            drive("sedan", "C", overnight=bool(x)),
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
    return {v: random_drive(v, k) for v in fc.VEHICLES}


DOOR_SHIFT = ["SR gated + EOL", "SR gated + EOL + door"]


def case_random_shift(k):
    """Randomised drive with false door openings that cause the stop's attitude shift."""
    door = dict(ASSUMPTIONS["door"], shift=True)
    return {v: random_drive(v, k, door, DOOR_SHIFT) for v in fc.VEHICLES}


def random_drive(variant, k, door=None, names=None):
    rng = np.random.default_rng(5000 + k)
    stops = random_stops(rng)
    people = next(abs(s["events"][0][2]) for s in stops if s["st"] == 5900)
    y_load = dict(  # a single passenger sits on one side; more share the bench evenly
        trunk=float(rng.uniform(-0.35, 0.35)),
        pass_=float(rng.choice([-0.4, 0.4])) if people < 100 else 0.0,
    )
    D = drive(variant, "C", stops, seed=7000 + k, y_load=y_load)
    drv = np.where((D["V"] > 1.0)[::DEC])[0][::5]
    none = np.zeros((1, D["T"][::DEC].size))
    names = CORE if names is None else names
    c = {
        "None": none,
        **run_units(D, N_UNITS_PER_DRIVE, names, seed=9000 + k, door=door),
    }
    q = D["phi_qs"][::DEC]
    err, pitch = {}, {}
    for nm, v in c.items():
        e = apply_correction(D["level"], v, drv)["worst"]
        err[nm] = (np.abs(e) / DEG).astype(np.float32)
        pitch[nm] = (np.abs(q[drv] + v[:, drv]) / DEG).astype(np.float32)
    creep = next(s["creep"] for s in stops if "creep" in s)
    return dict(creep=creep, err=err, pitch=pitch)


def summarise_random(runs, seed=1):
    """Pooled P95 and time outside the band, with 95 % bootstrap intervals over drives."""
    rng = np.random.default_rng(seed)
    out: dict[str, Any] = {}
    has_creep = np.array([r["creep"] > 0 for r in runs])
    none95 = np.array([np.percentile(r["err"]["None"], 95) for r in runs])
    draws = rng.integers(0, len(runs), (300, len(runs)))
    for nm in ["None"] + CORE:
        errs = [r["err"][nm].ravel() for r in runs]
        boot = [np.percentile(np.concatenate([errs[i] for i in d]), 95) for d in draws]
        per = np.array([np.percentile(x, 95) for x in errs])
        bad = per > none95
        pool = np.concatenate(errs)
        pitch = np.concatenate([r["pitch"][nm].ravel() for r in runs])
        with_c = np.concatenate([e for e, h in zip(errs, has_creep) if h])
        without_c = np.concatenate([e for e, h in zip(errs, has_creep) if not h])
        out[nm] = dict(
            p95=float(np.percentile(pool, 95)),
            p95_pitch_only=float(np.percentile(pitch, 95)),
            ci=[float(v) for v in np.percentile(boot, [2.5, 97.5])],
            rms=float(np.sqrt(np.mean(pool**2, dtype=float))),
            max=float(pool.max()),
            out025=float(100 * np.mean(pool > 0.25)),
            out030=float(100 * np.mean(pool > 0.30)),
            median_drive_p95=float(np.median(per)),
            p95_creep=float(np.percentile(with_c, 95)),
            p95_no_creep=float(np.percentile(without_c, 95)),
            pct_drives_worse_than_none=float(100 * np.mean(bad)),
            pct_creep_drives_worse_than_none=float(100 * np.mean(bad[has_creep])),
        )
    # paired differences of the pooled P95: both strategies run on the same drives and units
    out["paired"] = {
        f"{x} - {y}": paired_p95(runs, x, y, draws) for x, y in zip(CORE[1:], CORE[2:])
    }
    out["n_creep"] = int(has_creep.sum())
    return out


def paired_p95(runs, x, y, draws):
    """Difference of the pooled P95 (deg) of strategies x and y, with a 95 % bootstrap interval
    over drives; both strategies are resampled with the same drives."""
    ex = [r["err"][x].ravel() for r in runs]
    ey = [r["err"][y].ravel() for r in runs]
    d = [
        np.percentile(np.concatenate([ex[i] for i in dr]), 95)
        - np.percentile(np.concatenate([ey[i] for i in dr]), 95)
        for dr in draws
    ]
    d0 = np.percentile(np.concatenate(ex), 95) - np.percentile(np.concatenate(ey), 95)
    lo, hi = np.percentile(d, [2.5, 97.5])
    return [float(d0), float(lo), float(hi)]


def summarise_shift(runs, seed=1):
    """Pooled P95 of the two door-shift strategies and their paired difference."""
    draws = np.random.default_rng(seed).integers(0, len(runs), (300, len(runs)))
    out: dict[str, Any] = {
        k: float(np.percentile(np.concatenate([r["err"][k].ravel() for r in runs]), 95))
        for k in DOOR_SHIFT
    }
    out["paired"] = paired_p95(runs, DOOR_SHIFT[0], DOOR_SHIFT[1], draws)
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
        dr = a["door"]
        ev = [
            (rng.random(n) >= dr["p_miss"], (u() - u()) + sens * m)
            for m in (1.5, -1.5, 0.5, -0.5)
        ]
        ev += [
            (
                rng.random(n) < dr["p_false"],
                np.where(rng.random(n) < a["stick_prob"], u() - u(), 0.0),
            )
            for _ in range(10)
        ]
        shift = np.where(rng.random(n) < 0.02, rng.uniform(-0.3, 0.3, n), 0.0)
        night = u() - u()
        noise = rng.normal(0, 0.04, (20, n))
        for k, o in var.items():
            e = err[k]
            for has_door, d in [
                (np.zeros(n, bool), therm * (kres if o["tc"] else 1.0) + night)
            ] + ev:
                if o.get("door"):
                    small = ~has_door & (np.abs(d) < a["no_door_threshold_deg"])
                    d = np.where(small, 0.0, d)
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
    for v in fc.VEHICLES:
        p = vehicle(v)
        out[v] = dict(fc.checks(p), plausibility_limit=float(p["plaus"] / DEG))
    return out


# ---------------------------------------------------------------- main
def run_all(workers=None):
    """Run every experiment in parallel.  Returns (results dict, plot data, main drive)."""
    t0 = time.time()
    cases = [
        (f"{v}_{r}{'_side' * side}", v, r, side, n)
        for v, n in (("sedan", N_MC), ("van", N_MC // 2))
        for r, side in (("B", False), ("C", False), ("C", True))
    ]
    sweeps = (
        [("creep", x, N_MC) for x in (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0)]
        + [("delay", x, N_MC) for x in (0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0)]
        + [("stick", x, N_MC) for x in (0.0, 0.05, 0.1, 0.2)]
        + [("soak", x, N_MC) for x in (0, 1)]
    )
    results, keep, extra, sw = {}, None, {}, {}
    n_workers = workers or max(1, min(8, (os.cpu_count() or 2) - 2))
    with ProcessPoolExecutor(n_workers) as ex:
        fm = [ex.submit(case_main, c) for c in cases]
        fs = [ex.submit(case_sweep, s) for s in sweeps]
        fd = [ex.submit(case_door, (nm, N_MC)) for nm in DOOR_CASES]
        rnd = list(ex.map(case_random, range(N_DRIVES)))
        rnd_shift = list(ex.map(case_random_shift, range(N_DRIVES)))
        for f in fs:
            kind, x, r = f.result()
            sw.setdefault(kind, {})[str(x)] = r
        doors = dict(f.result() for f in fd)
        for f in fm:
            key, r, k, e = f.result()
            results[key], extra[key] = r, e
            keep = k or keep
    D = drive("sedan", "C")
    out = dict(
        model="7-DOF full car",
        assumptions=dict(ASSUMPTIONS, **fc.GEOMETRY, crossfall=fc.CROWN, rho=fc.RHO),
        horizontal_curves=fc.CURVES_H,
        n_mc=N_MC,
        duration_s=float(D["T"][-1]),
        length_m=float(D["S"][-1]),
        n_stops=len(D["si"]),
        t_slide=float(slide_time(D)),
        temp_range=[float(D["Tt"].min()), float(D["Tt"].max())],
        ay_max_g=float(np.abs(D["V"] ** 2 * D["kap"]).max() / G),
        vehicles=vehicle_table(),
        results=results,
        creep_event=extra["sedan_C"]["creep"],
        motion_split={k: e["split"] for k, e in extra.items()},
        monte_carlo={k: e["mc"] for k, e in extra.items()},
        events={v: event_study(v) for v in fc.VEHICLES},
        coherence=coherence_study(),
        sweeps=sw,
        door_cases=doors,
        roll_axis=roll_axis_study(),
        workers=n_workers,
        random_drives={
            v: dict(
                n=N_DRIVES,
                units=N_UNITS_PER_DRIVE,
                **summarise_random([r[v] for r in rnd]),
            )
            for v in fc.VEHICLES
        },
        random_drives_door_shift={
            v: summarise_shift([r[v] for r in rnd_shift]) for v in fc.VEHICLES
        },
        multi_week=dict(uniform=multi_week(), gaussian=multi_week(gaussian_drift=True)),
        overnight_60K=overnight(),
        vertical_curves=vertical_curves(),
        photometry=photometry_tables(load_photometry()),
        runtime_s=round(time.time() - t0, 1),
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
            lw=0.9,
            color=col[s],
            alpha=0.85,
            label=None if s in seen else f"{s} ({n} model{'s' if n > 1 else ''})",
        )
        for m, face in ((NEAR_EYE, col[s]), (~NEAR_EYE, "white")):
            ax.plot(
                BETA[m], l["cd"][m], ls="none", marker=mk[s], ms=3, mew=0.7,
                color=col[s], mfc=face, alpha=0.85,
            )  # fmt: skip
        seen.add(s)
    ax.plot(
        [], [], ls="none", marker="o", ms=3, mew=0.7, color=GRAY, mfc="white",
        label="line maximum, inboard\n(not in near-eye profile)",
    )  # fmt: skip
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
    fig, ax = plt.subplots(5, 1, figsize=(7.16, 4.8), sharex=True)
    for a, y, lab, c in zip(
        ax,
        (
            100 * np.tan(D["gamma"]),
            D["V"] * 3.6,
            D["V"] ** 2 * D["kap"],
            D["Tt"],
            -D["Fz"] / G,
        ),
        (
            "Grade (%)",
            "Speed\n(km/h)",
            "Lat. accel.\n(m/s², left +)",
            "Sensor\ntemp. (°C)",
            "Added load\n(kg)",
        ),
        (C[0], GRAY, C[5], C[1], C[6]),
    ):
        a.plot(tm, y, color=c, lw=1.0)
        a.set_ylabel(lab)
    ax[4].set_xlabel("Time (min)")
    ax[4].set_ylim(0, 520)
    for t_, yy, lab, ha in [
        (11.3, 330, "trunk 250 kg + snow (parked, engine off)", "left"),
        (24.0, 465, "+2 passengers", "right"),
        (31.0, 465, "snow slides off (moving)", "left"),
        (34.4, 230, "trunk unloaded", "left"),
    ]:
        ax[4].text(t_, yy, lab, fontsize=6, color=GRAY, ha=ha)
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
        e = apply_correction(k["level"], c[min(unit, c.shape[0] - 1)], slice(None))
        ax[1].plot(
            tm,
            np.degrees(e["worst"]) * drv,
            color=COL[nm],
            ls=STY[nm],
            lw=1.1,
            label=nm,
        )
    ax[1].set_ylabel("Levelling error (deg)\n+ = beam high")
    ax[1].set_xlabel("Time (min)")
    ax[1].legend(loc="lower left", ncol=2, fontsize=6.5)
    ax[1].set_ylim(-4.6, 1.7)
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
        ("sedan_B", "Sedan, ISO B"),
        ("sedan_C", "Sedan, ISO C + potholes"),
        ("van_B", "Van, ISO B"),
        ("van_C", "Van, ISO C + potholes"),
    ]
    fig, ax = plt.subplots(1, 2, figsize=(7.16, 4.0), sharey=True)
    y = np.arange(len(order))
    h = 0.2
    for j, (kk, lab) in enumerate(keys):
        for a, f in zip(ax, ("p95", "out025")):
            a.barh(
                y + (j - 1.5) * h,
                [results[kk][n]["level"]["worst"][f] for n in order],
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
    g = out["random_drives"]["sedan"]["SR gated + EOL + door"]["p95"]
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
        e = apply_correction(k["level"], k["c"][nm], k["V"] > 1.0)["worst"]
        e = np.sort(np.degrees(e).ravel())
        e = e[:: max(1, e.size // 100000)]
        ax.plot(e, 1 - np.arange(e.size) / e.size, color=COL[nm], ls=STY[nm], label=nm)
    ax.axvline(0.25, color=GRAY, lw=0.8, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1.1)
    ax.set_xlim(-3.5, 1.8)
    ax.set_xlabel("Levelling error e (deg, + = beam high)")
    ax.set_ylabel("Fraction of driving time > e")
    ax.legend(fontsize=5.8, loc="lower left")
    fig.tight_layout(pad=0.3)
    return fig


def fig_rollpitch(out):
    """Peak aim error at the 50 m eye by cause, one row per load case or road event."""
    plt = use_style()
    ev = out["events"]["sedan"]
    loads = ("Trunk 250 kg", "Trunk + rear seat, right side")
    rows = list(zip(loads, ev["static"].values()))
    names = {
        "crossfall 2 %": "Crossfall 2%",
        "curve, normal crown": "Curve 0.14 g, normal crown",
        "curve, superelevated": "Curve 0.14 g, superelevated",
        "one-wheel pothole": "Pothole, one wheel",
        "full-width pothole": "Pothole, both wheels",
        "one-wheel hump": "Hump, one wheel",
        "full-width hump": "Hump, both wheels",
    }
    rows += [(lab, ev["events"][k]) for k, lab in names.items()]
    fig, ax = plt.subplots(figsize=(3.5, 2.6))
    y = np.arange(len(rows))
    for part, lab, c, mk in (
        ("pitch", "pitch", C[0], "o"),
        ("roll", "roll", C[1], "^"),
        ("height", "lamp height", C[5], "s"),
    ):
        v = np.array([abs(r["50"][part]) for _, r in rows])
        ok = v > 0.005
        ax.plot(v[ok], y[ok], ls="", marker=mk, ms=4.5, color=c, label=lab)
    ax.axvline(0.25, color=GRAY, lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_xlim(0.007, 5)
    ax.set_xticks([0.01, 0.1, 1.0], ["0.01", "0.1", "1"])
    ax.set_yticks(y, [r[0] for r in rows])
    ax.invert_yaxis()
    ax.set_xlabel("Aim error at the 50 m eye (deg)")
    fig.legend(
        *ax.get_legend_handles_labels(),
        loc="upper center",
        ncol=3,
        fontsize=6.5,
        bbox_to_anchor=(0.65, 1.0),
    )
    fig.tight_layout(pad=0.3, rect=(0, 0, 1, 0.93))
    return fig


def fig_events(out):
    """(a) one-sided pothole, (b) cornering, (c) tilt estimates in the curve, (d) lamps."""
    plt = use_style()
    fig, ax = plt.subplots(2, 2, figsize=(7.16, 4.1))

    def at50(D):
        off, plane, _ = D["eye"][50.0]
        e = split_error(D["p"], D["phi"], D["roll"], D["dz0"], 50.0, off, plane)
        return {k: np.degrees(v) for k, v in e.items()}

    a = ax[0, 0]
    one, both = (
        event("sedan", "one-wheel pothole"),
        event("sedan", "full-width pothole"),
    )
    e = at50(one)
    a.plot(
        one["t"],
        np.degrees(one["roll"]),
        color=GRAY,
        ls=":",
        label="body roll, one wheel",
    )
    a.plot(one["t"], e["all"], color=C[0], label="aim error, one wheel")
    a.plot(
        one["t"],
        e["roll"],
        color=C[1],
        ls="-.",
        label="roll part of aim error, one wheel",
    )
    a.plot(
        both["t"],
        at50(both)["all"],
        color=C[6],
        ls="--",
        label="aim error, both wheels",
    )
    a.set_xlim(-0.2, 1.5)
    a.set_ylim(-0.7, 0.95)
    a.set_xlabel("(a) Time from pothole (s), 50 km/h")
    a.set_ylabel("Angle (deg)")
    a.legend(fontsize=6, loc="upper right")

    a = ax[0, 1]
    for kind, c, lab in (
        ("curve, normal crown", C[1], "normal crown"),
        ("curve, superelevated", C[0], "superelevated"),
    ):
        D = event("sedan", kind)
        a.plot(
            D["t"], np.degrees(D["roll"]), color=c, ls=":", label=f"body roll, {lab}"
        )
        a.plot(D["t"], at50(D)["all"], color=c, label=f"aim error, {lab}")
    a.axhline(0.25, color=GRAY, lw=0.7, ls="--")
    a.set_xlim(-6, 11)
    a.set_ylim(-1.6, 4.3)
    a.set_xlabel("(b) Time (s), left curve R = 140 m at 50 km/h")
    a.legend(fontsize=6, loc="upper left", ncol=2)

    a = ax[1, 0]
    D = event("sedan", "curve, normal crown")
    t = D["t"][99:]
    for three, c, ls, w in ((False, C[1], "-", 2.4), (True, C[0], "--", 1.1)):
        for yaw in (0.0, 1.0):
            av = np.degrees(tilt_error(D, three, yaw)[1])
            a.plot(t, av, color=c, ls=ls, lw=w, label=("two", "three")[three] + "-axis")
    a.text(2.6, 0.095, "1° yaw error", fontsize=6, color=GRAY, ha="center")
    a.text(3.2, -0.135, "perfect mounting", fontsize=6, color=GRAY, ha="center")
    hd, lb = a.get_legend_handles_labels()
    a.legend(hd[::2], lb[::2], fontsize=6, loc="lower left")
    a.set_xlim(-6, 11)
    a.set_xlabel("(c) Time (s), same curve, normal crown")
    a.set_ylabel("Tilt estimate error (deg)")

    a = ax[1, 1]
    p = vehicle("sedan")
    x = np.arange(len(DIST))
    ph = out["events"]["sedan"]["static"][
        "trunk 250 kg + rear seat 150 kg, right side"
    ]["roll_deg"]
    for side, y, off in (("left", p["y_l"], -0.18), ("right", -p["y_l"], 0.18)):
        h = np.degrees([np.arctan(y * ph * DEG / d) for d in DIST])
        z = 0.0
        tot = np.array(
            [np.degrees(lamp_errors(p, z, ph * DEG, z, d)[side][0]) for d in DIST]
        )
        a.bar(
            x + off,
            tot - h,
            0.3,
            color=C[0],
            label="tilt of the beam",
        )
        a.bar(
            x + off,
            h,
            0.3,
            bottom=np.where(h < 0, 0, tot - h),
            color=C[3],
            label="lamp height",
        )
        a.plot(x + off, tot, ls="", marker="D", ms=3.5, color="#111111", label="total")
        for xi, hi in zip(x + off, h):
            a.text(
                xi,
                min(hi, 0) - 0.012,
                side[0].upper(),
                fontsize=6,
                ha="center",
                va="top",
            )
    a.axhline(0, color=GRAY, lw=0.6)
    a.set_ylim(-0.11, 0.42)
    a.set_xticks(x, [f"{d:g}" for d in DIST])
    a.grid(axis="x", visible=False)
    a.set_xlabel(f"(d) Eye distance (m), {ph:.1f}° body roll; L, R = lamp")
    a.set_ylabel("Aim error from roll (deg)")
    by_label = dict(zip(*a.get_legend_handles_labels()[::-1]))
    a.legend(by_label.values(), by_label.keys(), fontsize=6, loc="upper right")
    fig.tight_layout(pad=0.4)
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
        fig_rollpitch=fig_rollpitch(out),
        fig_events=fig_events(out),
    )
    for nm, fig in figs.items():
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(FIG, f"{nm}.{ext}"))
        plt.close(fig)
    return figs


if __name__ == "__main__":
    main()
