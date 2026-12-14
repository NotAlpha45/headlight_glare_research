"""
7-DOF linear full-car model, four-wheel road input and 3D headlamp geometry.

Axes and signs (small angles): x forward, y to the LEFT, z up; pitch th > 0 is nose-up,
roll ph > 0 is left side up (body leaning to the right).  A body point (x, y) moves by
zs + x*th + y*ph.  Wheel order is FL, FR, RL, RR.

Vehicle data: CommonRoad vehicle models (M. Althoff and G. Wuersching, version 2020a,
Table 6), which converts Table E-5 of R. W. Allen et al., "Vehicle Dynamic Stability and
Rollover", DOT HS 807 956, 1992, to SI units.  Only the CommonRoad document and parameter
files were read, not the DOT report itself.  Everything in GEOMETRY is an assumption.
"""

from typing import Any

import numpy as np
from scipy.signal import cont2discrete, lfilter

G = 9.81
DEG = np.pi / 180.0

# ---------------------------------------------------------------- vehicles
# m total mass, ms sprung mass, muf/mur unsprung mass PER AXLE, Iy/Ix sprung pitch/roll
# inertia, ksf/ksr and csf/csr PER WHEEL, kaf/kar anti-roll (auxiliary) roll stiffness per
# axle (N m/rad; the source lists it as negative by its sign convention), kt per tyre.
VEHICLES: dict[str, dict[str, Any]] = {
    "sedan": dict(
        label="BMW 320i (compact sedan)",
        m=1093.295,
        ms=965.711,
        muf=63.792,
        mur=63.792,
        Lf=1.15620,
        Lr=1.42272,
        Iy=1565.818,
        Ix=207.265,
        ksf=24453.14,
        ksr=19635.50,
        csf=1786.244,
        csr=1649.083,
        kaf=6914.88,
        kar=2643.60,
        Tf=1.38684,
        Tr=1.36398,
        kt=158294.14,
        h_cg=0.57487,
        h_s=0.61373,
        width=1.610,
    ),
    "van": dict(
        label="VW Vanagon (van)",
        m=1478.898,
        ms=1316.609,
        muf=81.144,
        mur=81.144,
        Lf=1.15079,
        Lr=1.32114,
        Iy=2204.323,
        Ix=479.884,
        ksf=33577.44,
        ksr=39125.02,
        csf=2405.564,
        csr=2769.727,
        kaf=33948.22,
        kar=7731.37,
        Tf=1.57429,
        Tr=1.54381,
        kt=212641.57,
        h_cg=0.74782,
        h_s=0.80449,
        width=1.844,
    ),
}

GEOMETRY: dict[str, Any] = dict(
    anti_pitch=0.5,
    trunk_behind_rear_axle=0.8,
    snow_behind_rear_axle=0.6,
    rear_seat_ahead_rear_axle=0.5,
    lamp_ahead_front_axle=0.7,
    lamp_inboard_of_side=0.20,  # lamp centre, from the body side
    lamp_height=dict(sedan=0.60, van=0.75),
    sensor_y=0.50,  # module beside the left headlamp
    sensor_z_above_cg=0.0,
    eye_height=1.10,
    eye_lateral=3.5,  # oncoming eye, to the left of the vehicle centreline
    # roll-axis height above ground at the front and rear axle (m); the source has none,
    # i.e. the roll axis at ground level.  Used only for the lateral-acceleration roll moment
    # and the gravity moment of the leaning body.
    roll_axis=(0.0, 0.0),
)


def vehicle(name, roll_axis=None) -> dict[str, Any]:
    """Parameter set plus load, lamp and sensor positions relative to the sprung CG.
    roll_axis: (front, rear) roll-axis height above ground (m); default GEOMETRY."""
    g = GEOMETRY
    p = dict(VEHICLES[name], name=name)
    hf, hr = g["roll_axis"] if roll_axis is None else roll_axis
    p["h_ra"] = (hf * p["Lr"] + hr * p["Lf"]) / (p["Lf"] + p["Lr"])  # at the CG station
    p["h_roll"] = p["h_s"] - p["h_ra"]  # roll arm of the sprung mass
    p["x"] = dict(
        trunk=-(p["Lr"] + g["trunk_behind_rear_axle"]),
        snow=-(p["Lr"] + g["snow_behind_rear_axle"]),
        pass_=-(p["Lr"] - g["rear_seat_ahead_rear_axle"]),
    )
    p["x_l"] = p["Lf"] + g["lamp_ahead_front_axle"]
    p["y_l"] = p["width"] / 2 - g["lamp_inboard_of_side"]
    p["z_l"] = g["lamp_height"].get(name, 0.60)
    p["pos_s"] = (p["x_l"], g["sensor_y"], g["sensor_z_above_cg"])
    return p


def wheel_xy(p):
    x = np.array([p["Lf"], p["Lf"], -p["Lr"], -p["Lr"]])
    y = np.array([p["Tf"], -p["Tf"], p["Tr"], -p["Tr"]]) / 2
    return x, y


def matrices(p):
    """M, C, K and input matrix Bq for q = [zs, th, ph, zu1..zu4],
    u = [zr1..zr4, Fz, My, Mx]."""
    M = np.diag([p["ms"], p["Iy"], p["Ix"]] + [p["muf"] / 2] * 2 + [p["mur"] / 2] * 2)
    K, C = np.zeros((7, 7)), np.zeros((7, 7))
    X, Y = wheel_xy(p)
    ks, cs = [p["ksf"]] * 2 + [p["ksr"]] * 2, [p["csf"]] * 2 + [p["csr"]] * 2
    for j in range(4):
        t = np.zeros(7)
        t[:3] = 1.0, X[j], Y[j]
        t[3 + j] = -1.0
        K += ks[j] * np.outer(t, t)
        C += cs[j] * np.outer(t, t)
        K[3 + j, 3 + j] += p["kt"]
    for i, ka, T in ((3, p["kaf"], p["Tf"]), (5, p["kar"], p["Tr"])):
        t = np.zeros(7)  # anti-roll bar: body roll minus axle roll
        t[2], t[i], t[i + 1] = 1.0, -1.0 / T, 1.0 / T
        K += ka * np.outer(t, t)
    # gravity on the leaning body, about the roll axis (at ground level in the source)
    K[2, 2] -= p["ms"] * G * p.get("h_roll", p["h_s"])
    Bq = np.zeros((7, 7))
    for j in range(4):
        Bq[3 + j, j] = p["kt"]
    Bq[0, 4] = Bq[1, 5] = Bq[2, 6] = 1.0
    return M, C, K, Bq


def state_space(p):
    M, C, K, Bq = matrices(p)
    Mi = np.linalg.inv(M)
    A = np.block([[np.zeros((7, 7)), np.eye(7)], [-Mi @ K, -Mi @ C]])
    return A, np.vstack([np.zeros((7, 7)), Mi @ Bq]), K, Bq


def static(p, mass, x, y=0.0):
    """Static displacement for a point mass at (x, y) relative to the sprung CG."""
    _, _, K, Bq = matrices(p)
    F = -mass * G
    return np.linalg.solve(K, Bq @ np.array([0, 0, 0, 0, F, F * x, F * y]))


def simulate(p, U, dt):
    """Response to inputs U [n x 7] (zero-order hold), started from static equilibrium.
    Each mode of the discrete system is run through a first-order filter."""
    A, B, K, Bq = state_space(p)
    d: Any = cont2discrete((A, B, np.eye(14), np.zeros((14, 7))), dt, method="zoh")
    lam, V = np.linalg.eig(d[0])
    Vi = np.linalg.inv(V)
    x0 = np.zeros(14)
    x0[:7] = np.linalg.solve(K, Bq @ U[0])
    z0, W = Vi @ x0, (U @ d[1].T).astype(complex) @ Vi.T
    Z: Any = np.empty((len(U), 14), complex)
    for i in range(14):
        w = np.concatenate([[z0[i]], W[:-1, i]])
        Z[:, i] = lfilter([1.0], [1.0, -lam[i]], w)
    X = (Z @ V.T).real
    dX = np.diff(X, axis=0) / dt
    return X, np.vstack([dX, dX[-1]])


def checks(p) -> dict[str, Any]:
    """Sanity figures for the parameter table."""
    A, _, K, Bq = state_space(p)
    ev, vec = np.linalg.eig(A)
    body, hop = [], []
    for e, v in zip(ev, vec.T):
        if e.imag <= 0:
            continue
        f, z = abs(e) / 2 / np.pi, -e.real / abs(e)
        if f > 6:
            hop.append([round(f, 2), round(z, 2)])
            continue
        # energy-like participation decides the label of a body mode
        a = np.abs(v[:3]) * np.sqrt([p["ms"], p["Iy"], p["Ix"]])
        body.append((["heave", "pitch", "roll"][int(np.argmax(a))], f, z, a / a.max()))
    L, W = p["Lf"] + p["Lr"], p["ms"] * G
    u = np.zeros(7)
    u[5] = (1 - GEOMETRY["anti_pitch"]) * p["ms"] * G * p["h_s"]  # 1 g
    th_g = np.linalg.solve(K, Bq @ u)[1] / DEG
    u = np.zeros(7)
    u[6] = p["ms"] * G * p.get("h_roll", p["h_s"])
    ph_g = np.linalg.solve(K, Bq @ u)[2] / DEG

    def s(m, k, y=0.0):
        return static(p, m, p["x"][k], y)

    return dict(
        label=p["label"],
        defl_front_mm=1e3 * W * p["Lr"] / L / 2 / p["ksf"],
        defl_rear_mm=1e3 * W * p["Lf"] / L / 2 / p["ksr"],
        body_modes=[
            [n, round(f, 2), round(z, 2)]
            for n, f, z, _ in sorted(body, key=lambda b: b[1])
        ],
        wheel_hop=sorted(hop),
        pitch_trunk250=float(s(250, "trunk")[1] / DEG),
        pitch_snow50=float(s(50, "snow")[1] / DEG),
        pitch_pass150=float(s(150, "pass_")[1] / DEG),
        pitch_brake075=float(-0.75 * th_g),
        pitch_grade7=float(th_g * np.sin(np.arctan(0.07))),
        roll_per_g=float(ph_g),
        roll_asym=float((s(250, "trunk", -0.35) + s(150, "pass_", -0.40))[2] / DEG),
    )


# ---------------------------------------------------------------- road
# Horizontal curves: (centre station, +1 left / -1 right, radius, spiral length, arc length,
# superelevation or None for normal crown).  Radii are at or above the City of Calgary
# minima for the zone speed; e and spiral length A^2/R follow Alberta HGDG Table B-3-5-3c.
CURVES_H = [
    (1200.0, -1, 300.0, 33.0, 100.0, 0.031),  # 60 km/h
    (3525.0, +1, 90.0, 20.0, 40.0, None),  # 40 km/h residential, 12 % downgrade
    (5570.0, +1, 140.0, 35.0, 60.0, 0.037),  # 50 km/h
    (7950.0, -1, 400.0, 39.0, 150.0, 0.031),  # 70 km/h
    (9900.0, +1, 400.0, 39.0, 150.0, 0.031),  # 70 km/h
]
CROWN = 0.02  # normal crown; the lane falls to the right (driving on the right)
RHO = 3.6  # coherence exponent: median of the six fitted roads shown by Bogsjo (2008)


def alignment(s, curves=CURVES_H, crown=CROWN):
    """Curvature (1/m, left +), lane cross slope (left side up +) and slope of the plane that
    joins the lane and the opposing lane.  On a normal crown the two lanes fall away from the
    centreline symmetrically, so the joining plane is level."""
    kap = np.zeros_like(s)
    cross = np.full_like(s, crown)
    plane = np.zeros_like(s)
    for c, sgn, R, Ls, La, e in curves:
        half = La / 2 + Ls
        w = np.clip((half - np.abs(s - c)) / Ls, 0.0, 1.0)
        kap += sgn * w / R
        if e is not None:
            cross += w * (-sgn * e - crown)
            plane += w * (-sgn * e)
    return kap, cross, plane


def coherent_pair(n_pts, ds, gd0, rng_l, rng_r, track, rho=RHO, n_hp=0.05):
    """Left and right ISO 8608 profiles (w = 2) with equal spectra and coherence
    exp(-rho * track * n) (Bogsjo 2008).  rho = 0 gives identical profiles."""
    n = np.fft.rfftfreq(n_pts, ds)
    amp = np.zeros_like(n)
    m = n >= n_hp
    amp[m] = np.sqrt(2.0 * gd0 * (n[m] / 0.1) ** -2.0 * (n[1] - n[0])) * n_pts / 2.0
    a, b = (np.exp(1j * r.uniform(0, 2 * np.pi, n.size)) for r in (rng_l, rng_r))
    coh = np.exp(-rho * track * n)
    right = coh * a + np.sqrt(1 - coh**2) * b
    return np.fft.irfft(amp * a, n_pts), np.fft.irfft(amp * right, n_pts)


# ---------------------------------------------------------------- headlamp geometry
def rotation(th, ph):
    """Body-to-road rotation for nose-up pitch th and left-up roll ph (roll applied first)."""
    ct, st, cp, sp = np.cos(th), np.sin(th), np.cos(ph), np.sin(ph)
    return np.array(
        [[ct, -st * sp, -st * cp], [0 * ct, cp, -sp], [st, ct * sp, ct * cp]]
    )


def eye_elevation(th, ph, dz, c, d, y_lamp, z_lamp, aim=0.0, y_eye=None, h_eye=None):
    """Elevation (rad) of the oncoming eye above the lamp's cutoff plane.

    th, ph: body pitch and roll relative to the road plane joining lamp and eye; dz: height
    change of the lamp; c: levelling correction and aim: nominal aim (both rotate the cutoff
    about the lamp's lateral axis, + = up); d: distance ahead of the lamp."""
    y_eye = GEOMETRY["eye_lateral"] if y_eye is None else y_eye
    h_eye = GEOMETRY["eye_height"] if h_eye is None else h_eye
    vx, vy, vz = d, y_eye - y_lamp, h_eye - z_lamp - dz
    R = rotation(th, ph)
    bx = R[0, 0] * vx + R[1, 0] * vy + R[2, 0] * vz  # road-to-body: transpose
    bz = R[0, 2] * vx + R[1, 2] * vy + R[2, 2] * vz
    a = aim + c
    return np.arcsin((bz * np.cos(a) - bx * np.sin(a)) / np.sqrt(vx**2 + vy**2 + vz**2))


def eye_error(th, ph, dz, c, d, y_lamp, z_lamp, aim=0.0, y_eye=None, h_eye=None):
    """Aim error at the eye (rad, + = beam high): drop of the eye in the beam pattern."""
    pos = (d, y_lamp, z_lamp, aim, y_eye, h_eye)
    return eye_elevation(0.0, 0.0, 0.0, 0.0, *pos) - eye_elevation(th, ph, dz, c, *pos)


# ---------------------------------------------------------------- accelerometer
def specific_force(p, X, dX, Acc, V, kap, dt):
    """Specific force (m/s^2) in body axes at the sensor position, [3 x n].
    Stations are horizontal distances (elevation is the integral of grade over them), so
    Acc = S'' is the horizontal acceleration and the vertical acceleration of climbing a
    grade is already in the heave state; neither needs a grade term.  V is likewise the
    horizontal speed (0.7 % below the speed along the road on a 12 % grade)."""
    xs, ys, zs = p["pos_s"]
    dd = np.gradient(dX[:, :3], dt, axis=0)
    r = V * kap  # yaw rate
    dr = np.gradient(r, dt)
    ax = Acc - r**2 * xs - dr * ys - dd[:, 1] * zs
    ay = V * r + dr * xs - r**2 * ys - dd[:, 2] * zs
    az = dd[:, 0] + xs * dd[:, 1] + ys * dd[:, 2] + G
    R = rotation(X[:, 1], X[:, 2])
    return np.stack([R[0, i] * ax + R[1, i] * ay + R[2, i] * az for i in range(3)])


def mounted(f, yaw, roll):
    """Specific force in the axes of a sensor mounted with small yaw and roll errors (rad)."""
    return np.stack(
        [f[0] + yaw * f[1], f[1] - yaw * f[0] + roll * f[2], f[2] - roll * f[1]]
    )


def tilt(f, three_axis=False):
    """Pitch estimate (rad, nose-up +): atan2(fx, fz), or the roll-robust three-axis form."""
    return np.arctan2(f[0], np.hypot(f[1], f[2]) if three_axis else f[2])
