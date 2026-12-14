"""Tests for the full-car model.  Run:  uv run python -m unittest discover tests"""

import math
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "sim"))
import fullcar as fc  # noqa: E402
import halfcar_reference as hc  # noqa: E402
import levelling_sim as ls  # noqa: E402


def equivalent_fullcar(h):
    """Full-car parameters with the same heave-pitch dynamics as the half-car set h."""
    return dict(
        ms=h["M"], Iy=h["I"], Ix=500.0, muf=h["mu"], mur=h["mu"], Lf=h["Lf"], Lr=h["Lr"],
        ksf=h["kf"] / 2, ksr=h["kr"] / 2, csf=h["cf"] / 2, csr=h["cr"] / 2,
        kaf=8000.0, kar=3000.0, Tf=1.5, Tr=1.5, kt=h["kt"] / 2, h_s=h["h_cg"],
    )  # fmt: skip


class HalfCarRegression(unittest.TestCase):
    def test_symmetric_inputs_reproduce_half_car(self):
        """Equal left/right profiles, centred loads, no curve, no crossfall."""
        h = hc.MIDSIZE
        p = equivalent_fullcar(h)
        T = np.arange(0, 120, hc.DT)
        V = 14.0 + 3.0 * np.sin(0.2 * T)
        S = np.cumsum(V) * hc.DT
        Acc = np.gradient(V, hc.DT)
        gamma = 0.06 * np.sin(S / 150)
        s = np.arange(-20, S[-1] + 20, 0.05)
        z = fc.coherent_pair(
            s.size,
            0.05,
            256e-6,
            np.random.default_rng(1),
            np.random.default_rng(2),
            1.5,
        )[0] + 9.0 * (1 - np.cos(s / 150))
        z[(s > 300) & (s < 303.7)] += 0.075

        def zr(x):
            return np.interp(x, s, z)

        Fz = np.where(T > 40, -2500.0, 0.0)
        My = 2.35 * Fz * -1
        Xh, _ = hc.simulate(h, T, S, Acc, gamma, Fz, My, zr)
        My_tot = My + 0.5 * h["M"] * (Acc + hc.G * np.sin(gamma)) * h["h_cg"]
        f, r = zr(S + h["Lf"]), zr(S - h["Lr"])
        Xf, _ = fc.simulate(p, np.stack([f, f, r, r, Fz, My_tot, 0 * T], axis=1), hc.DT)
        self.assertGreater(np.ptp(Xh[:, 1]), math.radians(3))  # the case is not trivial
        self.assertLess(np.abs(Xf[:, 1] - Xh[:, 1]).max(), 1e-9)  # pitch (rad)
        self.assertLess(np.abs(Xf[:, 0] - Xh[:, 0]).max(), 1e-9)  # heave (m)
        self.assertLess(np.abs(Xf[:, 2]).max(), 1e-9)  # no roll


class Statics(unittest.TestCase):
    def test_roll_under_offset_load(self):
        """Roll moment balance: load moment = roll stiffness of springs, bars and tyres."""
        for name in fc.VEHICLES:
            p = fc.vehicle(name)
            q = fc.static(p, 100.0, 0.0, 0.4)
            _, Y = fc.wheel_xy(p)
            tyre = p["kt"] * q[3:] @ Y  # roll moment carried by the tyres
            gravity = p["ms"] * fc.G * p["h_s"] * q[2]
            self.assertAlmostEqual(tyre, -100 * fc.G * 0.4 + gravity, places=6)
            self.assertLess(q[2], 0)  # load on the left lowers the left side

    def test_left_curve_leans_right(self):
        p = fc.vehicle("sedan")
        U = np.zeros((2000, 7))
        U[:, 6] = p["ms"] * p["h_s"] * 1.0
        X, _ = fc.simulate(p, U, 0.01)
        self.assertGreater(X[-1, 2], 0)


class EyeAngle(unittest.TestCase):
    def test_hand_calculation(self):
        """d = 50 m, lamp 0.6 m left and 0.6 m high, eye 3.5 m left and 1.1 m high,
        pitch +1 deg, roll +2 deg, lamp raised 0.02 m.

        Vector to the eye: (50, 2.9, 0.48), length 50.0863 m.
        Body z axis in road axes: (-sin1 cos2, -sin2, cos1 cos2)
                                = (-0.0174418, -0.0348995, 0.9992386).
        z = -0.872090 - 0.101209 + 0.479635 = -0.493664 -> elevation -0.564736 deg.
        Level lamp: (50, 2.9, 0.5), asin(0.5/50.0865) = 0.571980 deg.
        Aim error at the eye = 1.136716 deg (1 from pitch, 0.116 roll, 0.023 height,
        less small second-order terms)."""
        th, ph = np.radians([1.0, 2.0])
        el = fc.eye_elevation(th, ph, 0.02, 0.0, 50.0, 0.6, 0.6, y_eye=3.5, h_eye=1.1)
        self.assertAlmostEqual(math.degrees(el), -0.564736, places=4)
        err = fc.eye_error(th, ph, 0.02, 0.0, 50.0, 0.6, 0.6)
        self.assertAlmostEqual(math.degrees(err), 1.136716, places=4)

    def test_roll_error_is_the_same_for_both_lamps(self):
        """Beam tilt plus lamp height: (y_eye - y) ph / d + y ph / d = y_eye ph / d."""
        p = fc.vehicle("sedan")
        e = ls.lamp_errors(p, 0.0, 0.03, 0.0, 50.0)
        for side in ("left", "right"):
            self.assertAlmostEqual(e[side][0], 3.5 * 0.03 / 50, delta=2e-5)

    def test_eye_follows_the_curve(self):
        """Inside a circular curve the road leaves the tangent by about d^2 / 2R."""
        s = np.arange(0, 500, 0.05)
        road = dict(s=s, **ls.horizontal(s, [(250, 1, 300.0, 30.0, 200.0, None)], 0.02))
        off, _, ok = ls.eye_road(road, np.array([50.0, 200.0]), 50.0)
        self.assertAlmostEqual(off[0], 0.0, places=9)
        self.assertAlmostEqual(off[1], 50**2 / 600, delta=0.02)
        self.assertTrue(ok.all())

    def test_correction_cancels_pitch_on_axis(self):
        e = fc.eye_error(0.03, 0.0, 0.0, -0.03, 50.0, 3.5, 0.6)
        self.assertAlmostEqual(float(e), 0.0, places=9)


class SensorAndRoad(unittest.TestCase):
    def test_three_axis_removes_static_roll(self):
        p = fc.vehicle("sedan")
        X = np.zeros((50, 14))
        X[:, 1], X[:, 2] = 0.08, 0.06
        f = fc.specific_force(
            p, X, 0 * X, np.zeros(50), np.zeros(50), np.zeros(50), 0.01
        )
        self.assertAlmostEqual(fc.tilt(f, True)[25], 0.08, places=12)
        self.assertGreater(fc.tilt(f)[25], 0.08)

    def test_constant_acceleration_on_a_grade(self):
        """12% grade, 1.5 m/s^2: the specific force equals the second derivative of the
        sensor's path plus gravity (the climb is counted once, through the heave)."""
        p = dict(ls.vehicle("sedan"), pos_s=(0.0, 0.0, 0.0))
        s = np.arange(-20.0, 1000.0, 0.05)
        grade = np.full_like(s, 0.12)
        road = dict(
            s=s, grade=grade, elev=np.cumsum(grade * 0.05), kap=0 * s, cross=0 * s
        )
        T = np.arange(0.0, 20.0, ls.DT)
        V, S, Acc = 5.0 + 1.5 * T, 5.0 * T + 0.75 * T**2, np.full_like(T, 1.5)
        D = ls.vehicle_response(
            p, road, [0 * s, 0 * s], T, S, V, Acc, np.zeros((3, T.size))
        )
        X = D["X"]
        a = [np.gradient(np.gradient(x, ls.DT), ls.DT) for x in (S, X[:, 0])]
        R = fc.rotation(X[:, 1], X[:, 2])
        f_in = (a[0], 0 * T, a[1] + fc.G)
        truth = np.stack([sum(R[j, i] * f_in[j] for j in range(3)) for i in range(3)])
        m = (T > 10) & (T < 19)  # away from the ends of the finite differences
        err = np.degrees(fc.tilt(D["f"]) - fc.tilt(truth))[m]
        self.assertGreater(a[1][m].mean(), 0.17)  # the climb is in the heave
        self.assertLess(np.abs(err).max(), 0.01)

    def test_lever_arm_terms(self):
        """Sensor off the CG, varying speed and a bump under the left track: the
        specific force equals the second derivative of the sensor's path (full rotation)
        plus gravity, so the lever-arm terms are right to first order."""
        p = ls.vehicle("sedan")
        p["pos_s"] = (
            *p["pos_s"][:2],
            0.3,
        )  # the module's x, y; raised to test the z terms
        s = np.arange(-20.0, 1000.0, 0.05)
        flat = 0 * s
        road = dict(s=s, grade=flat, elev=flat, kap=flat, cross=flat)
        bump = 0.03 * np.exp(-(((s - 120.0) / 8.0) ** 2))  # left track; smooth, so the
        # finite-difference truth is accurate
        T = np.arange(0.0, 20.0, ls.DT)
        V = 12.0 + 3.0 * np.sin(0.8 * T)
        S = 12.0 * T + 3.75 * (1 - np.cos(0.8 * T))
        Acc = 2.4 * np.cos(0.8 * T)
        D = ls.vehicle_response(
            p, road, [bump, flat], T, S, V, Acc, np.zeros((3, T.size))
        )
        X = D["X"]
        R = fc.rotation(X[:, 1], X[:, 2])
        r = np.asarray(p["pos_s"], dtype=float)
        pos = np.stack([S, 0 * T, X[:, 0]]) + np.einsum("ijt,j->it", R, r)
        a = np.gradient(np.gradient(pos, ls.DT, axis=1), ls.DT, axis=1)
        f_in = a + np.array([0.0, 0.0, fc.G])[:, None]
        truth = np.einsum("jit,jt->it", R, f_in)
        m = (T > 1) & (T < 19)
        self.assertGreater(np.ptp(np.degrees(X[m, 2])), 0.1)  # the bump rolls the body
        for i in range(3):
            self.assertLess(np.abs(D["f"][i] - truth[i])[m].max(), 0.02)  # m/s^2
        err = np.degrees(fc.tilt(D["f"]) - fc.tilt(truth))[m]
        self.assertLess(np.abs(err).max(), 0.01)

    def test_coherence(self):
        """The generated pair has equal spectra and the target coherence."""
        from scipy.signal import coherence

        a, b = fc.coherent_pair(
            2**18, 0.05, 64e-6, np.random.default_rng(3), np.random.default_rng(4), 1.4
        )
        self.assertAlmostEqual(a.std() / b.std(), 1.0, delta=0.03)
        n, c2 = coherence(a, b, fs=20.0, nperseg=4096)
        m = (n > 0.08) & (n < 0.5)
        target = np.exp(-2 * fc.RHO * 1.4 * n[m])
        self.assertLess(np.abs(c2[m] - target).mean(), 0.05)


if __name__ == "__main__":
    unittest.main()
