"""Consistency checks for the sampling parametrizations of the Fortran core.

The transit and RV residuals computed with a reparametrized set of planet
parameters (is_log_P, is_ew) must equal the residuals computed with the same
physical parameters given directly.

Run with ``python tests/test_parametrizations.py`` (or pytest) after building
the ``pyaneti`` extension module (e.g. ``pip install .``).
"""
import numpy as np
import pyaneti as pti

# Light curve set-up: one band, one radius, no supersampling
XTR = np.linspace(-1.0, 21.0, 4001)
YTR = np.ones_like(XTR)
TRLAB = np.zeros(len(XTR), dtype=int)
RPS = np.array([0.1])
LDC = np.array([0.4, 0.3])  # q1, q2
N_CAD = np.array([1])
T_CAD = np.array([0.0204])

# RV set-up: one instrument
XRV = np.linspace(0.0, 30.0, 300)
YRV = np.zeros_like(XRV)
TLAB = np.zeros(len(XRV), dtype=int)


def res_tr(t0, P, e, w, i, a, flag):
    pars = np.array([[t0], [P], [e], [w], [i], [a]])
    return pti.find_res_tr(XTR, YTR, TRLAB, pars, RPS, LDC,
                           np.array(flag), N_CAD, T_CAD, 1)


def res_rv(t0, P, e, w, k, flag):
    params = np.array([[t0], [P], [e], [w], [k], [0.0], [0.0], [0.0]])
    return pti.find_res_rv(XRV, YRV, TLAB, params, np.array(flag))


INC = np.deg2rad(89.0)


def test_log_period_transit():
    ref = res_tr(0.0, 10.0, 0.0, np.pi / 2, INC, 20.0, [0, 0, 0, 0])
    log = res_tr(0.0, 1.0, 0.0, np.pi / 2, INC, 20.0, [1, 0, 0, 0])
    assert np.allclose(log, ref, rtol=0.0, atol=1e-12)


def test_log_period_rv():
    ref = res_rv(0.0, 10.0, 0.1, 1.0, 0.01, [0, 0, 0, 0])
    log = res_rv(0.0, 1.0, 0.1, 1.0, 0.01, [1, 0, 0, 0])
    assert np.allclose(log, ref, rtol=0.0, atol=1e-12)


def _ew(e, w):
    return np.sqrt(e) * np.sin(w), np.sqrt(e) * np.cos(w)


def test_ew_all_quadrants_transit():
    for w in [0.5, 2.0, 3.57, 5.0]:  # 3.57 rad: sqrt(e)sin(w) and sqrt(e)cos(w) both < 0
        ew1, ew2 = _ew(0.1, w)
        ref = res_tr(0.0, 10.0, 0.1, w, INC, 20.0, [0, 0, 0, 0])
        new = res_tr(0.0, 10.0, ew1, ew2, INC, 20.0, [0, 1, 0, 0])
        assert np.allclose(new, ref, rtol=0.0, atol=1e-12), w


def test_ew_all_quadrants_rv():
    for w in [0.5, 2.0, 3.57, 5.0]:
        ew1, ew2 = _ew(0.1, w)
        ref = res_rv(0.0, 10.0, 0.1, w, 0.01, [0, 0, 0, 0])
        new = res_rv(0.0, 10.0, ew1, ew2, 0.01, [0, 1, 0, 0])
        assert np.allclose(new, ref, rtol=0.0, atol=1e-12), w


if __name__ == '__main__':
    failed = 0
    for name, fn in list(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn()
                print(f'PASS {name}')
            except AssertionError as err:
                failed += 1
                print(f'FAIL {name} {err}')
    raise SystemExit(1 if failed else 0)
