"""
Synthetic round-trip tests for the tilt orientation convention.

Convention tested: H2 is 90 degrees clockwise from H1 (like E from N), Z is
positive up, and ``tilt_dir`` is the direction, in degrees clockwise from
H1, toward which the top of the Z component leans. ``tilt_ang`` is the
angle of Z away from vertical.
"""

import numpy as np
import pytest
from obstools.atacr import utils

NWIN = 60
NPTS = 1024
TILTFREQS = [0.02, 0.2]


def _synthetic(tilt_dir, tilt_ang, seed=0):
    """
    Build H1, H2, Z spectra for a sensor whose Z axis leans by ``tilt_ang``
    toward ``tilt_dir`` (degrees CW from H1). Tilt noise ``a`` is a
    horizontal signal along the lean direction; ``b`` is uncorrelated
    horizontal noise along the perpendicular direction.
    """
    rng = np.random.default_rng(seed)
    a = rng.standard_normal((NWIN, NPTS))
    b = 0.3*rng.standard_normal((NWIN, NPTS))
    n = 1.e-3*rng.standard_normal((NWIN, NPTS))
    u = np.radians(tilt_dir)
    # Unit vector of the lean direction is cos(u)*e1 + sin(u)*e2
    h1 = a*np.cos(u) - b*np.sin(u)
    h2 = a*np.sin(u) + b*np.cos(u)
    z = np.tan(np.radians(tilt_ang))*a + n
    ft1, ft2, ftZ = [np.fft.fft(x, axis=1) for x in (h1, h2, z)]
    f = np.arange(NPTS//2)/NPTS
    goodwins = np.ones(NWIN, dtype=bool)
    return ft1, ft2, ftZ, f, goodwins


def _angdiff(a, b):
    return np.abs((a - b + 180.) % 360. - 180.)


def test_rotate_dir_is_clockwise_from_H1():
    h1 = np.array([1., 0.])
    h2 = np.array([0., 1.])
    np.testing.assert_allclose(utils.rotate_dir(h2, h1, 0.), h1, atol=1e-12)
    np.testing.assert_allclose(utils.rotate_dir(h2, h1, 90.), h2, atol=1e-12)
    np.testing.assert_allclose(utils.rotate_dir(h2, h1, 180.), -h1,
                               atol=1e-12)
    np.testing.assert_allclose(utils.rotate_dir(h2, h1, 270.), -h2,
                               atol=1e-12)


@pytest.mark.parametrize("tilt_dir", [0., 3., 30., 100., 185., 200., 290.,
                                      356.])
@pytest.mark.parametrize("tilt_ang", [0.5, 2.])
def test_calculate_tilt_round_trip(tilt_dir, tilt_ang):
    ft1, ft2, ftZ, f, goodwins = _synthetic(tilt_dir, tilt_ang)
    out = utils.calculate_tilt(ft1, ft2, ftZ, None, f, goodwins, TILTFREQS)
    est_dir, est_ang, phase_value = out[7], out[8], out[10]
    assert 0. <= est_dir < 360.
    assert _angdiff(est_dir, tilt_dir) <= 1.
    assert abs(est_ang - tilt_ang) < 0.05*tilt_ang
    # Chosen direction is where H and Z are in phase
    assert abs(phase_value) < np.pi/2


@pytest.mark.parametrize("tilt_dir", [30., 200.])
def test_ZH_correction_uses_tilt_direction(tilt_dir):
    """
    Mirrors the 'ZH' correction in classes.EventStream.correct_data: after
    removing TF_ZH * H(tilt_dir) from Z, almost no tilt noise should remain.
    """
    ft1, ft2, ftZ, f, goodwins = _synthetic(tilt_dir, 2.)
    out = utils.calculate_tilt(ft1, ft2, ftZ, None, f, goodwins, TILTFREQS)
    cHH, cHZ, est_dir = out[0], out[1], out[7]
    nf = len(f)
    TF_ZH = np.conj(cHZ)/cHH
    ftH = utils.rotate_dir(ft2, ft1, est_dir)
    corr = ftZ[:, :nf] - TF_ZH*ftH[:, :nf]
    ratio = np.mean(np.abs(corr)**2)/np.mean(np.abs(ftZ[:, :nf])**2)
    assert ratio < 0.01
