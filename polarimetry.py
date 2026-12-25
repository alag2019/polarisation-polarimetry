"""Polarisation states and a six-channel polarimeter with realistic errors."""
import numpy as np

CHANNELS = ("H", "V", "D", "A", "R", "L")
IDEAL = 0.5 * np.array([[1, 1, 0, 0], [1, -1, 0, 0], [1, 0, 1, 0], [1, 0, -1, 0], [1, 0, 0, 1], [1, 0, 0, -1]], float)
GAIN = np.array([1.10, 0.91, 1.06, 0.95, 0.88, 1.13])
CROSSTALK = np.array([[0.90, 0.00, 0.06, 0.00, 0.04, 0.00], [0.00, 0.90, 0.00, 0.06, 0.00, 0.04], [0.05, 0.00, 0.91, 0.00, 0.04, 0.00],
                      [0.00, 0.05, 0.00, 0.91, 0.00, 0.04], [0.05, 0.00, 0.05, 0.00, 0.90, 0.00], [0.00, 0.05, 0.00, 0.05, 0.00, 0.90]])


def stokes(azimuth, ellipticity, power=1.0, dop=1.0):
    """Stokes vector (last axis = S0..S3) from the ellipse angles in degrees.

    azimuth -90..90, ellipticity -45 (left circular) .. 45 (right circular), dop degree of
    polarisation 0..1.
    """
    a, e, power, dop = np.broadcast_arrays(np.radians(azimuth), np.radians(ellipticity), power, dop)
    return np.stack([power, power * dop * np.cos(2 * e) * np.cos(2 * a), power * dop * np.cos(2 * e) * np.sin(2 * a), power * dop * np.sin(2 * e)], -1)


def from_jones(E):
    """Stokes vector of a Jones vector (Ex, Ey), with the sign convention S3 = 2 Im(conj(Ex) Ey)."""
    x, y = np.asarray(E)[..., 0], np.asarray(E)[..., 1]
    c = np.conj(x) * y
    return np.stack([abs(x)**2 + abs(y)**2, abs(x)**2 - abs(y)**2, 2 * c.real, 2 * c.imag], -1)


def ellipse(S):
    """Azimuth, ellipticity (degrees) and degree of polarisation of Stokes vectors."""
    S = np.asarray(S, float)
    p = np.linalg.norm(S[..., 1:], axis=-1)
    e = 0.5 * np.arcsin(np.clip(S[..., 3] / np.maximum(p, 1e-300), -1, 1))
    return np.degrees(0.5 * np.arctan2(S[..., 2], S[..., 1])), np.degrees(e), p / S[..., 0]


def retarder(angle, delay):
    """Jones matrix of a wave plate: fast axis angle and delay in degrees (90 = quarter wave)."""
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    U = np.array([[c, -s], [s, c]])
    return U @ np.diag([1, np.exp(1j * np.radians(delay))]) @ U.T


def polariser(angle):
    """Jones matrix of a linear polariser at an angle in degrees."""
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    return np.array([[c * c, c * s], [c * s, s * s]])


def measure(S, noise=0.0, drift=0.0, dark=0.0, rng=None, gain=GAIN, crosstalk=CROSSTALK):
    """Six readings (H, V, D, A, R, L) of an imperfect instrument.

    noise random error, drift gain change from sample to sample, dark largest offset; all
    relative to the light power. gain (6) and crosstalk (6 x 6) are the fixed errors.
    """
    rng = rng or np.random.default_rng()
    S = np.atleast_2d(S)
    size, P = (len(S), 6), S[:, :1]
    I = gain * (1 + drift * rng.standard_normal(size)) * (S @ (crosstalk @ IDEAL).T)
    return np.clip(I + dark * P * rng.random(size) + noise * P * rng.standard_normal(size), 0, None)


def calibrate(S, readings):
    """Matrix (4 x 6) that turns readings into Stokes vectors, from measured known states S."""
    return np.linalg.lstsq(readings, S, rcond=None)[0].T


def reconstruct(readings, matrix=None):
    """Stokes vectors from readings; without a matrix an ideal instrument is assumed."""
    M = np.linalg.pinv(IDEAL) if matrix is None else matrix
    return np.atleast_2d(readings) @ M.T


def classify(S, linear=5.0, circular=40.0, unpolarised=0.3):
    """Names 'linear', 'elliptical', 'circular' or 'unpolarised' from Stokes vectors.

    linear, circular: limits of |ellipticity| in degrees; unpolarised: limit of the degree of polarisation.
    """
    _, e, p = ellipse(S)
    return np.where(p < unpolarised, "unpolarised", np.where(np.abs(e) < linear, "linear", np.where(np.abs(e) > circular, "circular", "elliptical")))
