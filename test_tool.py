"""Checks of the conversions, optical elements and calibration."""
import numpy as np
from polarimetry import IDEAL, calibrate, classify, ellipse, from_jones, measure, polariser, reconstruct, retarder, stokes

a, e, p = ellipse(stokes([30.0, -70, 10], [12.0, -40, 0], 2.0, 0.8))
assert np.allclose(a, [30, -70, 10]) and np.allclose(e, [12, -40, 0]) and np.allclose(p, 0.8), "there and back"
assert np.allclose(from_jones([1, 0]), [1, 1, 0, 0]) and np.allclose(from_jones([1, 1j]), [2, 0, 0, 2])
rng = np.random.default_rng(0)
E = rng.normal(size=(50, 2)) + 1j * rng.normal(size=(50, 2)); S = from_jones(E)
assert np.allclose(S[:, 0]**2, (S[:, 1:]**2).sum(1)), "fully polarised"
out = from_jones(retarder(45, 90) @ np.array([1, 0])); assert abs(abs(out[3]) - 1) < 1e-12, "quarter-wave plate makes circular light"
out = ellipse(from_jones(retarder(20, 180) @ np.array([1, 0]))); assert abs(out[0] - 40) < 1e-9, "half-wave plate turns by twice the angle"
assert abs(from_jones(polariser(60) @ np.array([1, 0]))[0] - 0.25) < 1e-12, "Malus law"
S = stokes(rng.uniform(-90, 90, 40), rng.uniform(-45, 45, 40), rng.uniform(0.7, 1.3, 40), rng.uniform(0.2, 1, 40))
assert np.allclose(reconstruct(S @ IDEAL.T), S), "ideal instrument"
I = measure(S, rng=rng); M = calibrate(S, I)
assert np.allclose(reconstruct(I, M), S) and not np.allclose(reconstruct(I), S, atol=0.02), "calibration removes fixed errors"
assert list(classify(stokes([0, 0, 0, 0], [1, 20, 44, 0], 1, [1, 1, 1, 0.1]))) == ["linear", "elliptical", "circular", "unpolarised"]
print("PASS polarisation-polarimetry")
