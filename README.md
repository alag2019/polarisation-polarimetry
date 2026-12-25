# Polarisation states and polarimeter calibration

Convert between descriptions of polarised light and show how calibration corrects an imperfect polarimeter.

![Output of the example](example.png)

## Background

Polarised light is described by four Stokes numbers. A simple polarimeter measures light behind six analysers. Real channels have unequal gain, leakage and noise, so the textbook formulas give wrong results. Measuring a few known states gives a calibration matrix that removes the fixed errors. The tool simulates the instrument, calibrates it, and sorts the light into linear, elliptical and circular.

## Requirements

Python 3.9 or newer with NumPy (tested with Python 3.12.10, NumPy 2.5.5 and SciPy 1.18.1). Matplotlib is needed only for the figure.

## How to run

1. Download this repository and open a terminal in it.
2. Type:

```
pip install numpy matplotlib
python test_tool.py      # checks the installation, prints PASS
python run_example.py    # runs the example and draws the figure
```

## Files

| File | Content |
|---|---|
| `polarimetry.py` | Polarisation states and a six-channel polarimeter with realistic errors. |
| `run_example.py` | Example that draws the figure above |
| `test_tool.py` | Checks; prints PASS |

## Functions: inputs and outputs

```text
stokes(azimuth, ellipticity, power=1.0, dop=1.0)
    Stokes vector (last axis = S0..S3) from the ellipse angles in degrees.

    azimuth -90..90, ellipticity -45 (left circular) .. 45 (right circular), dop degree of
    polarisation 0..1.

from_jones(E)
    Stokes vector of a Jones vector (Ex, Ey), with the sign convention S3 = 2 Im(conj(Ex) Ey).

ellipse(S)
    Azimuth, ellipticity (degrees) and degree of polarisation of Stokes vectors.

retarder(angle, delay)
    Jones matrix of a wave plate: fast axis angle and delay in degrees (90 = quarter wave).

polariser(angle)
    Jones matrix of a linear polariser at an angle in degrees.

measure(S, noise=0.0, drift=0.0, dark=0.0, rng=None, gain=GAIN, crosstalk=CROSSTALK)
    Six readings (H, V, D, A, R, L) of an imperfect instrument.

    noise random error, drift gain change from sample to sample, dark largest offset; all
    relative to the light power. gain (6) and crosstalk (6 x 6) are the fixed errors.

calibrate(S, readings)
    Matrix (4 x 6) that turns readings into Stokes vectors, from measured known states S.

reconstruct(readings, matrix=None)
    Stokes vectors from readings; without a matrix an ideal instrument is assumed.

classify(S, linear=5.0, circular=40.0, unpolarised=0.3)
    Names 'linear', 'elliptical', 'circular' or 'unpolarised' from Stokes vectors.

    linear, circular: limits of |ellipticity| in degrees; unpolarised: limit of the degree of polarisation.
```

## Checks

`test_tool.py` checks: Angles to Stokes numbers and back, quarter-wave and half-wave plates, Malus' law, and exact recovery after calibration without noise.

## Limits

The gain and leakage values are invented examples. Sign convention: S3 = 2 Im(conj(Ex) Ey); other books use the opposite sign.

## Origin

- Author: G. Alagappan
- Original codes: 2026-01-06 to 2026-09-03
- Rewritten, documented and tested as a stand-alone tool in December 2026.

## Authors and dates

Author: G. Alagappan. Original codes 2026-01-06 to 2026-09-03; rewritten or packaged in December 2026.

## Please cite

No publication of the author on this topic was found. If you use this code, please cite this repository: G. Alagappan, "Polarisation states and polarimeter calibration", with the year and the web address of the repository.

## Licence

No licence has been chosen yet. Please ask the author before you reuse or redistribute this code.
