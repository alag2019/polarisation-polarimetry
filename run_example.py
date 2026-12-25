"""How much does calibration improve an imperfect polarimeter?"""
import numpy as np
from polarimetry import calibrate, classify, ellipse, measure, reconstruct, stokes

rng = np.random.default_rng(27)


def random_states(n):
    """Equal numbers of linear, elliptical and circular states with 0.7-1.3 units of power."""
    e = np.concatenate([rng.uniform(-2, 2, n), rng.choice([-1, 1], n) * rng.uniform(10, 35, n), rng.choice([-1, 1], n) * rng.uniform(42, 45, n)])
    return stokes(rng.uniform(-90, 90, 3 * n), e, rng.uniform(0.7, 1.3, 3 * n)), np.repeat(["linear", "elliptical", "circular"], n)


levels, err, acc = (0.0, 0.005, 0.015, 0.04), {}, {}
Sc, _ = random_states(60)
S, names = random_states(1000)
for q in levels:
    M = calibrate(Sc, measure(Sc, q, 0.008, 0.012, rng))
    I = measure(S, q, 0.008, 0.012, rng)
    for lab, X in (("ideal formulas", reconstruct(I)), ("calibrated", reconstruct(I, M))):
        err.setdefault(lab, []).append(np.sqrt(np.mean((X[:, 1:] / X[:, :1] - S[:, 1:] / S[:, :1])**2)))
        acc.setdefault(lab, []).append(np.mean(classify(X) == names))
print("noise     " + "".join(f"{100*q:8.1f} %" for q in levels))
for lab in err:
    print(f"{lab:15s} error of s1..s3 " + " ".join(f"{v:.3f}" for v in err[lab]) + "   correct class " + " ".join(f"{100*v:.0f}%" for v in acc[lab]))
try:
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    t = np.radians(np.linspace(0, 360, 200)); a = np.radians(30)
    for e, c in ((0, "tab:blue"), (20, "tab:orange"), (45, "tab:green")):
        u, v = np.cos(np.radians(e)) * np.cos(t), np.sin(np.radians(e)) * np.sin(t); ax[0].plot(u * np.cos(a) - v * np.sin(a), u * np.sin(a) + v * np.cos(a), color=c, label=f"ellipticity {e} deg")
    ax[0].set_aspect("equal"); ax[0].legend(fontsize=7); ax[0].set(title="polarisation ellipses, azimuth 30 deg", xlabel="$E_x$", ylabel="$E_y$")
    true = ellipse(S)[1]
    for lab, X in (("ideal formulas", reconstruct(I)), ("calibrated", reconstruct(I, M))):
        ax[1].plot(true, ellipse(X)[1], ".", ms=2, label=lab); ax[2].plot([100 * q for q in levels], [100 * v for v in acc[lab]], "o-", label=lab)
    ax[1].plot([-45, 45], [-45, 45], "k--", lw=1); ax[1].set(xlabel="true ellipticity (deg)", ylabel="measured (deg)", title="4 % noise"); ax[1].legend(fontsize=7)
    ax[2].set(xlabel="noise (%)", ylabel="correct class (%)", ylim=(0, 102)); ax[2].legend(fontsize=7); fig.tight_layout(); fig.savefig("example.png", dpi=130)
except ImportError:
    print("matplotlib not installed: no figure")
