"""Compare the real MoonBit executable to independent numerical libraries.
Run: python scripts/verify_numerics.py --target wasm-gc
Requires pinned scripts/requirements-oracle.txt. No generated expected arrays.
"""
import argparse
import json
import subprocess
import sys
from pathlib import Path
import numpy as np
import scipy
from scipy.signal import savgol_filter
import pybaselines
from pybaselines import Baseline

parser = argparse.ArgumentParser()
parser.add_argument("--target", default="wasm-gc", choices=["wasm-gc", "wasm", "js", "native"])
args = parser.parse_args()
root = Path(__file__).resolve().parents[1]
process = subprocess.run(["moon", "run", "examples/oracle", "--target", args.target], cwd=root, text=True, encoding="utf-8", capture_output=True)
if process.returncode:
    print(process.stderr)
    sys.exit(process.returncode)
payload = json.loads(process.stdout.strip().splitlines()[-1])


def checked(key, expected):
    actual = np.asarray(payload[key])
    if actual.shape != np.shape(expected) or actual.dtype.kind not in "iuf":
        raise AssertionError(f"{key}: expected numeric shape {np.shape(expected)}, got {actual.shape} {actual.dtype}")
    if not np.isfinite(actual).all() or not np.isfinite(expected).all():
        raise AssertionError(f"{key}: non-finite data")
    return actual


# Rebuild the fixture independently. Do not let a truncated, broadcast or
# corrupted export silently redefine both sides of the comparison.
x0 = np.arange(81) / 4.0
y0 = 5.0 + 0.1*x0 + 0.02*x0**2 + 9.0*np.exp(-((x0-10.0)/0.7)**2) + 0.07*np.sin(7.0*x0)
ref0 = 1.0 + np.sin(x0 / 3.0)
for name, fixture in [("x", x0), ("y", y0), ("weights", 0.3 + np.arange(81) % 7 / 5.0),
                      ("reference", ref0), ("sample", 1.8*ref0 + 0.7)]:
    np.testing.assert_allclose(checked(name, fixture), fixture, atol=1e-14, rtol=1e-14, equal_nan=False, err_msg=name)
x, y, w = (np.asarray(payload[key], dtype=float) for key in ("x", "y", "weights"))
measurements = {}

def compare(key, expected, atol, rtol=1e-9, selected=slice(None)):
    actual = np.atleast_1d(checked(key, expected))[selected]
    expected = np.atleast_1d(expected)[selected]
    error = float(np.max(np.abs(actual - expected)))
    measurements[key] = {"maximum_absolute_error": error, "absolute_tolerance": atol, "relative_tolerance": rtol}
    np.testing.assert_allclose(actual, expected, atol=atol, rtol=rtol, equal_nan=False, err_msg=key)

# Dense general-purpose solve, independent of pentadiagonal factorization.
difference = np.diff(np.eye(len(y)), n=2, axis=0)
reference = np.linalg.solve(np.diag(w) + 37.0 * difference.T @ difference, w * y)
compare("whittaker", reference, 1e-10)
fit = Baseline(x_data=x)
baseline, _ = fit.asls(y, lam=1000.0, p=0.01, max_iter=99, tol=0.001, diff_order=2)
compare("asls", baseline, 2e-8)
baseline, _ = fit.arpls(y, lam=1000.0, max_iter=99, tol=0.001, diff_order=2)
# MoonBit clamps logistic weights to 1e-8 for the positive-definite solver.
# pybaselines does not use this floor, so the methods are intentionally close
# rather than identical. This fixture allows 2e-7 absolute intensity units.
compare("arpls", baseline, 2e-7)
# Edge padding differs intentionally: compare an interior that cannot depend
# on the sum of five radii (15) around either edge.
baseline, _ = fit.snip(y, max_half_window=5, decreasing=False, smooth_half_window=None)
compare("snip", baseline, 1e-12, selected=slice(16, -16))
compare("sg_derivative", savgol_filter(y, 9, 3, deriv=1, delta=0.25, mode="interp"), 2e-11)
polynomial = np.polynomial.Polynomial.fit(x, y, 3)
compare("polynomial", polynomial(x), 2e-11)
compare("snv", (y - np.mean(y)) / np.std(y, ddof=1), 1e-12)
ref = np.asarray(payload["reference"])
sample = np.asarray(payload["sample"])
intercept, slope = np.linalg.lstsq(np.column_stack([np.ones(len(ref)), ref]), sample, rcond=None)[0]
compare("msc", (sample - intercept) / slope, 1e-12)
compare("msc_intercept", intercept, 1e-12)
compare("msc_slope", slope, 1e-12)
print(json.dumps({"target": args.target, "numpy": np.__version__, "scipy": scipy.__version__, "pybaselines": pybaselines.__version__, "checks": measurements}, indent=2))
