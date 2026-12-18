"""Compile the C++ model and expose it to the Python driver."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import ctypes as ct
import json
import numpy as np
from scipy.special import roots_legendre
from starts import INPUT, ROOT

SOLAR = np.loadtxt(INPUT / "solar.csv", skiprows=1, delimiter=",")
IRR = json.loads((INPUT / "irradiance.json").read_text())
FIELDS = ("pce SWA AVT OI jph j0 j1sun optical_fraction log_amplitude heat_eV "
          "mean_emission_eV reabs gradient_pp iterations calls stop rescue").split()


def compile_model(folder, signature):
    model = ROOT / "src/model"
    suffix = ".dll" if os.name == "nt" else ".dylib" if sys.platform == "darwin" else ".so"
    lib = folder / ("optimizer-" + signature[:16] + suffix)
    if not lib.exists():
        # Some MinGW installations require an ASCII-only temporary directory.
        base = next((p for p in [tempfile.gettempdir(), r"C:\Temp", os.getenv("PUBLIC")]
                     if p and p.isascii() and Path(p).is_dir()), None)
        flags = ["-static", "-shared"] if os.name == "nt" else ["-fPIC", "-shared"]
        with tempfile.TemporaryDirectory(dir=base) as tmp:
            binary = Path(tmp) / ("optimizer" + suffix)
            subprocess.run([os.getenv("CXX", "g++"), "-std=c++20", "-O3", "-fno-math-errno",
                            "-pipe", *flags, "optimizer.cpp", "-o", str(binary)], cwd=model,
                           env=dict(os.environ, TEMP=tmp, TMP=tmp, TMPDIR=tmp), check=True)
            pending = lib.with_suffix(f".{os.getpid()}.tmp")
            pending.write_bytes(binary.read_bytes())
            pending.replace(lib)
    return lib


# Square-waveguide survival probability from NumericalLSC (de Bruin and van Sark).
def density(u):
    return (
        np.where(
            u <= 1,
            4 - 2 * u,
            2 * u - 4 * np.sqrt(np.maximum(u * u - 1, 0)) / np.maximum(u, 1),
        )
        / np.pi
    )


def kernel(log_z, order):
    """Survival and log derivative, z = optical depth * 4G * k."""
    x, wt = roots_legendre(order)
    x = (x + 1) / 2
    wt = wt / 2
    span = np.sqrt(2) - 1
    u = np.r_[x**3, 1 + span * x**2]
    w = np.r_[3 * x * x * wt, 2 * span * x * wt] * density(u)
    assert abs(w.sum() - 1) < 1e-12
    z = np.exp(log_z)
    a = z[:, None] * u
    f = np.exp(-a)
    s = f @ w
    ds = -(a * f) @ w
    # Above this threshold the omitted piece beyond u=1 is < 1e-30.
    tail = z > 80
    inv = 1 / z[tail]
    s[tail] = (4 * inv - 2 * inv**2) / np.pi
    ds[tail] = (-4 * inv + 4 * inv**2) / np.pi
    return s, ds


def path_table():
    axis = np.linspace(-32, 5, 8193)
    return np.column_stack((axis, *kernel(axis, 96)))


class Solver:
    def __init__(self, folder, signature):
        table = path_table()
        if SOLAR.shape != (416, 5) or table.shape != (8193, 3):
            raise ValueError("Incorrect integration grid")
        self.dll = dll = ct.CDLL(str(compile_model(folder, signature)))
        a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
        dll.initialize.argtypes = [a, a, ct.c_double, ct.c_double]
        dll.initialize.restype = None
        dll.solve.argtypes = [a, a, a, ct.c_void_p, ct.c_int]
        dll.initialize(SOLAR, table, IRR["power_W_m2"], IRR["photons_m2_s"] * 1.602176634e-19)

    def evaluate(self, args, x, limit=0, spectrum=False):
        state = np.array(x, dtype=float, copy=True)
        params = np.ascontiguousarray(args, dtype=float)
        if state.shape != (15,) or params.shape != (6,) or not np.isfinite(state).all():
            raise ValueError("Invalid solver inputs")
        output = np.empty(32)
        spec = np.empty((4, 416)) if spectrum else None
        code = self.dll.solve(params, state, output, None if spec is None else spec.ctypes.data, limit)
        if code or not np.isfinite(output).all() or not np.isfinite(state).all():
            raise ArithmeticError(f"Numerical failure at {params} {x}")
        row = dict(zip(FIELDS, output[:17].tolist()))
        for k in ("iterations", "calls", "stop", "rescue"):
            row[k] = int(row[k])
        row.update(Eg=float(state[-1]), stationary=int(row["pce"] > 1e-10 and row["gradient_pp"] <= 1e-4))
        axis = "AVT" if params[5] else "SWA"
        if abs(row[axis] - params[3]) >= 1e-7 or not 0 <= row["pce"] < 100:
            raise ArithmeticError(f"Endpoint check failed at {params}")
        return row, state, output[17:], spec
