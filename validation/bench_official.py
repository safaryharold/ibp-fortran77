"""Time the official IBP Python code (ibpmodel 2.0.2, classic mode) for
comparison with ibp_bench.f.

Two cases are timed:
  vectorised : one call of ibpcalc.compute_probability_exp on N inputs
               held in NumPy arrays (the fastest way to use the package);
  per point  : one call per input, as a host model that works point by
               point (such as IRI) would call it.

Requires numpy, scipy, cdflib and ibpmodel==2.0.2. ibpmodel 2.0 imports
PyTorch and pandas at load time for its optional neural-network mode,
which is not used here; if they are not installed, empty placeholder
modules are inserted so the classic model can be loaded.

Run:  python bench_official.py [N_vectorised] [N_per_point]
"""
import sys
import time
import types

import numpy as np


def _placeholder(name):
    mod = types.ModuleType(name)

    class _Any:  # stands in for any class the package subclasses or checks
        def __init__(self, *a, **k):
            pass

    def _getattr(attr):
        if attr.startswith("__"):
            raise AttributeError(attr)
        return _Any

    mod.__getattr__ = _getattr
    return mod


for _name in ("torch", "torch.nn", "pandas"):
    try:
        __import__(_name)
    except ImportError:
        sys.modules[_name] = _placeholder(_name)
if "torch.nn" in sys.modules and "torch" in sys.modules:
    sys.modules["torch"].nn = sys.modules["torch.nn"]

from ibpmodel import ibpcalc  # noqa: E402


def main():
    nvec = int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
    npt = int(sys.argv[2]) if len(sys.argv) > 2 else 20_000
    data = ibpcalc.read_model_file()
    rng = np.random.default_rng(1)

    def inputs(n):
        return (rng.integers(1, 366, n), np.zeros(n, dtype=int),
                rng.integers(-180, 180, n).astype(float),
                rng.uniform(18, 30, n) % 24, rng.uniform(80, 200, n))

    doy, mon, lon, lt, f107 = inputs(nvec)
    ibpcalc.compute_probability_exp(doy[:1000], mon[:1000], lon[:1000],
                                    lt[:1000], f107[:1000], data)  # warm-up
    t0 = time.perf_counter()
    ibpcalc.compute_probability_exp(doy, mon, lon, lt, f107, data)
    tv = time.perf_counter() - t0

    doy, mon, lon, lt, f107 = inputs(npt)
    t0 = time.perf_counter()
    for i in range(npt):
        ibpcalc.compute_probability_exp(int(doy[i]), 0, float(lon[i]),
                                        float(lt[i]), float(f107[i]), data)
    tp = time.perf_counter() - t0

    print(f"vectorised : {nvec} inputs  {tv:.3f} s  {1e6 * tv / nvec:.3f} us/input  "
          f"{nvec / tv:,.0f} inputs/s")
    print(f"per point  : {npt} calls   {tp:.3f} s  {1e6 * tp / npt:.1f} us/call  "
          f"{npt / tp:,.0f} calls/s")


if __name__ == "__main__":
    main()
