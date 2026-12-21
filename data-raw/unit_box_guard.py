"""Generates python/leafblower/test_data/unit_box_guard_af49888.npz (leafblower-1yck).

Run it with the Python of an UNCHANGED af49888 build, never with the fix:
    <af49888 venv>/bin/python -I data-raw/unit_box_guard.py [out.npz]
The case list and the runner are guard_cases()/guard_run() of the test file; the file
is loaded by path so that the baseline package supplies `leafblower`.
"""
import importlib.util
import os
import sys

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
test_file = os.path.join(here, "..", "python", "leafblower", "test_returned_residual_per_solver.py")
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    here, "..", "python", "leafblower", "test_data", "unit_box_guard_af49888.npz")

spec = importlib.util.spec_from_file_location("guard_tests", test_file)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

arrays = {}
for nm, cs in mod.guard_cases().items():
    for m in cs["methods"]:
        got = mod.guard_run(cs, m)
        for field, val in got.items():
            arrays[f"{nm}#{m}#{field}"] = np.asarray(val)
os.makedirs(os.path.dirname(out), exist_ok=True)
np.savez(out, **arrays)
print("wrote", out, "with", len(arrays), "arrays")
