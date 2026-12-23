"""Ensure the installed wheel's leafblower package is found, not the local
source tree which lacks the compiled _leafblower extension."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import sys
import pathlib

_here = str(pathlib.Path(__file__).parent)
if _here in sys.path:
    sys.path.remove(_here)

import shutil
import subprocess

import pytest


@pytest.fixture(scope="session")
def current_r_package():
    """The parity tests compare with the installed R package. An older one gives wrong numbers, so stop here."""
    if shutil.which("Rscript") is None:
        return  # each test has its own rule for a missing R
    found = subprocess.run(
        ["Rscript", "-e",
         'cat("\\nPKG", as.numeric(file.mtime(system.file("Meta", "package.rds", package = "leafblower"))), '
         'find.package("leafblower", quiet = TRUE))'],
        capture_output=True, text=True, timeout=60,
    ).stdout.rpartition("PKG ")[2].split(maxsplit=1)
    if len(found) < 2:
        return  # not installed
    root = pathlib.Path(__file__).resolve().parents[1]
    source = [root / "DESCRIPTION", root / "NAMESPACE", *root.glob("R/*.R"), *root.glob("src/*.[ch]pp"), root / "src/leafblower.h"]
    newest = max(source, key=lambda p: p.stat().st_mtime)
    if newest.stat().st_mtime > float(found[0]):
        pytest.fail(f"The R package in {found[1]} is older than {newest.relative_to(root)}. "
                    "Run R CMD INSTALL --preclean . or set R_LIBS to a current build.", pytrace=False)
