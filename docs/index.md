---
okf_version: "0.3"
title: leafblower documentation
description: How the calibration methods of leafblower work, how fast and exact they are, and what past investigations found. Use it to choose a method or to change a solver.
license: MIT
---

# Current documents

* [Methods](methods/) - one page for each calibration method, with an overview
* [Performance](performance.md) - Measured run time and accuracy of every method beside its closest competitor, and the command that repeats it.

# Records

* [Investigations](investigations/) - dated results of trials and profiles
* [Benchmark study](benchmark/) - design of the comparison with other packages
* [Algorithms for bounded raking](raking.md) - Literature report on bounded raking and optimal transport. It recommends L-BFGS-B, a method that leafblower does not have.
* [Assessment of the iEPPA solver](ieppa_assessmen.md) - How the solver now named oris differed from standard raking when it was still named iEPPA. Replaced by [oris](methods/oris.md).
