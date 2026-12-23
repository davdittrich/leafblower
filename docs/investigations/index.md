# Investigations

Each page is a dated record. It describes the code of its date, not the present code.

* [Convergence on 20 uniform margins](2026-04-23-kk1204-convergence.md) - Why no method reaches 1e-6 on a million rows with 20 random margins: every row is its own cell.
* [Literature on faster iEPPA](2026-04-24-ieppa-accel-research.md) - Search for ways to speed up iEPPA (now oris) without a change of the method.
* [Target homotopy for newton_kl](2026-05-01-newton-kl-homotopy-result.md) - Moving the targets in steps made the fit about eight times worse, so it was not merged.
* [Levenberg-Marquardt damping for newton_kl](2026-05-01-newton-kl-lm-result.md) - Damping made newton_kl converge, but the error stayed above the limit of 1e-4.
* [Warm start of newton_kl from iEPPA](2026-05-02-newton-kl-ieppa-warmstart-result.md) - A warm start from iEPPA made the fit of newton_kl worse than a cold start.
* [Chambolle-Pock and interior-point trial](2026-05-02-ylsy-cp-ipm-spike-result.md) - Neither method reached an error below 1e-3 on the 20-margin problem.
* [AVX2 code selected at run time](2026-07-04-xc1s16-avx2-multiversioning.md) - Why the drafted way to select AVX2 code per function does not work.
* [Run time of harvest() in R and Python](lrk6-profiling-result.md) - Profile of a 10,000-row run: the solver takes about 91% of the time in R.
