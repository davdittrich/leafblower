# Overview

* [Method overview](00-overview.md) - What the eight calibration methods share, how they differ, and which one to choose.

# Methods

* [oris](oris.md) - Over-relaxed iterative scaling, the default method: raking on log factors with a guarded longer step.
* [raking](raking.md) - Classical raking that trims the weights inside each margin step.
* [sinkhorn](sinkhorn.md) - Sinkhorn scaling with a Dykstra projection onto the weight bounds.
* [greenkhorn](greenkhorn.md) - Raking that always updates the margin with the largest error.
* [chebyshev](chebyshev.md) - Interior-point method that makes the largest margin error as small as possible.
* [greg](greg.md) - Linear calibration (generalized regression estimator) with weight bounds.
* [logit](logit.md) - Newton calibration with a logistic link that keeps every cell inside its bounds.
* [newton_kl](newton_kl.md) - Damped Newton method on the dual of the bounded raking problem.

# Sources

* [references.bib](references.bib) - BibTeX entries of the works that the method pages cite
