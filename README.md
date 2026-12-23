# leafblower

leafblower calibrates survey weights: it changes the weights of the rows until
the weighted shares of the variables match the targets. `min_weight` and
`max_weight` bound the mean weight of each cell (default) or every weight
(`bounds_mode = "unit"`). R and Python share one C++17 core.

## Methods

Choose one with `method=`.

- `oris` (default): over-relaxed iterative scaling
- `raking`: classical raking
- `sinkhorn`: Sinkhorn scaling with a projection onto the caps
- `greenkhorn`: raking that updates the worst margin first
- `greg`: linear calibration (generalized regression estimator)
- `logit`: bounded calibration with the logit distance
- `newton_kl`: damped Newton method for the raking distance
- `auto`: `oris`, then `newton_kl` when `oris` misses its tolerance; returns the better fit
- `chebyshev`: makes the largest margin error as small as possible

## Install

R:

```r
remotes::install_github("davdittrich/leafblower")
```

Python:

```
pip install leafblower
```

## R example

```r
library(leafblower)

set.seed(1)
data <- data.frame(
  sex = sample(c("f", "m"), 1000, replace = TRUE, prob = c(0.6, 0.4)),
  age = sample(c("young", "old"), 1000, replace = TRUE, prob = c(0.3, 0.7))
)
target <- list(sex = c(f = 0.5, m = 0.5), age = c(young = 0.4, old = 0.6))

result <- harvest(data, target)
head(result$weights)
attr(result, "result")$status  # 0 means converged
```

## Python example

```python
import numpy as np
import pandas as pd
from leafblower import harvest

rng = np.random.default_rng(1)
data = pd.DataFrame({
    "sex": rng.choice(["f", "m"], 1000, p=[0.6, 0.4]),
    "age": rng.choice(["young", "old"], 1000, p=[0.3, 0.7]),
})
targets = {"sex": {"f": 0.5, "m": 0.5}, "age": {"young": 0.4, "old": 0.6}}

result = harvest(data, targets)
print(result["weights"].head())
print(result.attrs["result"]["status"])  # 0 means converged
```

## Speed

Measured on `medium_100k_5margins` (100,000 rows, 5 margins),
`leafblower_oris` takes 0.0066 s with a max margin error of 6.7e-12 and
`n_eff` 67,478.2. See
[performance](https://github.com/davdittrich/leafblower/blob/master/docs/performance.md)
for the method, the machine and the command that repeats it.

## Threads

`leafblower` starts no threads. The methods `greg`, `logit`, `newton_kl` and `chebyshev` and the function
`design_effect` call BLAS and LAPACK, and some BLAS libraries (OpenBLAS, MKL) use every core by default. A few threads
can help with hundreds of categories. Many threads can make a run slower, as the matrices are small.

* One run on a computer with many cores: compare the time with a limit of 1 and of 4 threads. Set
  `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` before you start R or Python.
* Many runs, such as bootstrap weights: start one process per core, each with a limit of 1 thread.

## Documentation

[One page for each method](https://github.com/davdittrich/leafblower/tree/master/docs/methods). The
[index](https://github.com/davdittrich/leafblower/blob/master/docs/index.md) lists all documents.
