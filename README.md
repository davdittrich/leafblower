# leafblower

High-performance bounded survey-weight calibration: multiple solvers
(`oris`, raking, Sinkhorn, Greenkhorn, GREG, logit, Newton-KL)
sharing one C++17 core between R and Python, with `min_weight`/`max_weight`
bounds on the mean weight of each cell (default) or on every weight
(`bounds_mode = "unit"`).

On 100,000 observations across 5 margins, `oris` calibrates in
**0.0246s** wall time at **max margin error 7.59e-11**, honouring the `[0,3]`
weight bound and retaining **67,478.2** effective observations — see
[docs/performance.md](docs/performance.md) for the full methodology, machine
provenance, and one-command reproduction.
