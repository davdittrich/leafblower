"""A run can be stopped: a signal handler that raises ends it. Mirror of tests/testthat/test-interrupt.R."""
import signal
import time

import numpy as np
import pandas as pd
import pytest

from leafblower import harvest

pytestmark = [pytest.mark.skipif(not hasattr(signal, "setitimer"), reason="no interval timer"),
              pytest.mark.filterwarnings("ignore")]


def _slow(method, budget, **kw):
    # The targets need a share of 1e-6 in two cells of design share 1e-8: each sweep gains about 1e-6 of the way.
    d = pd.DataFrame([(a, b, f"z{z}") for z in range(20) for b in "st" for a in "xy"], columns=list("abz"))
    tg = {"a": {"x": .5, "y": .5}, "b": {"s": .5 + 1e-6, "t": .5 - 1e-6}, "z": {f"z{z}": .05 for z in range(20)}}
    return harvest(d, tg, method=method, design_weights=np.where((d.a == "x") == (d.b == "s"), 1, 1e-8),
                   max_weight=np.inf, max_iterations=budget, convergence={"metric": "max_err", "absolute": 1e-14},
                   attach_weights=False, **kw)["weights"]


@pytest.mark.parametrize("error", [KeyboardInterrupt, TimeoutError])
@pytest.mark.parametrize("method, kw", [("raking", {"accelerate": False}), ("sinkhorn", {}), ("greenkhorn", {}),
                                        ("raking", {"accelerate": False, "verbose": 2})])
def test_a_signal_stops_a_run_and_the_next_run_works(method, kw, error, capsys):
    def stop(*_):
        raise error("stop")

    before = signal.signal(signal.SIGALRM, stop)
    signal.setitimer(signal.ITIMER_REAL, .3)
    start = time.monotonic()
    try:
        with pytest.raises(error, match="stop"):
            _slow(method, 20_000_000, **kw)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, before)
    assert time.monotonic() - start < 2
    assert _slow(method, 5).sum() == pytest.approx(80)


def test_an_exception_during_the_print_of_a_line_stops_the_run(monkeypatch):
    # As if a signal handler had raised it: the handler can run while print does.
    def stop(_):
        raise TimeoutError("stop")

    monkeypatch.setattr("leafblower._harvest.print", stop, raising=False)
    with pytest.raises(TimeoutError, match="stop"):
        _slow("raking", 5, accelerate=False, verbose=2)
