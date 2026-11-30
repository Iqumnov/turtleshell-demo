"""Comprehensive verification tests for TurtleShell Contour 3 artifact."""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from turtleshell_contour3 import (
    ETA,
    N_DOT,
    N_STAR,
    TAU_B_EXACT,
    generate_figure6,
    generate_figure7,
    main,
    n_bar,
    numerical_verification,
    qutip_cooling_curve,
    tau_buffer,
)


def _solve_lindblad_exact_scipy(
    n_0: int,
    times: np.ndarray[Any, Any],
    eta: float = ETA,
    n_dot: float = N_DOT,
    dim: int = 45,
) -> np.ndarray[Any, Any]:
    """Independent finite-Fock-space Lindblad superoperator solver via sparse expm_multiply."""
    sparse = pytest.importorskip("scipy.sparse")
    from scipy.sparse.linalg import expm_multiply

    a = np.diag(np.sqrt(np.arange(1, dim, dtype=float)), 1)
    ad = a.T
    n_op = ad @ a
    eye = np.eye(dim)
    c_ops = [math.sqrt(eta) * a, math.sqrt(n_dot) * a, math.sqrt(n_dot) * ad]
    superop = np.zeros((dim * dim, dim * dim), dtype=float)
    for L in c_ops:
        ldl = L.T @ L
        superop += np.kron(L, L) - 0.5 * (np.kron(eye, ldl) + np.kron(ldl.T, eye))

    rho0 = np.zeros((dim, dim), dtype=float)
    rho0[n_0, n_0] = 1.0
    vec0 = rho0.reshape(-1, order="F")

    t0 = float(times[0])
    t1 = float(times[-1])
    states = expm_multiply(sparse.csc_matrix(superop), vec0, start=t0, stop=t1, num=len(times))
    out = np.empty(len(times), dtype=float)
    for idx, vec_t in enumerate(states):
        rho_t = vec_t.reshape((dim, dim), order="F")
        out[idx] = float(np.trace(n_op @ rho_t))
    return out


def test_tau_buffer_typical_exact_constant() -> None:
    val = tau_buffer(100.0)
    assert math.isclose(val, TAU_B_EXACT, rel_tol=0.0, abs_tol=1e-12)
    assert math.isclose(val, 0.69067547786, rel_tol=0.0, abs_tol=1e-10)
    assert math.isclose(tau_buffer(10.0), 0.1 * math.log(99.0), rel_tol=0.0, abs_tol=1e-12)
    assert math.isclose(tau_buffer(1000.0), 0.1 * math.log(9999.0), rel_tol=0.0, abs_tol=1e-12)


def test_tau_buffer_monotonic_and_already_below_threshold() -> None:
    assert tau_buffer(10.0) < tau_buffer(100.0) < tau_buffer(1000.0)
    assert tau_buffer(N_STAR) == 0.0
    assert tau_buffer(0.05) == 0.0
    assert tau_buffer(0.0) == 0.0


def test_threshold_reached_across_parameter_grid() -> None:
    for n_0 in (1, 10, 100, 1000):
        for eta, n_dot, n_star in ((10.0, 1.0, 0.2), (12.0, 0.05, 0.1), (8.0, 0.5, 0.25)):
            t_b = tau_buffer(float(n_0), eta=eta, n_dot=n_dot, n_star=n_star)
            n_end = n_bar(t_b, float(n_0), eta=eta, n_dot=n_dot)
            assert math.isclose(n_end, n_star, rel_tol=0.0, abs_tol=1e-11)


def test_n_bar_vector_and_boundary_behavior() -> None:
    taus = np.array([0.0, TAU_B_EXACT, 10.0], dtype=float)
    vals = n_bar(taus, 100.0)
    assert isinstance(vals, np.ndarray)
    assert math.isclose(float(vals[0]), 100.0, abs_tol=1e-12)
    assert math.isclose(float(vals[1]), N_STAR, abs_tol=1e-9)
    assert math.isclose(float(vals[2]), N_DOT / ETA, abs_tol=1e-9)


def test_invalid_physical_inputs_raise() -> None:
    with pytest.raises(ValueError, match="strictly exceed"):
        tau_buffer(100.0, n_dot=2.0)  # n_inf = 0.2 == n* -> unreachable
    with pytest.raises(ValueError, match="strictly exceed"):
        tau_buffer(100.0, n_dot=3.0)  # n_inf = 0.3 > n* -> unreachable
    with pytest.raises(ValueError):
        tau_buffer(100.0, eta=0.0)
    with pytest.raises(ValueError):
        tau_buffer(100.0, n_dot=-0.1)
    with pytest.raises(ValueError):
        tau_buffer(-1.0)
    with pytest.raises(ValueError):
        tau_buffer(float("nan"))
    with pytest.raises(ValueError):
        tau_buffer(100.0, eta=float("inf"))
    with pytest.raises(ValueError):
        n_bar(-0.01, 10.0)
    with pytest.raises(ValueError):
        n_bar(float("nan"), 10.0)


def test_exact_lindblad_superoperator_matches_analytical_ode() -> None:
    """Verify Eq. (2) symmetric heating Lindblad master equation matches Eq. (5) to ~1e-8."""
    times = np.linspace(0.0, 1.0, 15)
    n_lindblad = _solve_lindblad_exact_scipy(n_0=10, times=times, eta=10.0, n_dot=1.0, dim=45)
    n_analytical = n_bar(times, 10.0, eta=10.0, n_dot=1.0)
    max_err = float(np.max(np.abs(n_lindblad - n_analytical)))
    assert max_err < 1e-8


def test_qutip_interface_or_clean_fallback() -> None:
    for n_0, tau_max in ((10, 0.6), (100, 1.0)):
        t_q, n_q = qutip_cooling_curve(n_0, tau_max=tau_max)
        if t_q is None:
            assert n_q is None
            return
        assert n_q is not None
        assert len(t_q) == len(n_q) == 200
        assert float(np.max(np.abs(n_q - n_bar(t_q, float(n_0))))) < 1e-6


def test_csv_generation_and_bit_for_bit_determinism(tmp_path: Path) -> None:
    out1 = tmp_path / "run1"
    out2 = tmp_path / "run2"

    assert main(["--output-dir", str(out1), "--skip-plots", "--no-qutip"]) == 0
    generate_figure6(output_dir=out2, skip_plots=True)
    generate_figure7(output_dir=out2, skip_plots=True, use_qutip=False)
    numerical_verification(None)

    expected_csvs = (
        "figure6_data_n10.csv",
        "figure6_data_n100.csv",
        "figure6_data_n1000.csv",
        "figure7_data.csv",
    )
    for fname in expected_csvs:
        p1, p2 = out1 / fname, out2 / fname
        assert p1.exists() and p1.stat().st_size > 500
        assert p1.read_bytes() == p2.read_bytes()

    with (out1 / "figure7_data.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 1000
    assert abs(float(rows[0]["n100"]) - 99.0059) < 0.05
