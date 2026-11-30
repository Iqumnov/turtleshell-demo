"""
TurtleShell — Contour 3 Numerical Verification (Paper #1 artifact, Figs. 6-7)
=============================================================================

Two-method verification of the temporal laser-cooling buffer model for trapped-ion
multi-tenant isolation:

  Method A (Analytical): Eq. (5) and Eq. (6) of the paper.
  Method B (Numerical):  Independent bosonic Lindblad master equation solver (QuTiP)
                         with collapse operators from Eq. (2):
                           L_1 = sqrt(eta) * a         (Doppler laser cooling)
                           L_2 = sqrt(n_dot) * a       (anomalous heating absorption)
                           L_3 = sqrt(n_dot) * a^dag   (anomalous heating emission)
                         The symmetric heating pair (L_2, L_3) enforces constant
                         background heating dn/dt = +n_dot independent of phonon state,
                         yielding exact analytical parity dn/dt = -eta*n + n_dot.

If QuTiP is not installed, Method B is cleanly skipped and labeled in console
output and plots.

Default parameters (Table 2): eta = 10.0 1/s, n_dot = 1.0 phonon/s, n* = 0.2.

Usage:
  python turtleshell_contour3.py [--output-dir DIR] [--skip-plots] [--no-qutip]
                                 [--initial-state {fock,thermal}]

Outputs:
  contour3_buffer_duration.png   (Fig. 6: tau_b(n_dot) asymptote plot)
  figure6_data_n10.csv           (Fig. 6 reproducibility CSV for n_0 = 10)
  figure6_data_n100.csv          (Fig. 6 reproducibility CSV for n_0 = 100)
  figure6_data_n1000.csv         (Fig. 6 reproducibility CSV for n_0 = 1000)
  contour3_buffer_dynamics.png   (Fig. 7: analytical + QuTiP dynamics plot)
  figure7_data.csv               (Fig. 7 analytical curves)
  figure7_qutip.csv              (Fig. 7 QuTiP curve, emitted when QuTiP is available)

Determinism: zero random number generation; bit-for-bit reproducible outputs.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Literal, overload

import numpy as np
import numpy.typing as npt

# ── Physical parameters (Paper Table 2) ───────────────────────────────────────
ETA: float = 10.0     # Laser cooling rate eta (1/s)
N_DOT: float = 1.0    # Anomalous motional heating rate n_dot (phonons/s)
N_STAR: float = 0.2   # Target safe residual phonon threshold n*
TAU_B_EXACT: float = 0.1 * math.log(999.0)  # Exact analytical tau_b(100) = 0.6906754779 s

N0_SWEEP: tuple[int, ...] = (10, 100, 1000)
ArrayOrFloat = npt.NDArray[np.float64] | float


def _validate_rates(eta: float, n_dot: float) -> float:
    """Validate physical cooling/heating rates and return steady-state floor n_inf."""
    if not math.isfinite(eta) or eta <= 0.0:
        raise ValueError(f"Cooling rate eta must be finite and positive, got {eta!r}")
    if not math.isfinite(n_dot) or n_dot < 0.0:
        raise ValueError(f"Heating rate n_dot must be finite and non-negative, got {n_dot!r}")
    return n_dot / eta


# ── Method A: Analytical solution ─────────────────────────────────────────────
@overload
def n_bar(
    tau: float,
    n_0: float,
    eta: float = ETA,
    n_dot: float = N_DOT,
) -> float: ...


@overload
def n_bar(
    tau: npt.NDArray[np.float64],
    n_0: float,
    eta: float = ETA,
    n_dot: float = N_DOT,
) -> npt.NDArray[np.float64]: ...


def n_bar(
    tau: ArrayOrFloat,
    n_0: float,
    eta: float = ETA,
    n_dot: float = N_DOT,
) -> ArrayOrFloat:
    """Eq. (5): mean phonon occupancy after cooling buffer duration tau."""
    n_inf = _validate_rates(eta, n_dot)
    if not math.isfinite(n_0) or n_0 < 0.0:
        raise ValueError(f"Initial mean phonon number n_0 must be finite and >= 0, got {n_0!r}")
    tau_arr = np.asarray(tau, dtype=float)
    if not np.all(np.isfinite(tau_arr)) or np.any(tau_arr < 0.0):
        raise ValueError("Cooling duration tau must be finite and non-negative")
    res = n_inf + (n_0 - n_inf) * np.exp(-eta * tau_arr)
    if np.ndim(tau) == 0:
        return float(res)
    return res


def tau_buffer(
    n_0: float,
    eta: float = ETA,
    n_dot: float = N_DOT,
    n_star: float = N_STAR,
) -> float:
    """Eq. (6): required cooling buffer duration tau_b to reach threshold n*.

    Returns 0.0 if the mode is already at or below threshold (n_0 <= n*).
    Raises ValueError if n* <= n_dot / eta (physically unreachable threshold).
    """
    n_inf = _validate_rates(eta, n_dot)
    if not math.isfinite(n_0) or n_0 < 0.0:
        raise ValueError(f"Initial mean phonon number n_0 must be finite and >= 0, got {n_0!r}")
    if not math.isfinite(n_star) or n_star <= n_inf:
        raise ValueError(f"Target n*={n_star} must strictly exceed n_inf={n_inf:.4f}")
    if n_0 <= n_star:
        return 0.0
    return float((1.0 / eta) * math.log((n_0 - n_inf) / (n_star - n_inf)))


# ── Method B: Independent Lindblad master-equation simulation (QuTiP) ─────────
def qutip_cooling_curve(
    n_0: float,
    tau_max: float = 1.0,
    N: int | None = None,
    eta: float = ETA,
    n_dot: float = N_DOT,
    steps: int = 200,
    initial_state: Literal["fock", "thermal"] = "fock",
) -> tuple[npt.NDArray[np.float64] | None, npt.NDArray[np.float64] | None]:
    """Solve the bosonic Lindblad master equation with QuTiP:

        d rho / dt = sum_k (L_k rho L_k^dag - 0.5 {L_k^dag L_k, rho})

    Collapse operators (Paper Eq. 2):
        L_1 = sqrt(eta) * a
        L_2 = sqrt(n_dot) * a
        L_3 = sqrt(n_dot) * a^dag

    Returns (times, n(t)), or (None, None) when QuTiP is not installed.
    """
    _validate_rates(eta, n_dot)
    if not math.isfinite(n_0) or n_0 < 0.0:
        raise ValueError(f"Initial phonon count n_0 must be finite and >= 0, got {n_0!r}")
    if not math.isfinite(tau_max) or tau_max <= 0.0:
        raise ValueError(f"tau_max must be finite and positive, got {tau_max!r}")
    if steps < 2:
        raise ValueError(f"steps must be >= 2, got {steps!r}")

    try:
        import qutip as qt
    except ImportError:
        return None, None

    if initial_state == "fock":
        n_fock = int(round(n_0))
        if not math.isclose(n_0, n_fock, rel_tol=0.0, abs_tol=1e-9):
            raise ValueError("Fock initial_state requires integer n_0")
        dim = max(N or 0, n_fock + 150, 250)
        rho0 = qt.ket2dm(qt.basis(dim, n_fock))
    elif initial_state == "thermal":
        # Thermal tail error scales ~ N * exp(-N / n_0); >= 25*n_0 keeps tail < 1e-7.
        dim = max(N or 0, int(math.ceil(25.0 * n_0)) + 60, 300)
        rho0 = qt.thermal_dm(dim, n_0) if n_0 > 0 else qt.ket2dm(qt.basis(dim, 0))
    else:
        raise ValueError(f"Unsupported initial_state: {initial_state!r}")

    a = qt.destroy(dim)
    num_op = a.dag() * a
    H = 0.0 * num_op  # Rotating frame of the trap secular frequency
    c_ops = [math.sqrt(eta) * a, math.sqrt(n_dot) * a, math.sqrt(n_dot) * a.dag()]
    times = np.linspace(0.0, tau_max, steps)
    qt_major = int(str(getattr(qt, "__version__", "5")).split(".", maxsplit=1)[0])
    # Scale tolerances tightly (atol=1e-12, rtol=1e-11) so n_0=100 expectation error stays ~1e-9 << 1e-6.
    solver_opts = (
        {"atol": 1e-12, "rtol": 1e-11, "nsteps": 10000}
        if qt_major >= 5
        else qt.Options(atol=1e-12, rtol=1e-11, nsteps=10000)
    )
    # Use keyword e_ops/c_ops for strict compatibility across QuTiP 4.x and QuTiP 5.x.
    res = qt.mesolve(H, rho0, times, c_ops=c_ops, e_ops=[num_op], options=solver_opts)
    return times, np.asarray(res.expect[0], dtype=float)


def _get_pyplot():
    """Import matplotlib in headless Agg mode on demand."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = "DejaVu Sans"
    plt.rcParams["axes.unicode_minus"] = False
    return plt


# ── Figure 6: Buffer duration vs heating rate ─────────────────────────────────
def generate_figure6(output_dir: Path = Path("."), skip_plots: bool = False) -> None:
    """Export Fig. 6 CSV datasets and PNG plot of tau_b(n_dot)."""
    output_dir.mkdir(parents=True, exist_ok=True)
    n_dot_range = np.logspace(-2, 1, 200)

    series_specs = [(10, "-", 0.8), (100, "-", 2.0), (1000, "--", 1.4)]
    curves: dict[int, npt.NDArray[np.float64]] = {}
    for n_0, _, _ in series_specs:
        tau_vals = np.array(
            [tau_buffer(n_0, n_dot=float(nd)) if nd < N_STAR * ETA else np.nan for nd in n_dot_range],
            dtype=float,
        )
        curves[n_0] = tau_vals
        valid_mask = np.isfinite(tau_vals)
        np.savetxt(
            output_dir / f"figure6_data_n{n_0}.csv",
            np.column_stack([n_dot_range[valid_mask], tau_vals[valid_mask]]),
            header="n_dot_per_s,tau_b_s",
            comments="",
            delimiter=",",
        )

    if skip_plots:
        print("✓ CSV данные для Рисунка 6 сохранены: figure6_data_n{10,100,1000}.csv")
        return

    plt = _get_pyplot()
    fig, ax = plt.subplots(figsize=(10, 6), constrained_layout=True)

    for n_0, ls, lw in series_specs:
        ax.plot(n_dot_range, curves[n_0], color="black", ls=ls, lw=lw, label=rf"$\bar{{n}}_0 = {n_0}$")

    ax.axvline(
        x=N_STAR * ETA,
        color="gray",
        ls="--",
        lw=0.9,
        label=r"$\dot{n} = n^*\eta = 2$ с$^{-1}$ (предел достижимости)",
    )
    ax.axhline(
        y=tau_buffer(100),
        color="black",
        ls=":",
        lw=1.2,
        label=rf"$\tau_\mathrm{{б}} = {TAU_B_EXACT:.4f}$ с (типовые параметры)",
    )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Скорость нагрева $\dot{n}$ (фонон/с)", fontsize=12)
    ax.set_ylabel(r"Длительность буфера $\tau_\mathrm{б}$ (с)", fontsize=12)
    ax.set_title(
        "Рисунок 6: длительность буфера как функция скорости нагрева\n"
        r"(параметры: $\eta = 10$ с$^{-1}$, $n^* = 0.2$)",
        fontsize=13,
    )
    ax.legend(fontsize=10, loc="upper left")
    ax.grid(True, which="both", ls="-", alpha=0.15)
    ax.set_xlim(0.01, 10)
    ax.set_ylim(0.01, 10)

    out_png = output_dir / "contour3_buffer_duration.png"
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"✓ Рисунок 6 и CSV сохранены в {output_dir}")


# ── Figure 7: Phonon decay dynamics + independent QuTiP verification ──────────
def generate_figure7(
    output_dir: Path = Path("."),
    skip_plots: bool = False,
    use_qutip: bool = True,
    initial_state: Literal["fock", "thermal"] = "fock",
) -> float | None:
    """Export Fig. 7 analytical CSV, optional QuTiP CSV, and dynamics plot."""
    output_dir.mkdir(parents=True, exist_ok=True)
    tau = np.logspace(-3, 1, 1000)

    series_specs = [(10, "-", 0.8), (100, "-", 2.0), (1000, "--", 1.4)]
    cols: list[npt.NDArray[np.float64]] = [tau]
    n_curves: dict[int, npt.NDArray[np.float64]] = {}
    for n_0, _, _ in series_specs:
        n_vals = n_bar(tau, float(n_0))
        n_curves[n_0] = n_vals
        cols.append(n_vals)

    np.savetxt(
        output_dir / "figure7_data.csv",
        np.column_stack(cols),
        header="tau_s,n10,n100,n1000",
        comments="",
        delimiter=",",
    )

    t_q, n_q = (
        qutip_cooling_curve(100, initial_state=initial_state) if use_qutip else (None, None)
    )
    max_dev: float | None = None
    if t_q is not None and n_q is not None:
        max_dev = float(np.max(np.abs(n_q - n_bar(t_q, 100.0))))
        np.savetxt(
            output_dir / "figure7_qutip.csv",
            np.column_stack([t_q, n_q]),
            header="t_s,n_qutip",
            comments="",
            delimiter=",",
        )

    if skip_plots:
        print("✓ CSV данные для Рисунка 7 сохранены: figure7_data.csv")
        return max_dev

    plt = _get_pyplot()
    fig, ax = plt.subplots(figsize=(10, 6), constrained_layout=True)

    for n_0, ls, lw in series_specs:
        ax.plot(tau, n_curves[n_0], color="black", ls=ls, lw=lw, label=rf"$\bar{{n}}_0 = {n_0}$")

    ax.axhline(y=N_STAR, color="black", ls="--", lw=0.8, label=r"$n^* = 0.2$ (порог)")
    ax.axhline(y=N_DOT / ETA, color="gray", ls="-.", lw=0.8, label=r"$\bar{n}_\infty = \dot{n}/\eta = 0.1$")
    ax.axvline(
        x=tau_buffer(100),
        color="black",
        ls=":",
        lw=1.2,
        label=rf"$\tau_\mathrm{{б}} = {TAU_B_EXACT:.4f}$ с (типовой)",
    )

    if t_q is not None and n_q is not None:
        ax.plot(t_q, n_q, "r.", ms=4, label="QuTiP (Линдблад, независимо)")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Длительность буфера $\tau$ (с)", fontsize=12)
    ax.set_ylabel(r"Среднее число фононов $\bar{n}(\tau)$", fontsize=12)
    title_suffix = " (аналитика + QuTiP)" if max_dev is not None else " (аналитический режим)"
    ax.set_title(
        f"Рисунок 7: численная верификация Контура 3{title_suffix}\n"
        r"(параметры: $\eta = 10$ с$^{-1}$, $\dot{n} = 1$ фонон/с)",
        fontsize=13,
    )
    ax.legend(fontsize=10, loc="upper right")
    ax.grid(True, which="both", ls="-", alpha=0.15)
    ax.set_xlim(0.001, 10)
    ax.set_ylim(0.05, 2000)

    fig.savefig(output_dir / "contour3_buffer_dynamics.png", dpi=300)
    plt.close(fig)
    print(f"✓ Рисунок 7 и CSV сохранены в {output_dir}")
    return max_dev


# ── Verification assertions & report ──────────────────────────────────────────
def numerical_verification(max_dev: float | None) -> None:
    """Print summary verification table and verify analytical/numerical invariants."""
    print("=" * 72)
    print("Верификация аналитической оценки τ_б (формулы 5–6 статьи TurtleShell)")
    print("=" * 72)
    for n_0 in N0_SWEEP:
        tau_b = tau_buffer(float(n_0))
        n_fin = n_bar(tau_b, float(n_0))
        if abs(n_fin - N_STAR) >= 1e-9:
            raise AssertionError(f"Formula (6) inconsistent with (5) for n_0={n_0}: n_fin={n_fin}")
        print(f"n̄₀ = {n_0:4d} → τ_б = {tau_b:.10f} с, n̄(τ_б) = {n_fin:.6f} (n*={N_STAR})")

    if abs(tau_buffer(100.0) - TAU_B_EXACT) >= 1e-12:
        raise AssertionError("tau_buffer(100) diverged from exact 0.1 * ln(999)")

    if max_dev is not None:
        print(f"Макс. отклонение QuTiP-расчёта от аналитики: {max_dev:.3e}")
        if max_dev >= 1e-6:
            raise AssertionError(f"QuTiP Lindblad trajectory diverged from analytical ODE: {max_dev:.3e}")
    else:
        print("QuTiP не установлен: выполнен расчёт в аналитическом режиме (метод A).")
    print("=" * 72)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="TurtleShell Contour 3 analytical & QuTiP verification")
    parser.add_argument("--output-dir", type=Path, default=Path("."), help="Directory for output plots & CSVs")
    parser.add_argument("--skip-plots", action="store_true", help="Export CSV datasets and run checks without rendering PNGs")
    parser.add_argument("--no-qutip", action="store_true", help="Skip optional QuTiP Lindblad solver")
    parser.add_argument(
        "--initial-state",
        choices=("fock", "thermal"),
        default="fock",
        help="Initial bosonic state for QuTiP master equation (default: fock)",
    )
    args = parser.parse_args(argv)

    print("Верификация Контура 3 (Рисунки 6–7 для статьи TurtleShell)...\n")
    generate_figure6(output_dir=args.output_dir, skip_plots=args.skip_plots)
    dev = generate_figure7(
        output_dir=args.output_dir,
        skip_plots=args.skip_plots,
        use_qutip=not args.no_qutip,
        initial_state=args.initial_state,
    )
    numerical_verification(dev)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
