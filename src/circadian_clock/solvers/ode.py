"""Segment-wise ODE/SDE simulation runner aligned to exact light switching knots with tqdm ETA."""

from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from tqdm import tqdm

from circadian_clock.model.network import CircadianNetwork


@dataclass
class SimulationOutput:
    """Raw trajectory and solver diagnostics returned by simulate_network."""

    t: np.ndarray
    y: np.ndarray
    aux: dict[str, np.ndarray]
    elapsed_seconds: float
    total_nfev: int
    min_state_value: float
    success: bool
    message: str
    clamp_count: int = 0


def simulate_network(
    network: CircadianNetwork,
    y0: np.ndarray | None = None,
    show_progress: bool = False,
) -> SimulationOutput:
    """Integrate CircadianNetwork piecewise across light switching knots (ODE or multiplicative SDE)."""
    nc = network.config.noise
    if nc.mode == "multiplicative" and nc.sigma_mult > 0.0:
        from circadian_clock.solvers.sde import simulate_network_sde

        return simulate_network_sde(network, y0=y0, show_progress=show_progress)
    if nc.mode not in {"none", "multiplicative"}:
        raise ValueError(f"Unsupported noise.mode: {nc.mode!r}")

    sc = network.config.solver
    ls = network.light_schedule

    t_grid = np.arange(0.0, ls.t_end + 1e-9, sc.dt_out, dtype=float)
    if t_grid[-1] > ls.t_end:
        t_grid = t_grid[:-1]
    if abs(t_grid[-1] - ls.t_end) > 1e-9:
        t_grid = np.append(t_grid, ls.t_end)

    y_cur = network.initial_state() if y0 is None else np.array(y0, dtype=float, copy=True)
    y_out = np.empty((network.layout.dim, t_grid.size), dtype=float)
    y_out[:, 0] = y_cur

    knots = ls.knots
    total_nfev = 0
    t_wall0 = time.perf_counter()

    pbar = tqdm(
        total=float(ls.t_end),
        desc=f"ODE {sc.method} (N={network.n_total})",
        unit="h",
        disable=not show_progress,
        bar_format="{desc}: {percentage:3.0f}%|{bar:26}| {n:.1f}/{total:.1f} h [{elapsed}<{remaining}, {rate_fmt}]",
        mininterval=0.1,
    )
    reported_t = 0.0

    try:
        for idx in range(len(knots) - 1):
            t0 = float(knots[idx])
            t1 = float(knots[idx + 1])
            if t1 <= t0 + 1e-12:
                continue

            # Constant light value inside open segment (t0, t1)
            t_mid = 0.5 * (t0 + t1)
            light_val = ls(t_mid)

            mask = (t_grid > t0 + 1e-12) & (t_grid <= t1 + 1e-12)
            seg_eval = t_grid[mask]
            need_end = seg_eval.size == 0 or abs(seg_eval[-1] - t1) > 1e-12
            eval_pts = np.append(seg_eval, t1) if need_end else seg_eval

            if show_progress:
                def _rhs_wrapped(t: float, y: np.ndarray, lv: float = light_val) -> np.ndarray:
                    nonlocal reported_t
                    if t > reported_t + 0.5 and t <= ls.t_end:
                        pbar.update(t - reported_t)
                        reported_t = t
                    return network.rhs(t, y, light_override=lv)

                fun = _rhs_wrapped
            else:
                fun = lambda t, y, lv=light_val: network.rhs(t, y, light_override=lv)

            sol = solve_ivp(
                fun=fun,
                t_span=(t0, t1),
                y0=y_cur,
                method=sc.method,
                t_eval=eval_pts,
                rtol=sc.rtol,
                atol=sc.atol,
                max_step=sc.max_step,
            )
            total_nfev += int(sol.nfev)
            if not sol.success:
                elapsed = time.perf_counter() - t_wall0
                return SimulationOutput(
                    t=t_grid,
                    y=y_out,
                    aux={},
                    elapsed_seconds=elapsed,
                    total_nfev=total_nfev,
                    min_state_value=float(np.min(sol.y)) if sol.y.size else float("nan"),
                    success=False,
                    message=f"Solver failed on segment [{t0}, {t1}]: {sol.message}",
                )

            if seg_eval.size > 0:
                y_out[:, mask] = sol.y[:, : seg_eval.size]
            y_cur = sol.y[:, -1].copy()

            if show_progress and t1 > reported_t:
                pbar.update(t1 - reported_t)
                reported_t = t1

        if show_progress and reported_t < ls.t_end:
            pbar.update(ls.t_end - reported_t)
    finally:
        pbar.close()

    elapsed = time.perf_counter() - t_wall0
    min_val = float(np.min(y_out))
    aux = network.compute_aux_timeseries(t_grid, y_out)

    return SimulationOutput(
        t=t_grid,
        y=y_out,
        aux=aux,
        elapsed_seconds=elapsed,
        total_nfev=total_nfev,
        min_state_value=min_val,
        success=True,
        message="ok",
    )
