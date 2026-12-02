"""Segment-wise multiplicative-noise SDE integrator (Milstein / Euler-Maruyama) aligned to light knots."""

from __future__ import annotations

import math
import time
from typing import TYPE_CHECKING

import numpy as np
from tqdm import tqdm

from circadian_clock.model.network import CircadianNetwork

if TYPE_CHECKING:
    from circadian_clock.solvers.ode import SimulationOutput


def simulate_network_sde(
    network: CircadianNetwork,
    y0: np.ndarray | None = None,
    show_progress: bool = False,
) -> SimulationOutput:
    """Integrate CircadianNetwork with Itô multiplicative noise dx = f dt + sigma_mult * x * dW.

    Derived from the exact same ``CircadianNetwork.rhs(t, y)`` as the deterministic ODE solver,
    aligned piecewise to light-switching knots to avoid stepping across LD discontinuities.
    """
    from circadian_clock.solvers.ode import SimulationOutput

    sc = network.config.solver
    nc = network.config.noise
    ls = network.light_schedule

    if nc.dt_sde <= 0.0:
        raise ValueError(f"noise.dt_sde must be positive, got {nc.dt_sde}")
    if nc.method not in {"milstein", "euler_maruyama"}:
        raise ValueError(f"Unsupported SDE method: {nc.method!r}")
    if nc.targets not in {"clock", "all"}:
        raise ValueError(f"Unsupported SDE targets: {nc.targets!r}")

    t_grid = np.arange(0.0, ls.t_end + 1e-9, sc.dt_out, dtype=float)
    if t_grid[-1] > ls.t_end:
        t_grid = t_grid[:-1]
    if abs(t_grid[-1] - ls.t_end) > 1e-9:
        t_grid = np.append(t_grid, ls.t_end)

    y_cur = network.initial_state() if y0 is None else np.array(y0, dtype=float, copy=True)
    dim = network.layout.dim
    n_total = network.n_total
    n_noisy = 10 * n_total if nc.targets == "clock" else dim
    a_start = 10 * n_total
    a_end = 11 * n_total

    y_out = np.empty((dim, t_grid.size), dtype=float)
    y_out[:, 0] = y_cur

    seed = nc.seed if nc.seed is not None else int(network.config.network.seed) + 100003
    rng = np.random.default_rng(seed)

    sigma = float(nc.sigma_mult)
    half_sigma2 = 0.5 * sigma * sigma
    use_milstein = nc.method == "milstein"
    dt_max = float(nc.dt_sde)

    knots = ls.knots
    total_nfev = 0
    clamp_count = 0
    min_raw = float(np.min(y_cur))
    t_wall0 = time.perf_counter()

    pbar = tqdm(
        total=float(ls.t_end),
        desc=f"SDE {nc.method} (N={n_total}, sigma={sigma:g})",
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

            light_val = ls(0.5 * (t0 + t1))
            mask = (t_grid > t0 + 1e-12) & (t_grid <= t1 + 1e-12)
            out_indices = np.where(mask)[0]
            seg_times = list(t_grid[out_indices])
            has_end_in_grid = len(seg_times) > 0 and abs(seg_times[-1] - t1) <= 1e-12
            if not has_end_in_grid:
                seg_times.append(t1)

            t_prev = t0
            for k_pt, t_target in enumerate(seg_times):
                span = t_target - t_prev
                if span > 1e-15:
                    n_sub = max(1, int(math.ceil(span / dt_max)))
                    h = span / n_sub
                    sqrt_h = math.sqrt(h)
                    t_sub = t_prev
                    for _ in range(n_sub):
                        drift = network.rhs(t_sub, y_cur, light_override=light_val)
                        total_nfev += 1

                        y_next = y_cur + drift * h
                        if sigma > 0.0:
                            dW = sqrt_h * rng.standard_normal(n_noisy)
                            x_seg = y_cur[:n_noisy]
                            if use_milstein:
                                y_next[:n_noisy] += sigma * x_seg * dW + half_sigma2 * x_seg * (dW * dW - h)
                            else:
                                y_next[:n_noisy] += sigma * x_seg * dW

                        cur_min = float(np.min(y_next))
                        if cur_min < min_raw:
                            min_raw = cur_min
                        if cur_min < 0.0:
                            clamp_count += int(np.sum(y_next < 0.0))
                            np.maximum(y_next, 0.0, out=y_next)
                        # Keep normalized firing rate envelope a_i in [0, 1]
                        np.clip(y_next[a_start:a_end], 0.0, 1.0, out=y_next[a_start:a_end])

                        if not np.all(np.isfinite(y_next)):
                            elapsed = time.perf_counter() - t_wall0
                            return SimulationOutput(
                                t=t_grid,
                                y=y_out,
                                aux={},
                                elapsed_seconds=elapsed,
                                total_nfev=total_nfev,
                                min_state_value=float("nan"),
                                success=False,
                                message=f"SDE diverged (non-finite state) at t={t_sub:.4f} h",
                                clamp_count=clamp_count,
                            )

                        y_cur = y_next
                        t_sub += h

                if k_pt < out_indices.size:
                    y_out[:, out_indices[k_pt]] = y_cur

                t_prev = t_target
                if show_progress and (t_target - reported_t >= 0.5 or t_target >= ls.t_end - 1e-9):
                    pbar.update(t_target - reported_t)
                    reported_t = t_target

        if show_progress and reported_t < ls.t_end:
            pbar.update(ls.t_end - reported_t)
    finally:
        pbar.close()

    elapsed = time.perf_counter() - t_wall0
    aux = network.compute_aux_timeseries(t_grid, y_out)

    return SimulationOutput(
        t=t_grid,
        y=y_out,
        aux=aux,
        elapsed_seconds=elapsed,
        total_nfev=total_nfev,
        min_state_value=min_raw,
        success=True,
        message=f"ok (sde={nc.method}, dt={dt_max:g}h, clamps={clamp_count})",
        clamp_count=clamp_count,
    )
