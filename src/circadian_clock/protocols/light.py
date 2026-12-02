"""Environmental light schedules L(t) and discontinuity knot generation."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from circadian_clock.config import LightProtocolConfig


@dataclass(frozen=True)
class LightSchedule:
    """Piecewise-constant light protocol L(t) in [0, 1] with exact switching knots."""

    mode: str
    t_end: float
    t_ld_start: float
    t_dd_start: float
    period_hours: float
    light_hours: float
    knots: tuple[float, ...]
    light_intervals: tuple[tuple[float, float], ...]

    def __call__(self, t: float) -> float:
        if self.mode == "DD":
            return 0.0
        if self.mode == "LL":
            return 1.0
        if self.mode == "LD":
            if t < self.t_ld_start:
                return 0.0
            phase = (t - self.t_ld_start) % self.period_hours
            return 1.0 if phase < self.light_hours else 0.0
        if self.mode == "LD_to_DD":
            if t < self.t_ld_start or t >= self.t_dd_start:
                return 0.0
            phase = (t - self.t_ld_start) % self.period_hours
            return 1.0 if phase < self.light_hours else 0.0
        raise ValueError(f"Unknown light mode: {self.mode!r}")

    def evaluate_array(self, t_arr: np.ndarray) -> np.ndarray:
        return np.array([self(float(t)) for t in t_arr], dtype=float)


def build_light_schedule(cfg: LightProtocolConfig) -> LightSchedule:
    """Build LightSchedule and exact switching times for discontinuity-safe ODE integration."""
    t_ld_start = cfg.warmup_days * 24.0
    if cfg.mode == "DD":
        t_dd_start = t_ld_start
        t_end = (cfg.warmup_days + cfg.dd_days) * 24.0
        knots = [0.0, t_end]
        intervals: list[tuple[float, float]] = []
    elif cfg.mode == "LL":
        t_dd_start = (cfg.warmup_days + cfg.ld_days + cfg.dd_days) * 24.0
        t_end = t_dd_start
        knots = [0.0, t_end]
        intervals = [(0.0, t_end)]
    elif cfg.mode == "LD":
        t_end = (cfg.warmup_days + cfg.ld_days) * 24.0
        t_dd_start = t_end
        knots, intervals = _ld_knots_and_intervals(
            t_ld_start, t_end, cfg.period_hours, cfg.light_hours
        )
    elif cfg.mode == "LD_to_DD":
        t_dd_start = (cfg.warmup_days + cfg.ld_days) * 24.0
        t_end = (cfg.warmup_days + cfg.ld_days + cfg.dd_days) * 24.0
        knots, intervals = _ld_knots_and_intervals(
            t_ld_start, t_dd_start, cfg.period_hours, cfg.light_hours
        )
        if t_end > t_dd_start:
            knots.append(t_end)
    else:
        raise ValueError(f"Unsupported light protocol mode: {cfg.mode!r}")

    unique_knots = tuple(sorted({float(k) for k in knots if 0.0 <= k <= t_end}))
    return LightSchedule(
        mode=cfg.mode,
        t_end=float(t_end),
        t_ld_start=float(t_ld_start),
        t_dd_start=float(t_dd_start),
        period_hours=float(cfg.period_hours),
        light_hours=float(cfg.light_hours),
        knots=unique_knots,
        light_intervals=tuple(intervals),
    )


def _ld_knots_and_intervals(
    t_start: float,
    t_stop: float,
    period: float,
    light_hours: float,
) -> tuple[list[float], list[tuple[float, float]]]:
    knots = [0.0]
    if t_start > 0.0:
        knots.append(t_start)
    intervals: list[tuple[float, float]] = []
    t_cur = t_start
    while t_cur < t_stop - 1e-12:
        t_on = t_cur
        t_off = min(t_cur + light_hours, t_stop)
        if t_off > t_on:
            intervals.append((t_on, t_off))
            knots.extend([t_on, t_off])
        t_next = min(t_cur + period, t_stop)
        knots.append(t_next)
        t_cur += period
    knots.append(t_stop)
    return knots, intervals
