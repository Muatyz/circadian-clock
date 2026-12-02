"""Unified StateLayout and CircadianNetwork assembling all four modules of llm/Model.md."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from circadian_clock.activity.bicycle import (
    calcium_messenger_rhs,
    clock_conductances,
    firing_rate_rhs,
    resting_membrane_potential,
)
from circadian_clock.clocks.per_tim import PerTimArrays, compute_effective_rates, per_tim_rhs
from circadian_clock.config import ExperimentConfig
from circadian_clock.coupling.pdf import (
    build_pdf_exposure_matrix,
    build_synaptic_matrix,
    pdf_receptor_activation,
    pdf_release_flux,
    pdf_rhs,
)
from circadian_clock.protocols.light import LightSchedule, build_light_schedule


@dataclass(frozen=True)
class StateLayout:
    """Pack and unpack the flat ODE state vector of length 12*N + N_M."""

    n_total: int
    n_M: int

    @property
    def dim(self) -> int:
        return 12 * self.n_total + self.n_M

    def pack(
        self,
        x: np.ndarray,
        a: np.ndarray,
        u: np.ndarray,
        p_pdf: np.ndarray,
    ) -> np.ndarray:
        return np.concatenate([x.reshape(-1), a, u, p_pdf])

    def unpack(self, y: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        n = self.n_total
        x = y[: 10 * n].reshape(10, n)
        a = y[10 * n : 11 * n]
        u = y[11 * n : 12 * n]
        p_pdf = y[12 * n : 12 * n + self.n_M]
        return x, a, u, p_pdf


class CircadianNetwork:
    """Coupled M (s-LNv) and E (LNd) electro-molecular circadian clock network."""

    def __init__(self, config: ExperimentConfig) -> None:
        self.config = config
        self.n_M = int(config.network.n_M)
        self.n_E = int(config.network.n_E)
        self.n_total = self.n_M + self.n_E
        if self.n_total <= 0:
            raise ValueError("Total neuron count n_M + n_E must be positive.")

        self.layout = StateLayout(n_total=self.n_total, n_M=self.n_M)
        self.is_morning = np.zeros(self.n_total, dtype=bool)
        self.is_morning[: self.n_M] = True
        self.m_indices = np.arange(self.n_M, dtype=int)
        self.e_indices = np.arange(self.n_M, self.n_total, dtype=int)

        self.light_schedule: LightSchedule = build_light_schedule(config.light)
        self.clock_params, self.heterogeneity_factors = self._build_clock_arrays()

        # Cell-type-specific electrical and coupling vectors
        act = config.activity
        pdf = config.pdf
        self.V_th = np.full(self.n_total, act.V_th, dtype=float)
        self.beta_A = np.where(self.is_morning, act.beta_A_M, act.beta_A_E).astype(float)
        self.g_kir = np.where(self.is_morning, act.g_kir_M, act.g_kir_E).astype(float)
        self.kappa_PKA = np.where(self.is_morning, pdf.kappa_PKA_M, pdf.kappa_PKA_E).astype(float)
        self.gamma_elec = np.where(self.is_morning, pdf.gamma_elec_M, pdf.gamma_elec_E).astype(
            float
        )
        self.k_rel_M = np.full(self.n_M, pdf.k_rel_M, dtype=float)

        self.E_pdf = build_pdf_exposure_matrix(self.is_morning, pdf.E_MM, pdf.E_EM)
        syn = config.synaptic
        self.W_syn = build_synaptic_matrix(
            self.is_morning, syn.W_MM, syn.W_EE, syn.W_ME, syn.W_EM
        )

    def _build_clock_arrays(self) -> tuple[PerTimArrays, dict[str, np.ndarray]]:
        c = self.config.clock
        n = self.n_total
        fields = {
            "v_sp": np.full(n, c.v_sp, dtype=float),
            "v_st": np.full(n, c.v_st, dtype=float),
            "v_mp": np.full(n, c.v_mp, dtype=float),
            "v_mt": np.full(n, c.v_mt, dtype=float),
            "K_mp": np.full(n, c.K_mp, dtype=float),
            "K_mt": np.full(n, c.K_mt, dtype=float),
            "K_Ip": np.full(n, c.K_Ip, dtype=float),
            "K_It": np.full(n, c.K_It, dtype=float),
            "k_sp": np.full(n, c.k_sp, dtype=float),
            "k_st": np.full(n, c.k_st, dtype=float),
            "V_1p": np.full(n, c.V_1p, dtype=float),
            "V_2p": np.full(n, c.V_2p, dtype=float),
            "V_3p": np.full(n, c.V_3p, dtype=float),
            "V_4p": np.full(n, c.V_4p, dtype=float),
            "V_1t": np.full(n, c.V_1t, dtype=float),
            "V_2t": np.full(n, c.V_2t, dtype=float),
            "V_3t": np.full(n, c.V_3t, dtype=float),
            "V_4t": np.full(n, c.V_4t, dtype=float),
            "K_1p": np.full(n, c.K_1p, dtype=float),
            "K_2p": np.full(n, c.K_2p, dtype=float),
            "K_3p": np.full(n, c.K_3p, dtype=float),
            "K_4p": np.full(n, c.K_4p, dtype=float),
            "K_1t": np.full(n, c.K_1t, dtype=float),
            "K_2t": np.full(n, c.K_2t, dtype=float),
            "K_3t": np.full(n, c.K_3t, dtype=float),
            "K_4t": np.full(n, c.K_4t, dtype=float),
            "v_dp": np.full(n, c.v_dp, dtype=float),
            "v_dt": np.full(n, c.v_dt, dtype=float),
            "K_dp": np.full(n, c.K_dp, dtype=float),
            "K_dt": np.full(n, c.K_dt, dtype=float),
            "k_3": np.full(n, c.k_3, dtype=float),
            "k_4": np.full(n, c.k_4, dtype=float),
            "k_in": np.full(n, c.k_in, dtype=float),
            "k_out": np.full(n, c.k_out, dtype=float),
            "k_d": np.full(n, c.k_d, dtype=float),
            "k_dc": np.full(n, c.k_dc, dtype=float),
            "k_dn": np.full(n, c.k_dn, dtype=float),
            "chi_L": np.full(n, c.chi_L, dtype=float),
            "timescale": np.ones(n, dtype=float),
        }

        het = self.config.heterogeneity
        rng = np.random.default_rng(self.config.network.seed)
        recorded: dict[str, np.ndarray] = {}

        group_scale = np.where(self.is_morning, het.M_scale, het.E_scale).astype(float)

        if het.mode == "none":
            pass
        elif het.mode == "timescale":
            raw = rng.normal(loc=1.0, scale=het.cv, size=n)
            lo = max(0.2, 1.0 - het.clip_sigma * het.cv)
            hi = 1.0 + het.clip_sigma * het.cv
            s = np.clip(raw, lo, hi) * group_scale
            fields["timescale"] = s
            recorded["timescale"] = s.copy()
        elif het.mode == "kinetic":
            if not het.params:
                raise ValueError("heterogeneity.params must be non-empty for kinetic mode.")
            if het.coupled_draw:
                raw = rng.normal(loc=1.0, scale=het.cv, size=n)
                lo = max(0.2, 1.0 - het.clip_sigma * het.cv)
                hi = 1.0 + het.clip_sigma * het.cv
                factor = np.clip(raw, lo, hi) * group_scale
                for pname in het.params:
                    if pname not in fields:
                        raise ValueError(f"Unknown clock parameter for heterogeneity: {pname!r}")
                    fields[pname] = fields[pname] * factor
                    recorded[pname] = fields[pname].copy()
            else:
                for pname in het.params:
                    if pname not in fields:
                        raise ValueError(f"Unknown clock parameter for heterogeneity: {pname!r}")
                    raw = rng.normal(loc=1.0, scale=het.cv, size=n)
                    lo = max(0.2, 1.0 - het.clip_sigma * het.cv)
                    hi = 1.0 + het.clip_sigma * het.cv
                    factor = np.clip(raw, lo, hi) * group_scale
                    fields[pname] = fields[pname] * factor
                    recorded[pname] = fields[pname].copy()
        else:
            raise ValueError(f"Unknown heterogeneity mode: {het.mode!r}")

        return PerTimArrays(n=c.n, **fields), recorded

    def initial_state(self) -> np.ndarray:
        """Generate positive physiological initial state with deterministic jitter."""
        rng = np.random.default_rng(self.config.network.seed + 100003)
        base_x = np.array([1.2, 0.4, 0.4, 0.3, 1.2, 0.4, 0.4, 0.3, 0.5, 1.0], dtype=float)
        jitter = self.config.network.init_jitter
        if jitter > 0.0:
            scale = np.exp(rng.normal(0.0, jitter, size=(10, self.n_total)))
            x0 = base_x[:, None] * scale
        else:
            x0 = np.repeat(base_x[:, None], self.n_total, axis=1)

        a0 = np.full(self.n_total, 0.3, dtype=float)
        u0 = a0.copy()
        p_pdf0 = np.full(self.n_M, 0.3, dtype=float)
        return self.layout.pack(x0, a0, u0, p_pdf0)

    def rhs(self, t: float, y: np.ndarray, light_override: float | None = None) -> np.ndarray:
        """Full coupled ODE right-hand side matching llm/Model.md Sections 2-5."""
        x, a, u, p_pdf = self.layout.unpack(y)
        light = self.light_schedule(t) if light_override is None else float(light_override)

        # Module 4: Extracellular PDF exposure & receptor occupancy
        _, r_pdf = pdf_receptor_activation(p_pdf, self.E_pdf, self.config.pdf.K_q)

        # Module 1: Effective rates & 10D PER-TIM clock
        v_sp_eff, v_st_eff, v_dp_eff, v_dt_eff, k_in_eff = compute_effective_rates(
            params=self.clock_params,
            light=light,
            u=np.maximum(u, 0.0),
            beta_A=self.beta_A,
            K_u=self.config.activity.K_u,
            r_pdf=r_pdf,
            kappa_PKA=self.kappa_PKA,
            pdf_clock_target=self.config.pdf.pdf_clock_target,
        )
        dx = per_tim_rhs(x, self.clock_params, v_sp_eff, v_st_eff, v_dp_eff, v_dt_eff, k_in_eff)

        # Module 2: Bicycle membrane potential & firing rate
        act = self.config.activity
        g_Na, g_K = clock_conductances(
            c_N=x[9],
            is_morning=self.is_morning,
            K_g=act.K_g,
            m=act.m,
            g0_Na=act.g0_Na,
            dg_Na=act.dg_Na,
            g0_K=act.g0_K,
            dg_K=act.dg_K,
        )
        I_syn = self.W_syn @ a
        I_pdf = self.gamma_elec * r_pdf
        V = resting_membrane_potential(
            g_Na=g_Na,
            g_K=g_K,
            E_Na=act.E_Na,
            E_K=act.E_K,
            I_syn=I_syn,
            I_pdf=I_pdf,
            g_kir=self.g_kir,
        )
        da = firing_rate_rhs(a, V, self.V_th, act.dV, act.tau_a)

        # Module 3: Slow intracellular calcium messenger
        du = calcium_messenger_rhs(u, a, act.tau_u)

        # Module 4: Extracellular PDF release & clearance for M neurons
        if self.n_M > 0:
            release_M = pdf_release_flux(a[self.m_indices], self.k_rel_M)
            dp_pdf = pdf_rhs(p_pdf, release_M, self.config.pdf.beta_pdf)
        else:
            dp_pdf = np.empty(0, dtype=float)

        return self.layout.pack(dx, da, du, dp_pdf)

    def compute_aux_timeseries(
        self,
        t_arr: np.ndarray,
        y_arr: np.ndarray,
    ) -> dict[str, np.ndarray]:
        """Compute auxiliary physiological observables along a trajectory y_arr of shape (dim, T)."""
        n_steps = t_arr.size
        n = self.n_total
        act = self.config.activity

        x_ts = y_arr[: 10 * n, :].reshape(10, n, n_steps)
        a_ts = y_arr[10 * n : 11 * n, :]
        u_ts = y_arr[11 * n : 12 * n, :]
        p_pdf_ts = y_arr[12 * n : 12 * n + self.n_M, :]

        V_ts = np.empty((n, n_steps), dtype=float)
        r_pdf_ts = np.empty((n, n_steps), dtype=float)
        ell_ts = np.empty((n, n_steps), dtype=float)

        for k in range(n_steps):
            ell, r_pdf = pdf_receptor_activation(p_pdf_ts[:, k], self.E_pdf, self.config.pdf.K_q)
            ell_ts[:, k] = ell
            r_pdf_ts[:, k] = r_pdf
            g_Na, g_K = clock_conductances(
                c_N=x_ts[9, :, k],
                is_morning=self.is_morning,
                K_g=act.K_g,
                m=act.m,
                g0_Na=act.g0_Na,
                dg_Na=act.dg_Na,
                g0_K=act.g0_K,
                dg_K=act.dg_K,
            )
            I_syn = self.W_syn @ a_ts[:, k]
            I_pdf = self.gamma_elec * r_pdf
            V_ts[:, k] = resting_membrane_potential(
                g_Na, g_K, act.E_Na, act.E_K, I_syn, I_pdf, self.g_kir
            )

        p_tot_ts = x_ts[1] + x_ts[2] + x_ts[3] + x_ts[8] + x_ts[9]
        t_tot_ts = x_ts[5] + x_ts[6] + x_ts[7] + x_ts[8] + x_ts[9]
        light_ts = self.light_schedule.evaluate_array(t_arr)

        return {
            "t": t_arr,
            "light": light_ts,
            "m_p": x_ts[0],
            "m_t": x_ts[4],
            "c_N": x_ts[9],
            "p_tot": p_tot_ts,
            "t_tot": t_tot_ts,
            "V": V_ts,
            "a": a_ts,
            "u": u_ts,
            "p_pdf": p_pdf_ts,
            "ell": ell_ts,
            "r_pdf": r_pdf_ts,
            "is_morning": self.is_morning.astype(np.int8),
        }
