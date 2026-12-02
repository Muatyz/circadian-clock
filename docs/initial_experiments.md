# 初期代码库架构、参数校准与 10 神经元实验记录

本文档记录基于 `llm/Model.md`（v0 蓝本）构建 `circadian-clock` 初始代码库的架构设计、分层基准验证（Phase 0–4）以及 `TODO` 中 10 神经元（4M s-LNv + 6E LNd）非耦合 vs 耦合对照实验的数值结果与机制解读。

---

## 1. 模块架构与数据流

所有仿真、诊断与可视化均围绕同一份网络右端函数 `CircadianNetwork.rhs(t, y)` 展开，严格执行以下单向解耦管线：

```text
YAML config (configs/)
  -> simulate (solvers/ode.py) -> arrays.npz + resolved_config.yaml + manifest.json
  -> analyze  (analysis/diagnostics.py) -> metrics.json + analysis.npz
  -> visualize (viz/plots.py) -> figures/*.png
```

核心状态矢量维度严格遵循 `llm/Model.md` §1.1：
- 每神经元 12 维：`10` 维 Leloup & Goldbeter (1998) PER–TIM 分子钟 $(m_i^p, p_i^{(0)}, p_i^{(1)}, p_i^{(2)}, m_i^t, t_i^{(0)}, t_i^{(1)}, t_i^{(2)}, c_i, c_i^{(N)})$ + `2` 维电活动/钙包络 $(a_i, u_i)$。
- 每个 M 细胞 1 维胞外局部 PDF 浓度 $p_j^{\mathrm{PDF}}$。
- 总维度 $D = 12N + N_{\mathrm{M}}$：
  - `1M + 1E`：$D = 25$
  - `2M + 1E`：$D = 38$
  - `4M + 6E`：$D = 124$

---

## 2. 分层基准验证（`tests/test_benchmarks.py`）

通过 `uv run pytest` 自动校验以下物理与数值不变量（5/5 通过）：

1. **Phase 0（单细胞 Leloup & Goldbeter 1998 基准）**：
   - WT 在 DD 下的自由运行周期：$T_{\mathrm{WT}} = 24.135\ \mathrm{h}$（允许误差 $\pm 0.05\ \mathrm{h}$）。
   - `per^S` 参数扰动（$k^{d,N} = 0.45\ \mathrm{h}^{-1}$）：$T_{\mathrm{per}^S} = 18.025\ \mathrm{h}$（文献值 $18.0\ \mathrm{h}$）。
   - 12:12 LD 光驯化周期：稳态严格锁定于 $24.00\ \mathrm{h}$（`v_dt_light = 4.0` vs `v_dt_dark = 2.0`）。
   - 下 Hopf 分岔校准：对于对称基线参数，下 Hopf 边界位于 $v^s \approx 0.66\ \mathrm{nM\cdot h^{-1}}$（$v^s = 0.65$ 为衰减振荡，$v^s = 0.70$ 为稳定极限环 $T = 25.47\ \mathrm{h}$）。

2. **Phase 1（Bicycle 静息膜电位与 M/E 反相电活动）**：
   - 在 12:12 LD 下，核内复合物 $c_i^{(N)} \in [0.53, 2.06]\ \mathrm{nM}$，门控半饱和常数 $K^g = 1.2\ \mathrm{nM}$ 位于动态中点。
   - 静息膜电位严格落在生理区间 $[-65, -50]\ \mathrm{mV}$：
     - M 细胞在黎明附近去极化达峰（$\mathrm{ZT}\ 0.2$，$V_{\mathrm{M}} \in [-64.6, -52.0]\ \mathrm{mV}$），触发局部 PDF 在上午中段达峰（$\mathrm{ZT}\ 2.7$，吻合 Klose 2021/2026）。
     - E 细胞在傍晚去极化达峰（$\mathrm{ZT}\ 15.7$，$V_{\mathrm{E}} \in [-63.9, -50.7]\ \mathrm{mV}$），与 M 细胞自然保持电活动反相。

3. **Phase 2（$N_{\mathrm{M}}$ 归一化缩放不变性）**：
   - 对比 `1M + 1E` 与 `4M + 1E`（所有 M 细胞全同）在开启完整 Dual PDF 耦合下的轨迹，单个 M 与 E 神经元的 $c_i^{(N)}(t)$、$V_i(t)$ 与 $p^{\mathrm{PDF}}(t)$ 最大绝对偏差 $< 10^{-4}$，验证了 $1/N_{\mathrm{M}}$ 归一化确保最小模型与多细胞网络之间参数可无痛迁移。

4. **求解器校验**：
   - 在分段光强切换点处显式切分积分区间，避免自适应步长跨过 `LD` 阶跃间断。`RK45` 与刚性求解器 `Radau` 在 16 天轨迹上的误差 $< 10^{-4}$，而 `RK45` 计算速度显著更快（10 神经元 16 天约 1.5 秒）。

---

## 3. 10 神经元（4M + 6E）LD → DD 对照实验

### 3.1 实验配置

公共基底配置 `configs/base/me_10cell_ld_dd.yaml`：
- 网络规模：$N_{\mathrm{M}} = 4$（s-LNv）、$N_{\mathrm{E}} = 6$（LNd），共 10 个神经元。
- 动力学异质性：对 $v_i^{d,p}$ 与 $v_i^{d,t}$ 施加固定随机种子（`seed = 42`）的高斯异质性（`cv = 0.06`），使单细胞 DD 固有周期分布在约 $23.0\text{–}24.7\ \mathrm{h}$。
- 光周期协议：6 天 12:12 LD（0–144 h）后转入 10 天恒暗 DD（144–384 h），统计 DD 后段（第 8–16 天）的周期分布与同步指标。

对比以下三组正式运行：

| 实验名称 | 配置文件 | Run 目录 | 耦合开关与 PDF 慢通路靶点 |
| :--- | :--- | :--- | :--- |
| **Uncoupled** | `configs/experiments/uncoupled_10cell_ld_dd.yaml` | `results/uncoupled_10cell_ld_dd/20261202_v0--cfg-5ac44415` | $\gamma^{\mathrm{elec}} = 0$, $\gamma^{\mathrm{clock}} = 0$, $\beta^A = 0$ |
| **Coupled (`tim_deg`)** | `configs/experiments/coupled_10cell_tim_deg.yaml` | `results/coupled_10cell_tim_deg/20261202_v0--cfg-9b0e3296` | Dual PDF 慢通路抑制 TIM 降解 $v_i^{d,t}$（$\gamma^{\mathrm{clock}} = 0.25$） |
| **Coupled (`nuclear_import`)** | `configs/experiments/coupled_10cell_nuclear_import.yaml` | `results/coupled_10cell_nuclear_import/20261202_v0--cfg-5fbcddaa` | Dual PDF 慢通路调制核输入速率 $k_i^{\mathrm{in}}$（$\gamma^{\mathrm{clock}} = 0.45$, $\gamma^{\mathrm{elec}} = 4.0\ \mathrm{pA}$, $\beta^A = 0.10$） |

### 3.2 定量结果汇总（DD 分析窗：192–384 h）

| 指标 | Uncoupled | Coupled (`tim_deg`) | Coupled (`nuclear_import`) |
| :--- | :---: | :---: | :---: |
| 全体 DD 周期（均值 ± 标准差） | $23.99 \pm 0.39\ \mathrm{h}$ | $23.59 \pm 0.72\ \mathrm{h}$ | **$26.25 \pm 0.30\ \mathrm{h}$** |
| M 细胞 DD 周期 | $24.24 \pm 0.34\ \mathrm{h}$ | $23.60 \pm 0.62\ \mathrm{h}$ | $26.14 \pm 0.43\ \mathrm{h}$ |
| E 细胞 DD 周期 | $23.82 \pm 0.32\ \mathrm{h}$ | $23.59 \pm 0.78\ \mathrm{h}$ | **$26.32 \pm 0.09\ \mathrm{h}$** |
| M 群 Kuramoto 同步度 $R^{\mathrm{M}}$ | $0.722$ | $0.464$ | **$0.905$** |
| E 群 Kuramoto 同步度 $R^{\mathrm{E}}$ | $0.764$ | $0.266$ | **$0.966$** |
| Diambra 群体方差比 $R_{\mathrm{var}}$ | $0.370$ | $0.119$ | **$0.838$** |

### 3.3 机制发现与文献对照

1. **非耦合基线（对应 Diambra 2012 Fig. 2 & Gonze 2005 Fig. 1A）**：
   - 在 LD 阶段（0–144 h），所有 10 个细胞被光强迫至一致的 24 h 节律（$R^{\mathrm{M}} = 0.977, R^{\mathrm{E}} = 0.990, R_{\mathrm{var}} = 0.954$）。
   - 转入 DD 后，由于固有周期存在 $\pm 0.39\ \mathrm{h}$ 的分散度，各神经元迅速失相（$R_{\mathrm{var}}$ 跌至 $0.370$），群体均值振幅衰减。

2. **慢通路靶向 `tim_deg` 在当前晨峰释放相位下反而去同步**：
   - 当 M 细胞按生理相位在黎明去极化、并在上午中段（$\mathrm{ZT}\ 2.7$）形成胞外 PDF 峰值时，通过降低 TIM 降解速率 $v_i^{d,t}$ 耦合不仅没有同步网络，反而使 DD 同步度低于非耦合对照（$R_{\mathrm{var}}: 0.370 \to 0.119$，周期标准差扩大至 $0.72\ \mathrm{h}$）。
   - 这一现象直接呼应了 Diambra & Malta (2012) Fig. 11 与导师 Proposal Q2.1 的核心论断：**PDF 耦合的同步/去同步效应对 PDF 释放相位与分子靶点相位响应曲线（PRC）的兼容性高度敏感**。

3. **慢通路靶向 `nuclear_import` 实现强 DD 同步与周期收窄（对应 Diambra 2012 Fig. 6 & Gonze 2005 Fig. 1C）**：
   - 将 PDF 慢通路切换为调制 PER–TIM 复合物核输入速率 $k_i^{\mathrm{in}}$（Diambra 假设 1）并配合急性去极化与 Activity→Clock 反馈后，网络在 DD 下维持高度一致的节律（$R^{\mathrm{M}} = 0.905, R^{\mathrm{E}} = 0.966, R_{\mathrm{var}} = 0.838$），E 细胞周期标准差从 $0.32\ \mathrm{h}$ 收窄至 $0.09\ \mathrm{h}$，群体周期锁相至约 $26.25\ \mathrm{h}$。

### 3.4 后续探索方向

- 对 `tim_deg` 路径进行系统相移/PRC 扫描（Phase 3），验证在不同释放延迟 $\tau^{\mathrm{PDF}}$ 或双峰（Dawn + Dusk）释放假设下，`tim_deg` 是否存在同步窗口（如 `llm/Model.md` §3.1 预留的靶点对比设计）。
- 将网络规模扩展并加入 `pdf^01`、`per^S`、电沉默（Kir2.1）等标准扰动表实验。

---

## 4. 扩展验证：大群体统计（100 神经元）与乘性分子噪声 SDE（50 神经元）

为解决小样本（$N = 10$）直方图统计噪声过大与纯确定性 ODE 缺少逐周期振幅涨落的问题，代码库新增了：
1. **实时进度条与剩余时间预估（`tqdm` ETA）**：ODE 与 SDE 均按仿真小时数实时上报进度与速率（CLI 默认开启，可用 `--no-progress` 关闭）。
2. **乘性噪声 SDE 求解器（`solvers/sde.py`）**：与 ODE 共用同一 `CircadianNetwork.rhs(t, y)`，按光切换间断点分段执行 Itô 乘性噪声 Milstein / Euler–Maruyama 积分：
   $$dx_k = f_k(t, \vec{y})\,dt + \sigma_{\mathrm{mult}}\,x_k\,dW_k(t)$$
3. **大群体轨迹自动抽样绘制（`viz/plots.py`）**：$N > 12$ 时轨迹图等间隔抽画 10 条代表性神经元（同时叠加全群体 M/E 均值），周期直方图统计全部 $N$ 个振子。

### 4.1 实验对比结果（DD 分析窗：192–384 h）

| 实验组 | 规模与机制 | Run 目录 | DD 周期（均值 ± 标准差） | $R^{\mathrm{M}}$ | $R^{\mathrm{E}}$ | $R_{\mathrm{var}}$ |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| **100 神经元非耦合** | 40M+60E, ODE `timescale` (`cv=0.05`) | `results/uncoupled_100cell_timescale/20261202_v0--cfg-45661672` | $24.07 \pm 0.93\ \mathrm{h}$ | $0.132$ | $0.195$ | $0.030$ |
| **100 神经元耦合** | 40M+60E, ODE `nuclear_import` ($\kappa=1.5$) | `results/coupled_100cell_nuclear_import/20261202_v0--cfg-04d2fade` | $24.89 \pm 1.34\ \mathrm{h}$ | **$0.639$** | **$0.772$** | **$0.526$** |
| **50 神经元 SDE 非耦合** | 20M+30E, 全同细胞 + Milstein ($\sigma=0.03\ \mathrm{h}^{-1/2}$) | `results/uncoupled_50cell_sde_noise/20261202_v0--cfg-7f570a3f` | $24.24 \pm 0.50\ \mathrm{h}$ | $0.690$ | $0.759$ | $0.464$ |
| **50 神经元 SDE 耦合** | 20M+30E, 全同细胞 + Milstein ($\sigma=0.03$, `nuclear_import`) | `results/coupled_50cell_sde_noise/20261202_v0--cfg-9eec06ac` | $25.90 \pm 0.84\ \mathrm{h}$ | **$0.800$** | **$0.921$** | **$0.683$** |

### 4.2 物理观察

- **100 神经元大群体（[对比图](file:///d:/codefiles/python/circadian-clock/results/comparisons/20261202_100cell_uncoupled_vs_coupled/uncoupled_vs_coupled_comparison.png)）**：非耦合 DD 周期呈清晰的钟形分布（$21.7\text{–}26.8\ \mathrm{h}$），群体均值完全衰减（$R_{\mathrm{var}} = 0.030$）；开启 Dual PDF 耦合后呈现典型的 **Kuramoto 部分锁相（partial synchronization）**——约 70% 的振子塌缩至 $\sim 25.8\ \mathrm{h}$ 的高耸锁相峰，少数极快振子（$< 23\ \mathrm{h}$）落在 Arnold 舌外保持自由漂移，$R_{\mathrm{var}}$ 提升 18 倍至 $0.526$。
- **50 神经元乘性噪声 SDE（[对比图](file:///d:/codefiles/python/circadian-clock/results/comparisons/20261202_50cell_sde_uncoupled_vs_coupled/uncoupled_vs_coupled_comparison.png)）**：在 0 次非负截断（`clamp_count = 0`）下自然涌现了接近 Diambra & Malta (2012) Fig. 2 / Fig. 6 的逐周期振幅涨落（$c_i^{(N)}$ 峰值在 $1.6\text{–}2.9\ \mathrm{nM}$ 间随机起伏）与 DD 相位扩散；开启耦合后在持续随机噪声干扰下仍保持高 DD 同步度（$R^{\mathrm{M}} = 0.800, R^{\mathrm{E}} = 0.921, R_{\mathrm{var}} = 0.683$），且 M/E 反相静息膜电位维持稳定。

---

## 5. 电生理分析：膜电位 $V_i(t)$、阈上放电窗口与 xCEO 边界讨论

全部 7 组实验均已补充生成专用电生理分析图 `figures/electrophysiology_rmp_activity.png`（含全时段 RMP $V_i(t)$ 与阈上阴影、归一化放电率 $a_i(t)$ / 慢钙 $u_i(t)$ / PDFR $r^{\mathrm{PDF}}(t)$，以及 LD $\to$ DD 过渡期 48 h 放大视图），并在 `metrics.json` 中记录了量化电生理指标：

| 实验组 | LD 峰相 $\mathrm{ZT}_M / \mathrm{ZT}_E$ (h) | DD 均值 $V_{\mathrm{M}}$ 摆幅 (mV) | DD 均值 $V_{\mathrm{E}}$ 摆幅 (mV) | DD 阈上占空比 M / E | DD 电活动相位差 $\Delta^{\mathrm{ME,elec}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **10-cell Uncoupled** | $23.3 / 14.1$ | $[-64.2, -53.2]$ | $[-63.0, -51.3]$ | $37.0\% / 53.8\%$ | $-11.6\ \mathrm{h}$ |
| **10-cell Coupled (`nuclear_import`)** | $1.8 / 18.6$ | $[-64.2, -50.5]$ | $[-63.1, -51.1]$ | $40.8\% / 53.6\%$ | $+7.0\ \mathrm{h}$ |
| **10-cell Coupled (`tim_deg`)** | $0.1 / 15.8$ | $[-62.1, -54.2]$ | $[-61.4, -54.0]$ | $43.6\% / 48.6\%$ | $+7.4\ \mathrm{h}$ |
| **100-cell Uncoupled (ODE)** | $23.1 / 14.6$ | $[-61.0, -57.6]$ | $[-59.4, -55.1]$ | $37.3\% / 54.2\%$ | $+10.5\ \mathrm{h}$ |
| **100-cell Coupled (`nuclear_import`)** | $2.2 / 18.7$ | $[-63.1, -53.1]$ | $[-61.7, -51.8]$ | $39.7\% / 54.2\%$ | $+7.4\ \mathrm{h}$ |
| **50-cell Uncoupled (SDE)** | $23.2 / 14.9$ | $[-63.9, -54.2]$ | $[-62.3, -51.5]$ | $36.6\% / 54.7\%$ | $+8.8\ \mathrm{h}$ |
| **50-cell Coupled (SDE)** | $1.7 / 18.7$ | $[-63.6, -51.6]$ | $[-62.9, -50.9]$ | $42.3\% / 52.4\%$ | $+6.9\ \mathrm{h}$ |

### 关于“早晨密集 spike、傍晚平静”与 xCEO 必要性的机制界定（Tang et al., 2022；Flourakis et al., 2015）
- **不需要 xCEO 就能产生的现象**：依靠单细胞内禀 Bicycle 电导机制（$g^{\mathrm{Na}}/g^{\mathrm{K}}$ 反相摆动），静息膜电位在早晨（M 细胞）越过放电阈值 $V^{\mathrm{th}}$ 进入**高频率强直放电（tonic firing）**、傍晚超极化至阈值以下进入**静默态**——这在**不含 xCEO 输入的 DN1p 神经元**上已被膜片钳直接证实（Flourakis et al., 2015, Fig. 1B–C；Tang et al., 2022, fig. S5E–F）。我们的 v0 自洽小模型用慢包络 $V_i(t)$ + $a_i(t)$ 完整复现了这一“阈上密集放电窗口 vs 阈下平静窗口”及 M/E 反相。
- **v0 曲线上看不到单根毫秒级尖峰的原因**：v0 刻意做了时间尺度粗粒化（不积分毫秒级 Hodgkin–Huxley 脉冲），因此“spike 密集程度”体现在 $a_i(t) \in [0, 1]$ 与阈上阴影区，而不是把数万根 2 ms 尖峰画在 16 天坐标轴上。
- **真正必须有 xCEO 才能产生的现象（Tang et al., 2022, Figs. 4–5）**：
  1. **约 $0.3\ \mathrm{Hz}$（周期 ~3 秒）的节律性簇发放电（rhythmic bursting）**以及跨时钟神经元间的秒级同步簇发（沉默 xCEO 后簇发完全消失，只剩二元“强直放电 / 静默”）；
  2. **s-LNv / l-LNv / LNd 在 DD 下维持 RMP 节律与 PDF 周期性分泌的持续性**（Tang et al., 2022 发现沉默 xCEO 后，这些接收 xCEO 输入的侧部神经元在 DD 下不仅失去簇发，连昼夜 RMP 节律和 PDF 循环也会衰减）。


