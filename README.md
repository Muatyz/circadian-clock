# circadian-clock

果蝇（*Drosophila*）昼夜节律神经元网络的多尺度电–分子耦合动力学代码库（基于 `llm/Model.md` v0 蓝本实现）。

## 目录结构

```text
circadian-clock/
├── configs/                # 实验与基准参数配置（YAML，支持 extends 继承）
│   ├── base/               # 公共基准配置
│   └── experiments/        # 独立实验配置
├── src/circadian_clock/    # 核心解耦包
│   ├── clocks/             # 10D Leloup & Goldbeter (1998) PER-TIM 分子钟
│   ├── activity/           # Bicycle 静息膜电位、放电率与慢 Ca2+ 信使
│   ├── coupling/           # N_M 归一化 Dual PDF 释放/清除/受体占据与突触矩阵
│   ├── protocols/          # 精确分段光周期协议（DD / LD / LL / LD_to_DD）
│   ├── model/              # 全网络状态布局与统一 rhs(t, y)
│   ├── solvers/            # 间断点安全分段 ODE 求解器
│   ├── analysis/           # 周期、Kuramoto 同步度 R^M/R^E、相位差与 R_var 诊断
│   ├── viz/                # 纯解耦绘图模块（仅消费结构化结果文件）
│   ├── runner.py           # 非覆盖式实验运行管理
│   └── cli.py              # 命令行入口
├── tests/                  # 单细胞基准、LD 同步、N_M 归一化与管线测试
├── docs/                   # 实验设计、参数校准与结果解读
└── results/                # 实验产物（按 <experiment>/<run_id>/ 隔离存放）
```

## 快速上手（Windows CMD）

本项目使用 `uv` 管理根目录 `.venv`（Python 3.12），请勿直接使用 `pip install`。

### 1. 同步虚拟环境

```cmd
uv sync
```

### 2. 运行基准与不变量测试

```cmd
uv run pytest
```

### 3. 运行完整实验（仿真 → 分析 → 绘图）

每次运行自动创建独立目录 `results\<experiment>\<YYYYMMDD>_<tag>--cfg-<hash>\`，不会覆盖已有结果，并实时显示进度条与剩余时间预估（ETA，可加 `--no-progress` 关闭）：

```cmd
:: 10 神经元基线对照（4M + 6E）
uv run circadian-clock run --config configs\experiments\uncoupled_10cell_ld_dd.yaml --tag v0
uv run circadian-clock run --config configs\experiments\coupled_10cell_nuclear_import.yaml --tag v0
uv run circadian-clock run --config configs\experiments\coupled_10cell_tim_deg.yaml --tag v0

:: 100 神经元大群体（40M + 60E，Gonze 风格时间尺度异质性）
uv run circadian-clock run --config configs\experiments\uncoupled_100cell_timescale.yaml --tag v0
uv run circadian-clock run --config configs\experiments\coupled_100cell_nuclear_import.yaml --tag v0

:: 50 神经元乘性分子噪声 SDE（20M + 30E，Diambra 风格 Milstein 积分）
uv run circadian-clock run --config configs\experiments\uncoupled_50cell_sde_noise.yaml --tag v0
uv run circadian-clock run --config configs\experiments\coupled_50cell_sde_noise.yaml --tag v0
```

### 4. 解耦运行单阶段（仅仿真 / 仅重算指标 / 仅重绘图）

```cmd
uv run circadian-clock simulate --config configs\experiments\uncoupled_10cell_ld_dd.yaml --tag sim_only
uv run circadian-clock analyze --run results\uncoupled_10cell_ld_dd\<run_id>
uv run circadian-clock plot --run results\uncoupled_10cell_ld_dd\<run_id>
```

### 5. 生成非耦合 vs 耦合 2×2 对比图

```cmd
uv run circadian-clock compare ^
  --uncoupled results\uncoupled_10cell_ld_dd\<uncoupled_run_id> ^
  --coupled results\coupled_10cell_nuclear_import\<coupled_run_id> ^
  --out results\comparisons\uncoupled_vs_coupled
```

## 相关文档

- 建模约束与代码规范：`AGENTS.md`
- 数学模型蓝本：`llm/Model.md`
- 初期基准校验与 10 神经元实验记录：`docs/initial_experiments.md`
