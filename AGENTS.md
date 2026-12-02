# Agent Coding 规范

本文档约束 AI Agent 在 `circadian-clock` 代码库中的长期开发行为。本项目是可维护、可复用、结果可追溯的生物钟多尺度动力学科研代码库，不是一组一次性绘图脚本。

## 0. 文档职责

- `AGENTS.md`：全仓库稳定约束。
- `.agents/skills/circadian-clock/SKILL.md`：生物钟文献、实验与分析工作流（获得用户确认后才能修改）。
- `Model.md`（及蓝本 `llm/Model.md`）：模型方程、物理量纲与机制假说的单一数学事实来源。
- `TODO`：当前实验、图像与阶段目标。
- `README.md`：快速上手与 Windows CMD 命令速查，不堆砌研究思路与公式推导。
- `docs/`：实验设计说明、参数校准记录与结果解读。

## 1. 优先复用与模块解耦

- 禁止为单张图或单次复现创建 `figure_*.py`、`reproduce_*.py` 等一次性脚本。
- 数据流严格解耦：
  `config (YAML) -> simulate (ODE/SDE) -> structured results (arrays.npz + manifest) -> analyze (metrics.json) -> visualize (figures/)`
- 可视化模块只消费结构化结果文件，不负责重新仿真或重新定义物理指标。
- 仿真、分岔分析、相平面与 PRC 必须派生自同一份模型右端函数 `rhs(t, y)`。

## 2. 物理量纲、可复现性与不覆盖原则

- 全库时间单位统一为小时（`h`），分子钟浓度为 `nM`，膜电导为 `nS`，电流为 `pA`，膜电位为 `mV`。
- 每次正式实验运行写入独立目录 `results/<experiment>/<run_id>/`，保存完整 `resolved_config.yaml`、`manifest.json`、仿真轨迹 `arrays.npz`、诊断指标 `metrics.json` 及图表 `figures/`；禁止静默覆盖既有运行。
- 临时探索脚本统一放入 `temp/`，不得污染 `src/` 或仓库根目录。

## 3. 环境与验证标准

- 使用根目录 `.venv`（由 `uv` 管理，Python 3.12），不执行 `pip install`，统一通过 `uv run` 执行命令。
- 涉及核心动力学方程修改时，必须通过单细胞基准与物理不变量测试（如 Leloup & Goldbeter 1998 基准周期、浓度非负性、$N_{\mathrm{M}}$ 归一化不变性）。
