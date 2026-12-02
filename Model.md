# 电–分子双向耦合最简动力学模型

## 0. 生物化学基础机制与约定

### 0.1 研究目标与四条通路的生理生化机制
本文档定义 `circadian-clock` 代码库第一阶段（Baseline v0）的单一数学事实来源。模型以果蝇主时钟网络中的 **Morning 细胞（表达 PDF 的 s-LNv）** 与 **Evening 细胞（LNd / 第 5 个 s-LNv）** 为最小生理原型，在**不做相位约化、完整保留分子钟振幅与相位动力学**的前提下，显式构建四条跨尺度相互作用通路。各通路的具体生物化学与电生理过程如下：

#### 通路 1：分子钟 $\to$ 电活动（Clock $\to$ Electrical Activity，Bicycle 膜兴奋性调控）

> **单调性因果链（严格按偏导符号标注：$\to$ 表示正单调 $\displaystyle\frac{\partial B}{\partial A}>0$，$\dashv$ 表示负单调 $\displaystyle\frac{\partial B}{\partial A}<0$）**：
> $$\begin{aligned}
> \text{M 细胞（晨峰）}:&\quad \begin{cases} c_i^{(N)}\uparrow \;\xrightarrow{\text{NLF-1 / NA}}\; g_i^{\mathrm{Na}}\uparrow \;\to\; V_i\uparrow \;\to\; a_i\uparrow \\ c_i^{(N)}\uparrow \;\dashv\; g_i^{\mathrm{K}}\downarrow \;\dashv\; V_i\uparrow \;\to\; a_i\uparrow \end{cases} \\
> \text{E 细胞（暮峰）}:&\quad \begin{cases} c_i^{(N)}\downarrow \;\overset{F_-}{\dashv}\; g_i^{\mathrm{Na}}\uparrow \;\to\; V_i\uparrow \;\to\; a_i\uparrow \\ c_i^{(N)}\downarrow \;\xrightarrow{F_+}\; g_i^{\mathrm{K}}\downarrow \;\dashv\; V_i\uparrow \;\to\; a_i\uparrow \end{cases}
> \end{aligned}$$

1. **核心分子钟驱动下游通道及其辅助因子表达**：细胞核内 `CLK`/`CYC` 与 `PER`/`TIM` 负反馈环路的昼夜振荡，直接或间接调控离子通道及其膜定位因子的节律性表达与翻译后修饰（Allen et al., 2017）。
   - `NLF-1`（NCA localization factor 1）：受分子钟调控的膜定位辅助因子，负责将钠漏通道 `NA` 运送并锚定至神经元质膜（Flourakis et al., 2015；Allen et al., 2017, p. 8）。
2. **活跃相去极化驱动（$\mathrm{Na}^+$ 漏电导升高）**：在神经元的活跃时段（M 细胞 s-LNv 为黎明/晨间，E 细胞 LNd 为黄昏/傍晚），质膜上钠漏通道 `NA`（果蝇 `narrow abdomen`，哺乳动物同源物 `NALCN`）的有效电导 $g_i^{\mathrm{Na}}$ 升高。
   - `NA` / `NALCN`：电压不敏感的非选择性阳离子/钠漏通道，在静息膜电位附近产生持续内向去极化电流，将静息膜电位 $V_i$ 推向 $E^{\mathrm{Na}}$ 并拉近放电阈值（Flourakis et al., 2015；Allen et al., 2017, p. 2）。
3. **静息相超极化沉默（$\mathrm{K}^+$ 漏电导反相升高）**：与 $g_i^{\mathrm{Na}}$ 反相，在静息时段（如 M 细胞夜晚），外向静息钾电导 $g_i^{\mathrm{K}}$ 升高，使膜电位超极化拉向 $E^{\mathrm{K}}$，降低膜兴奋性并抑制自发放电——构成“自行车双踏板”机制（Bicycle model，Flourakis et al., 2015）。
   - 涉及的主要钾通道与调控因子：维持全电压区间背景外向电流的双孔域钾漏通道 `K2P`（如 `TASK`/`TREK` 家族）、介导夜间持续外向电流与复极化的钙激活大电导钾通道 `BK`（果蝇 `slowpoke`），以及果蝇 LNv 中受时钟调控的电压门控钾通道 `Shaw`/`Shal` 与泛素连接酶调控轴 `Tango10`/`CUL3`（Allen et al., 2017, pp. 3–4, 7–8）。
4. **静息膜电位门控放电模式与 M/E 亚群反相分化**：当 $V_i$ 高于阈值 $V_i^{\mathrm{th}}$ 时，细胞进入高兴奋期（表现为簇发放电叠加簇间持续 tonic firing）；低于阈值时转为低频放电或阈下波动（Tang et al., 2022, Fig. 5 & p. 8）。尽管 M 与 E 细胞的核心 `PER`/`TIM` 分子钟几乎同相，但二者的静息膜电位与胞内 $\mathrm{Ca}^{2+}$ 峰值呈反相（M 晨峰、E 暮峰；Liang et al., 2016；Tang et al., 2022, Fig. 5C），在模型中抽象为 M/E 不同的时钟–电导读出极性 $\mathcal{G}_i^{\mathrm{Na}}, \mathcal{G}_i^{\mathrm{K}}$。

#### 通路 2：电活动 $\to$ 分子钟（Electrical Activity $\to$ Molecular Clock，钙/cAMP 胞内反馈）

> **单调性因果链**：
> $$a_i\uparrow \;\xrightarrow{\text{VGCC}}\; u_i\uparrow\ \bigl([\mathrm{Ca}^{2+}]_i\bigr) \;\xrightarrow{\text{CaM / CaMKII / AC}}\; \theta_i^{u} = \frac{u_{i}}{K^{u}+u_{i}}\uparrow \;\xrightarrow{\text{CLK/CYC 共激活}}\; \tilde{v}_i^{s,p},\,\tilde{v}_i^{s,t}\uparrow \;\to\; m_i^{p},\,m_i^{t}\uparrow$$

1. **动作电位与膜去极化触发胞外 $\mathrm{Ca}^{2+}$ 内流**：静息膜电位去极化与动作电位发放激活质膜上的电压门控钙通道 `VGCC`（尤其是 L 型钙通道 `L-type Ca2+ channels`），胞外 $\mathrm{Ca}^{2+}$ 顺电化学梯度涌入细胞质，使胞内游离钙 $[\mathrm{Ca}^{2+}]_i$ 的时间平均水平随放电率 $a_i$ 升高（Allen et al., 2017, pp. 5–6）。
   - 注：部分时钟神经元胞体还存在由内质网 `IP3` 受体（`Itpr`）介导的内钙库释放（Klose et al., 2021；Allen et al., 2017, p. 5），v0 暂合并为与放电率耦合的慢钙信使 $u_i(t)$。
2. **$\mathrm{Ca}^{2+}$ 激活胞内激酶与第二信使级联**：胞内 $\mathrm{Ca}^{2+}$ 结合并激活多条胞质信号通路（Allen et al., 2017, pp. 5–7, Fig. 1）：
   - `CaM`（钙调蛋白）与 `CaMKII`（钙/钙调蛋白依赖性蛋白激酶 II）：果蝇起搏神经元中缓冲胞内 $\mathrm{Ca}^{2+}$ 或抑制 `CaM`/`CaMKII` 会使自由运行周期延长超过 $3\ \mathrm{h}$（Harrisingh et al., 2007）；
   - 钙敏感型腺苷酸环化酶 `AC`（如 `AC1` / `AC3` / `AC8`）：受 $\mathrm{Ca}^{2+}$–`CaM` 与 $G_{s\alpha}$ 协同激活，催化生成 `cAMP`，在细胞膜附近充当电活动与神经肽 GPCR 信号的重合检测器（coincidence detector，Allen et al., 2017, p. 6）；
   - 下游激酶 `PKA`（蛋白激酶 A）与 `MAPK`（丝裂原活化蛋白激酶）进一步将信号向细胞核传导。
3. **核内时钟基因转录/修饰调控（果蝇具体靶点尚具开放性）**：
   - 哺乳动物 SCN 中已明确 $\mathrm{Ca}^{2+}/\mathrm{cAMP} \to$ 磷酸化激活转录因子 `CREB` $\to$ 结合启动子 `CRE` 元件直接诱导 *Per* 基因转录（Allen et al., 2017, p. 6）；
   - 果蝇中，人为过度兴奋或沉默能整体移动起搏神经元日转录组相位且该效应依赖 `CLK`/`CYC`（Mizrak et al., 2012；果蝇 `CREB2` 亦与核心时钟互作，Helfrich-Förster & Reinhard, 2025, p. 8），但电沉默导致停振（Nitabach et al., 2002）vs 成虫期沉默不停振（Depetris-Chauvin et al., 2011）的精确分子步骤尚未完全定论。因此 v0 用一阶慢滤波 $u_i(t)$ 刻画胞内钙/第二信使积分，并以调制 *per*/*tim* 转录速率（参数 $\beta_i^{A}$）作为首选可检验假说（F1），同时通过 Regime A/B 区分调节型与维持型工作点。

#### 通路 3：电活动 $\to$ 电活动（Electrical Activity $\to$ Electrical Activity，快突触与慢肽能双层）

> **单调性因果链**：
> $$\begin{aligned}
> \text{3a 兴奋性突触}:&\quad a_j\uparrow \;\xrightarrow{\text{ACh / nAChR}\ (W_{ij}^{\mathrm{syn}}>0)}\; I_i^{\mathrm{syn}}\uparrow \;\to\; V_i\uparrow \;\to\; a_i\uparrow \\
> \text{3a 抑制性突触}:&\quad a_j\uparrow \;\overset{\text{Glu / Gly}\ (W_{ij}^{\mathrm{syn}}<0)}{\dashv}\; I_i^{\mathrm{syn}}\downarrow \;\to\; V_i\downarrow \;\to\; a_i\downarrow \\
> \text{3b 肽能急性兴奋}:&\quad a_j\uparrow\ (j\in\mathcal{I}_{\mathrm{M}}) \;\xrightarrow{\text{DCV}}\; p_j^{\mathrm{PDF}}\uparrow \;\to\; \ell_i\uparrow \;\xrightarrow{\text{PDFR / cAMP}}\; r_i^{\mathrm{PDF}}\uparrow \;\xrightarrow{\text{CNG / HCN (绕过 PKA)}}\; I_i^{\mathrm{PDF}}\uparrow \;\to\; V_i\uparrow \;\to\; a_i\uparrow
> \end{aligned}$$

该通路包含时间尺度与解剖基础截然不同的两条子路径：
- **子通路 3a：经典化学突触快传递（毫秒–秒级，对应 $\displaystyle I_i^{\mathrm{syn}} = \sum_{j=1}^{N} W_{ij}^{\mathrm{syn}} a_j$）**
  1. 突触前动作电位触发轴突末梢钙内流，促使小透明突触囊泡融合释放经典神经递质，跨突触间隙结合突触后离子型或代谢型受体，直接改变突触后膜电流（Helfrich-Förster & Reinhard, 2025, p. 5）：
     - `ACh`（乙酰胆碱）：多数外侧时钟神经元（LN）释放，作用于烟碱型受体 `nAChR` 产生快速**兴奋性**突触后电流（$W_{ij}^{\mathrm{syn}} > 0$）；
     - `Glu`（谷氨酸）：大多数背侧神经元（DN）释放，经抑制性谷氨酸受体对 LN 产生**抑制性**作用（$W_{ij}^{\mathrm{syn}} < 0$）；
     - `Gly`（甘氨酸）：s-LNv 向部分 DN 传递的**抑制性**递质（$W_{ij}^{\mathrm{syn}} < 0$）。
  2. **连接组约束**：hemibrain 与 FlyWire 连接组证实 s-LNv（M）与 LNd（E）之间缺乏直接化学突触（Helfrich-Förster & Reinhard, 2025, Fig. 4），故最简 M–E 网络中跨群权重为零，快突触接口为后续引入 DN1 等背侧枢纽保留。
- **子通路 3b：PDF 旁分泌急性电兴奋（秒–分钟级，对应 $I_i^{\mathrm{PDF}} = \gamma_i^{\mathrm{elec}} r_i^{\mathrm{PDF}}$，即 Dual PDF 的 PKA 非依赖分支）**
  1. M 细胞（s-LNv）放电触发钙内流，促使致密芯囊泡 `DCV`（dense-core vesicles）向胞外释放神经肽 `PDF`（Pigment-Dispersing Factor），经容积扩散结合靶细胞膜上的 G 蛋白偶联受体 `PDFR`（GPCR）；
  2. 活化的 `PDFR` 经刺激性 G 蛋白 $G_{s\alpha}$ 激活膜结合腺苷酸环化酶 `AC`（不同时钟亚群分别偶联 `AC3` 或 `AC8`，Allen et al., 2017, p. 7），迅速升高胞内 `cAMP` 浓度；
  3. 升高的 `cAMP` **绕过蛋白激酶 A（PKA 非依赖）**，直接激活靶细胞膜上对 `TTX` 不敏感、依赖胞外 $\mathrm{Na}^+$ 的内向阳离子电流——候选通道为环核苷酸门控通道 `CNG`（Seluzicki et al., 2014, Figs. 10–13）及超极化激活环核苷酸门控通道 `HCN`（果蝇 `Ih`，在 s-LNv 中亦支持簇发放电与定时 PDF 释放，Helfrich-Förster & Reinhard, 2025, p. 8）；
  4. 阳离子内流直接引起靶细胞静息膜电位急性去极化（DN1p 实测约 $+9\text{–}11\ \mathrm{mV}$）、瞬时放电频率升高及胞内 $\mathrm{Ca}^{2+}$ 上升（Seluzicki et al., 2014, Figs. 9–11）。

#### 通路 4：分子钟 $\to$（经电活动与神经肽）$\to$ 分子钟（Dual PDF 的 PKA 依赖分支与光照拮抗）

> **单调性因果链（PDF–PKA 稳定化 vs 蓝光 CRY–JET 降解在 TIM 节点上的拮抗）**：
> $$\begin{aligned}
> \text{PDF–PKA 支路}:&\quad c_j^{(N)}\uparrow\ (\mathrm{M}) \;\xrightarrow{\text{通路 1}}\; a_j\uparrow \;\xrightarrow{\text{DCV}}\; p_j^{\mathrm{PDF}}\uparrow \;\xrightarrow{\text{PDFR / cAMP}}\; r_i^{\mathrm{PDF}}\uparrow \;\overset{\text{PKA}}{\dashv}\; \tilde{v}_i^{d,t}\downarrow \;\dashv\; t_i^{(2)}\uparrow \;\to\; c_i,\,c_i^{(N)}\uparrow \;\dashv\; m_i^{p},\,m_i^{t}\downarrow \\
> \text{蓝光 CRY 支路}:&\quad L(t)\uparrow \;\xrightarrow{\text{CRY / JET}}\; \tilde{v}_i^{d,t}\uparrow \;\dashv\; t_i^{(2)}\downarrow \;\to\; c_i,\,c_i^{(N)}\downarrow \;\overset{\text{解除阻遏}}{\dashv}\; m_i^{p},\,m_i^{t}\uparrow
> \end{aligned}$$

分子钟之间并不直接物理接触，而是经由“发送端分子钟 $\to$ 发送端电活动与肽释放 $\to$ 胞外扩散 $\to$ 接收端信号转导 $\to$ 接收端分子钟”完成跨细胞闭合：
1. **发送端节律性 PDF 分泌与胞外清除**：M 细胞（s-LNv）分子钟经通路 1 在晨间驱动膜去极化与放电率升高，钙内流触发轴突末梢（背侧原脑 SLP/SMP 区）致密芯囊泡 `DCV` 释放 `PDF`；胞外 `PDF` 同时因扩散稀释与胞外肽酶作用被清除（对应模块四 $\dot{p}_j^{\mathrm{PDF}} = \mathcal{R}_j - \beta^{\mathrm{PDF}} p_j^{\mathrm{PDF}}$）。
   - 注：实验表明 s-LNv 胞体（依赖 `IP3`/内质网）与末梢（依赖胞外 $\mathrm{Ca}^{2+}$）的释放时间窗存在分离（Klose et al., 2021, 2026），v0 先以单一有效通量 $\mathcal{R}_j^{(0)} = k_j^{\mathrm{rel}} a_j$ 刻画。
2. **靶细胞 `PDFR` $\to G_{s\alpha} \to$ `AC` $\to$ `cAMP` 上游共享与分叉**：胞外 `PDF` 同时作用于表达 `PDFR` 的 M 细胞自身（s-LNv 互耦合）和下游 E 细胞（LNd / 5th s-LNv），提升胞内 `cAMP`；信号在 `cAMP` 节点处一分为二，一支走通路 3b 的 `CNG`/`HCN` 急性电兴奋，另一支走本通路的 `PKA` 慢时钟重置（Seluzicki et al., 2014, Fig. 13）。
3. **`cAMP` 激活蛋白激酶 A（`PKA`）**：
   - `PKA`（Protein Kinase A）：由调节亚基（`PKA-R1`、`PKA-R2`）与催化亚基（`PKA-C1`）构成的全酶；`cAMP` 结合调节亚基后释放具活性的催化亚基去磷酸化靶蛋白（Seluzicki et al., 2014, p. 3）；
   - **接收端时钟门控**：靶细胞中 `PKA-C1`/`R1`/`R2` 转录本自身受接收细胞分子钟调控（白昼 ZT4 达峰，`per^01` 突变体中节律消失，Seluzicki et al., 2014, Fig. 3E–G），使接收灵敏度亦具日节律（v0 基线暂取常数，预留门控扩展位）。
4. **`PKA` 在翻译后水平稳定核心时钟蛋白 `TIM`（及 `PER`）**：
   - 活化的 `PKA` 直接磷酸化并稳定胞质/核外 `TIM` 蛋白（`TIM` 含多个经典 PKA 磷酸化位点；在缺失 `PER` 的 `per^01` 背景下，PDF 神经元时钟救赎或抑制 PKA 仍可大幅改变靶细胞 `TIM` 丰度，却不显著改变 `CLK`/`CYC` 直接靶标 `PDP1e`，证明其作用点在 `TIM` 稳定性而非转录激活；Seluzicki et al., 2014, Figs. 4–7 & p. 13）；
   - 另有独立证据表明 `PDF`/`cAMP`/`PKA` 亦可稳定 `PER`（Li et al., 2014）。
5. **与环境蓝光（`CRY`–`JET`）在 `TIM` 降解节点上的拮抗汇合**：
   - 蓝光激活细胞内光感受蛋白 `CRY`（Cryptochrome），活化的 `CRY` 结合 `TIM` 并招募 F-box 泛素连接酶 `JET`（Jetlag），标记 `TIM` 经蛋白酶体快速降解（Dubowy & Sehgal, 2017, Sec. 4.1；Leloup & Goldbeter, 1998）；
   - 由此，`TIM` 成为整合细胞内源节律（`CLK`/`CYC` 转录）、环境授时信号（`CRY`/`JET` 加速降解）与网络通信信号（`PDF`–`PKA` 抑制降解）的共同枢纽——在模型中精确对应有效降解率 $\tilde{v}_i^{d,t}(t)$ 的分子与分母拮抗，进而重塑靶细胞 `PER`–`TIM` 复合物的积累速度、入核时机与锁相相位（在 E 细胞中表现为延迟相位与拉长周期；Helfrich-Förster & Reinhard, 2025, p. 8）。

### 0.2 v0 模型的显式简化边界（暂不纳入的模块）
为保证最简模型参数可辨识、物理机制透明，以下过程在 v0 中显式排除，仅预留接口供后续版本（v1+）扩展：
- **不显式积分毫秒级动作电位**：不在 24 h 尺度直接求解 Hodgkin–Huxley 脉冲方程，电活动采用簇发周期平均后的慢包络放电率描述；
- **不显式引入秒级 xCEO 超昼夜振荡器与冗余常数偏置**：xCEO 是频率约 $0.3\ \mathrm{Hz}$（周期约 $3\ \mathrm{s}$）、无 24 h 节律的钟外快电振荡器（Tang et al., 2022）。在小时尺度的平均率模型中，恒定背景输入与放电阈值 $V_i^{\mathrm{th}}$ 数学简并；而秒级簇发波形对囊泡分泌的非线性平均效应留待快慢耦合扩展时专门引入；
- **不拆分胞体/末梢双钙库与囊泡耗竭状态**：先采用线性放电驱动的神经肽释放基线，但保留一般释放通量接口 $\mathcal{R}_j(a_j, \vec{x}_j)$ 以备后续对接区室特异性分泌数据（Klose et al., 2021, 2026）；
- **不引入第二转录反馈环（VRI / PDP1 / CWO）**：单细胞核心仅保留产生约 24 h 极限环所必需的 PER–TIM 负反馈环；
- **基线方程不引入人为突变体开关**：本文档正文方程仅描述野生型（WT）生理动力学；基因敲除、电沉默（Kir2.1）、钙缓冲及光照脉冲均归入第 6 节的外部仿真协议（Simulation Protocols）。

### 0.3 符号排版与机制溯源标签约定
- **符号分层约定**：
  - 所有分子浓度变量统一用**小写字母**表示；
  - **神经元指标 $i$（或 $j,\, ij$）永远直接放在下标**，避免将多种属性同时挤入下标；
  - 与分子类型（$p, t, N, \mathrm{PDF}$）、磷酸化态（$(0), (1), (2)$）、离子通道（$\mathrm{Na}, \mathrm{K}$）及信号通路（$L, A, \mathrm{PKA}, \mathrm{syn}, \mathrm{elec}$）相关的标识统一移至**上标**；
  - 状态矢量统一使用 $\vec{x}_i$ 表示。
- **机制溯源标签约定**：
  - **`[Fact]`**：实验文献直接证实或经典模型原文已确立的机制与定量关系；
  - **`[Approx-v0]`**：v0 阶段为实现跨时间尺度降维或最小化参数所作的数学近似（附后续升级路径）；
  - **`[Hyp]`**：文献存在多种候选路径或尚无定论、在模型中作为可检验/可替换假说实现的部分。

---

## 1. 符号约定

### 1.1 全局索引与时间符号定义
在引入任何模块方程前，统一规定全系统的基本索引与集合符号：
- $t$：系统演化时间（全模型统一单位：$\mathrm{h}$；不带上下标，与带神经元下标和态上标的 TIM 蛋白浓度 $t_i^{(0)}, t_i^{(1)}, t_i^{(2)}$ 严格区分）；
- $N$：模型中包含的时钟神经元总数（无量纲正整数）；
- $i, j \in \{1, 2, \dots, N\}$：神经元个体指标（通常以 $i$ 表示接收/当前细胞，$j$ 表示发送/突触前细胞）；
- $\tau_i \in \{\mathrm{M}, \mathrm{E}\}$：神经元 $i$ 所属的功能细胞亚群标签，$\mathrm{M}$ 代表表达并分泌 PDF 的晨间细胞（s-LNv），$\mathrm{E}$ 代表不分泌 PDF 的傍晚细胞（LNd / 5th s-LNv）；
- $\mathcal{I}_{\mathrm{M}} = \{i \mid \tau_i = \mathrm{M}\}$ 与 $\mathcal{I}_{\mathrm{E}} = \{i \mid \tau_i = \mathrm{E}\}$：分别为 M 细胞与 E 细胞的指标集合，其神经元数量分别记为 $N_{\mathrm{M}} = |\mathcal{I}_{\mathrm{M}}|$ 与 $N_{\mathrm{E}} = |\mathcal{I}_{\mathrm{E}}|$，满足 $N = N_{\mathrm{M}} + N_{\mathrm{E}}$。

### 1.2 两级最小网络原型
由于 s-LNv（M）与 LNd（E）之间缺乏直接双向化学突触（Helfrich-Förster & Reinhard, 2025），且仅 M 细胞分泌 PDF，模型区分两个递进原型：
- **Prototype A（`1M + 1E`，$N_{\mathrm{M}} = 1, N_{\mathrm{E}} = 1$，共 25 维 ODE）**：最小闭环验证系统。有效耦合拓扑包含 $\mathrm{M} \circlearrowleft$（PDF 自分泌反馈）与 $\mathrm{M} \to \mathrm{E}$（PDF 旁分泌单向驱动），用于检验单细胞电–分子闭环、PDF 双分支传导以及 M 对 E 的单向相位牵引。
- **Prototype B（`2M + 1E`，$N_{\mathrm{M}} = 2, N_{\mathrm{E}} = 1$，共 38 维 ODE；可自然推广至一般 $N_{\mathrm{M}} + N_{\mathrm{E}}$）**：最小互同步科研原型。两个具有不同内禀周期的 M 细胞通过共享胞外 PDF 形成双向互耦合（$\mathrm{M}_1 \leftrightarrow \mathrm{M}_2$），用于研究异质起搏器群体的自发同步及其对下游 E 细胞的协同锁相。
  > `[Fact]` 生物学说明：真实果蝇脑内 $\mathrm{E} \to \mathrm{M}$ 的反向反馈并非直接突触，主要经背侧神经元（如 $\mathrm{E} \to \mathrm{DN1a/p} \to \mathrm{M}$ 的谷氨酸或神经肽 CCHa1/CNMa 通路）间接闭合（Helfrich-Förster & Reinhard, 2025, Sec. 3.3）。因此不含 DN1 的侧部神经元最简子网天然呈 $\mathrm{M} \to \mathrm{E}$ 前馈结构。

### 1.3 单细胞状态变量与跨模块信号流总览
每个神经元 $i$ 包含分子钟状态矢量 $\vec{x}_i \in \mathbb{R}_{\ge 0}^{10}$、归一化慢包络放电率 $a_i \in [0, 1]$、胞内慢钙信使 $u_i \in [0, 1]$，以及（仅当 $i \in \mathcal{I}_{\mathrm{M}}$ 时）其贡献的胞外 PDF 浓度 $p_i^{\mathrm{PDF}} \ge 0$：

![果蝇 M/E 时钟神经元多尺度电–分子耦合网络架构](../docs/figures/model_coupling_architecture.png)

---

## 2. 模块一：单细胞 PER–TIM 分子钟核心

### 2.1 状态变量、内禀参数与跨模块输入符号定义

**（1）单细胞 10 维分子钟状态变量（全部小写，单位均为 $\mathrm{nM}$，相对于全细胞体积定义）：**
- $m_i^{p}(t),\, m_i^{t}(t)$：神经元 $i$ 胞质中 *per* 基因与 *tim* 基因的 mRNA 浓度（$\mathrm{nM}$）；
- $p_i^{(0)}(t),\, p_i^{(1)}(t),\, p_i^{(2)}(t)$：神经元 $i$ 胞质中未磷酸化、单磷酸化、双磷酸化的 PER 蛋白浓度（$\mathrm{nM}$）；
- $t_i^{(0)}(t),\, t_i^{(1)}(t),\, t_i^{(2)}(t)$：神经元 $i$ 胞质中未磷酸化、单磷酸化、双磷酸化的 TIM 蛋白浓度（$\mathrm{nM}$）；
- $c_i(t),\, c_{i}^{(N)}(t)$：神经元 $i$ 胞质内与细胞核内的 PER–TIM 异源二聚体复合物浓度（$\mathrm{nM}$）；
- $\vec{x}_i(t) = \bigl(m_i^{p},\, p_i^{(0)},\, p_i^{(1)},\, p_i^{(2)},\, m_i^{t},\, t_i^{(0)},\, t_i^{(1)},\, t_i^{(2)},\, c_i,\, c_{i}^{(N)}\bigr)^\top$：神经元 $i$ 的分子钟状态矢量；
- $p_i^{\mathrm{tot}}(t),\, t_i^{\mathrm{tot}}(t)$：神经元 $i$ 内总 PER 蛋白与总 TIM 蛋白浓度（$\mathrm{nM}$，非守恒派生观测量）。

**（2）单细胞内禀生化动力学参数：**
- $v_i^{s,p},\, v_i^{s,t}$：无核内阻遏且无电活动增益时，*per* 与 *tim* mRNA 的基础最大合成（转录）速率（$\mathrm{nM\cdot h^{-1}}$）；
- $K^{I,p},\, K^{I,t}$：核内复合物 $c_{i}^{(N)}$ 阻遏 *per* 与 *tim* 转录的半抑制阈值浓度（$\mathrm{nM}$）；
- $n$：转录阻遏 Hill 函数的协同系数（无量纲）；
- $v_i^{m,p},\, v_i^{m,t}$：*per* 与 *tim* mRNA 特异性酶促降解的最大速率（$\mathrm{nM\cdot h^{-1}}$）；
- $K^{m,p},\, K^{m,t}$：*per* 与 *tim* mRNA 酶促降解的米氏常数（$\mathrm{nM}$）；
- $k_i^{s,p},\, k_i^{s,t}$：分别以 $m_i^{p}$ 和 $m_i^{t}$ 为模板合成 $p_i^{(0)}$ 和 $t_i^{(0)}$ 的表观一阶翻译速率常数（$\mathrm{h^{-1}}$）；
- $V_1^{p},\, V_3^{p}$ 与 $K_1^{p},\, K_3^{p}$：催化 $p_i^{(0)} \to p_i^{(1)}$ 与 $p_i^{(1)} \to p_i^{(2)}$ 磷酸化正向步骤的激酶最大速率（$\mathrm{nM\cdot h^{-1}}$）与米氏常数（$\mathrm{nM}$）；
- $V_2^{p},\, V_4^{p}$ 与 $K_2^{p},\, K_4^{p}$：催化 $p_i^{(1)} \to p_i^{(0)}$ 与 $p_i^{(2)} \to p_i^{(1)}$ 去磷酸化反向步骤的磷酸酶最大速率（$\mathrm{nM\cdot h^{-1}}$）与米氏常数（$\mathrm{nM}$）；
- $V_1^{t},\, V_3^{t}$ 与 $K_1^{t},\, K_3^{t}$：催化 $t_i^{(0)} \to t_i^{(1)}$ 与 $t_i^{(1)} \to t_i^{(2)}$ 磷酸化正向步骤的激酶最大速率（$\mathrm{nM\cdot h^{-1}}$）与米氏常数（$\mathrm{nM}$）；
- $V_2^{t},\, V_4^{t}$ 与 $K_2^{t},\, K_4^{t}$：催化 $t_i^{(1)} \to t_i^{(0)}$ 与 $t_i^{(2)} \to t_i^{(1)}$ 去磷酸化反向步骤的磷酸酶最大速率（$\mathrm{nM\cdot h^{-1}}$）与米氏常数（$\mathrm{nM}$）；
- $v_i^{d,p},\, v_i^{d,t}$：暗态且无 PDF 输入时，双磷酸化单体 $p_i^{(2)}$ 与 $t_i^{(2)}$ 特异性酶促降解的基础最大速率（$\mathrm{nM\cdot h^{-1}}$）；
- $K^{d,p},\, K^{d,t}$：$p_i^{(2)}$ 与 $t_i^{(2)}$ 酶促降解的米氏常数（$\mathrm{nM}$）；
- $k_3,\, k_4$：$p_i^{(2)}$ 与 $t_i^{(2)}$ 可逆结合生成胞质复合物 $c_i$ 的双分子结合速率常数（$\mathrm{nM^{-1}\cdot h^{-1}}$）与一阶解离速率常数（$\mathrm{h^{-1}}$）；
- $k_i^{\mathrm{in}},\, k_i^{\mathrm{out}}$：复合物由胞质入核（$c_i \to c_{i}^{(N)}$）与由细胞核返回胞质（$c_{i}^{(N)} \to c_i$）的一阶转运速率常数（$\mathrm{h^{-1}}$，对应 Leloup & Goldbeter 原文的 $k_1, k_2$）；
- $k^{d},\, k^{d,c},\, k^{d,N}$：分别为 mRNA/蛋白单体、胞质复合物 $c_i$、核内复合物 $c_{i}^{(N)}$ 的非特异性线性背景降解速率常数（$\mathrm{h^{-1}}$）。

**（3）外部环境与跨模块调制输入量：**
- $L(t) \in [0, 1]$：环境归一化光照时间表（无量纲；恒暗 DD 下 $L(t) \equiv 0$，标准 12:12 LD 下光相为 $1$、暗相为 $0$）；
- $\chi_i^{L} \ge 0$：神经元 $i$ 中蓝光受体 CRY 介导的光诱导 TIM 降解增强系数（无量纲；不表达功能性 CRY 的细胞取 $0$）；
- $u_i(t) \in [0, 1]$：来自模块三的胞内慢钙/电活动第二信使水平（无量纲）；
- $\beta_i^{A} \ge 0$ 与 $K^{u} > 0$：`电活动 → 分子钟` 转录增强通路的最大相对增益（无量纲）与半饱和常数（无量纲）；
- $r_i^{\mathrm{PDF}}(t) \in [0, 1)$：来自模块四的靶细胞归一化 PDFR 受体激活水平（无量纲）；
- $\kappa_i^{\mathrm{PKA}} \ge 0$：PDFR–cAMP–PKA 慢分支对磷酸化 TIM 酶促降解的抑制（稳定化）耦合系数（无量纲）；
- $\tilde{v}_i^{s,p}(t),\, \tilde{v}_i^{s,t}(t)$：受胞内电活动信使调制后的有效最大转录速率（$\mathrm{nM\cdot h^{-1}}$）；
- $\tilde{v}_i^{d,t}(t)$：受环境光照与 PDF–PKA 信号共同调制后的双磷酸化 TIM 有效最大降解速率（$\mathrm{nM\cdot h^{-1}}$）。

### 2.2 有效调制速率与动力学微分方程

等效转录速率: 

$${\color{red}{\tilde{v}_i^{s,p}(t) = v_i^{s,p}\!\left(1 + \beta_i^{A}\frac{u_i(t)}{K^{u} + u_i(t)}\right), \qquad \tilde{v}_i^{s,t}(t) = v_i^{s,t}\!\left(1 + \beta_i^{A}\frac{u_i(t)}{K^{u} + u_i(t)}\right)}}$$

> - **等效转录速率的生理约化与准稳态推导（QSSA）**：
>   - **$u_i(t)$ 的物理定位**：$u_i(t)$ 并非单一酶分子浓度，而是过滤掉毫秒级脉冲与秒级簇发后的**小时尺度归一化等效胞内 $\mathrm{Ca}^{2+}$ 包络**（对应活体慢钙成像信号），由模块三 $\tau^{u}\dot{u}_i = a_i - u_i$ 描述 `VGCC` 钙内流与钙泵/磷酸酶复位的平衡。
>   - **下游钙传感器的准平衡饱和**：记细胞内总量有限的钙传感器/效应物蛋白池（粗粒化代表 `CaM`/`CaMKII`/`AC` 级联）为 $E_{\mathrm{tot}} = E_0 + E^*$，其中 $E_0$ 为未激活态浓度、$E^*$ 为钙激活态浓度，可逆结合平衡 $E_0 + u_i \underset{k_-}{\overset{k_+}{\rightleftharpoons}} E^*$ 的解离常数为 $\displaystyle K^{u} = \frac{k_-}{k_+}$。因酶结合（秒–分钟级）远快于昼夜周期，准平衡近似给出效应物活化占有率：
>     $$\theta_i^{u}(t) \equiv \frac{E^*}{E_{\mathrm{tot}}} = \frac{u_i(t)}{K^{u} + u_i(t)}$$
>   - **乘性共激活的实验依据**：记启动子 E-box 未被核内复合物 $c_i^{(N)}$ 阻遏（即 `CLK`/`CYC` 活跃结合）的概率为 $\displaystyle P_{\mathrm{E\text{-}box}} = \frac{1}{1 + (c_i^{(N)}/K^{I})^n}$；当仅有基础 `CLK`/`CYC` 作用（概率 $1 - \theta_i^{u}$）时转录速率为 $v_i^{s}$，叠加钙激活效应物 $E^*$ 共激活（概率 $\theta_i^{u}$）时转录速率升至 $v_i^{s}(1 + \beta_i^{A})$。按状态加权即得 $\displaystyle P_{\mathrm{E\text{-}box}}\bigl[v_i^{s}(1-\theta_i^{u}) + v_i^{s}(1+\beta_i^{A})\theta_i^{u}\bigr] = \tilde{v}_i^{s}(t)\,P_{\mathrm{E\text{-}box}}$。与哺乳动物独立 `CREB`–`CRE` 旁路对应的加性项不同，乘性形式严格忠实于果蝇中“电活动移动转录组相位的作用依赖 `CLK`/`CYC`”的实验约束（Mizrak et al., 2012）。

等效 TIM 降解速率: 

$${\color{blue}{\tilde{v}_i^{d,t}(t) = v_i^{d,t}\,\frac{1 + \chi_i^{L}\,L(t)}{1 + \kappa_i^{\mathrm{PKA}}\,r_i^{\mathrm{PDF}}(t)}}}$$

> - **等效 TIM 降解速率的酶动力学推导（并行光催化 + PKA 非竞争性抑制 QSSA）**：
>   - **中间态符号定义**：记催化双磷酸化 TIM（$t_i^{(2)}$）泛素化降解的细胞内降解机器总浓度为 $D_{\mathrm{tot}}$，包含四个快平衡微态：游离活性态 $D$、底物结合活性态 $DT$（与 $t_i^{(2)}$ 的解离常数为 $K^{d,t}$），以及经 `PKA` 磷酸化保护（TIM 含多个经典 PKA 磷酸化位点，Seluzicki et al., 2014, p. 13）后转入催化受阻态的 $D_{\mathrm{P}}$ 与 $DT_{\mathrm{P}}$。记暗态基础降解催化常数为 $k_{\mathrm{cat}}^{0}$，蓝光激活 `CRY` 并招募 E3 泛素连接酶 `JET` 额外叠加的光催化常数为 $k_{\mathrm{cat}}^{L}\,L(t)$，无量纲光增益为 $\displaystyle \chi_i^{L} \equiv \frac{k_{\mathrm{cat}}^{L}}{k_{\mathrm{cat}}^{0}}$。
>   - **分子项（并行降解通道相加）**：暗态基础途径与光激活 `CRY`–`JET` 途径并行作用于未受保护的活性复合物 $DT$，等效催化常数相加为 $k_{\mathrm{cat}}^{\mathrm{eff}}(t) = k_{\mathrm{cat}}^{0}\bigl(1 + \chi_i^{L}\,L(t)\bigr)$。
>   - **分母项（PKA 稳定化的非竞争性抑制 QSSA）**：在分钟级准平衡下，活化 `PKA` 浓度正比于 `PDFR`–`cAMP` 激活度 $r_i^{\mathrm{PDF}}(t)$，保护态与活性态平衡满足 $\displaystyle \frac{D_{\mathrm{P}}}{D} = \frac{DT_{\mathrm{P}}}{DT} = \kappa_i^{\mathrm{PKA}}\,r_i^{\mathrm{PDF}}(t)$ 且 $\displaystyle \frac{D \cdot t_i^{(2)}}{DT} = K^{d,t}$。代入守恒式 $D_{\mathrm{tot}} = (1 + \kappa_i^{\mathrm{PKA}} r_i^{\mathrm{PDF}})(D + DT)$，解得活性复合物浓度与总降解通量（令 $v_i^{d,t} \equiv k_{\mathrm{cat}}^{0} D_{\mathrm{tot}}$）：
>     $$DT = \frac{D_{\mathrm{tot}}}{1 + \kappa_i^{\mathrm{PKA}}\,r_i^{\mathrm{PDF}}(t)}\cdot\frac{t_i^{(2)}}{K^{d,t} + t_i^{(2)}} \implies k_{\mathrm{cat}}^{\mathrm{eff}}(t)\,DT = \tilde{v}_i^{d,t}(t)\,\frac{t_i^{(2)}}{K^{d,t} + t_i^{(2)}}$$
>   - **选择非竞争性抑制的物理考量**：若改用竞争性抑制（将 $1 + \kappa_i^{\mathrm{PKA}} r_i^{\mathrm{PDF}}$ 乘在米氏常数 $K^{d,t}$ 上），在 $t_i^{(2)} \gg K^{d,t}$ 的高浓度饱和区稳定化效应会被底物浓度淹没；非竞争性抑制（压低有效最大速率 $V_{\max}$）则在全浓度区间严格保正、有效，并与光增益在 TIM 节点上形成对称拮抗（注：该式为单步酶动力学的最小粗粒化抽象，具体微观抑制类型尚待实验测定）。

神经元 $i$ 的 10 维 PER–TIM 分子钟演化方程为：

$$
\begin{align*}
\text{mRNA:\,}& \begin{cases}\begin{aligned}\frac{\mathrm{d}m_i^{p}}{\mathrm{d}t} &= - k^{d} m_i^{p} + {\color{red}{\tilde{v}_i^{s,p}(t)}}\frac{1}{1 + (c_{i}^{(N)}/K^{I,p})^n} - v_i^{m,p}\frac{m_i^{p}}{K^{m,p} + m_i^{p}}  \\
\frac{\mathrm{d}m_i^{t}}{\mathrm{d}t} &= - k^{d} m_i^{t} + {\color{red}{\tilde{v}_i^{s,t}(t)}}\frac{1}{1 + (c_{i}^{(N)}/K^{I,t})^n} - v_i^{m,t}\frac{m_i^{t}}{K^{m,t} + m_i^{t}} \end{aligned}
\end{cases}\\
\text{Protein (PER):\,}&
\begin{cases}
\begin{aligned}\frac{\mathrm{d}p_i^{(0)}}{\mathrm{d}t} &=  - k^{d} p_i^{(0)}  - V_1^{p}\frac{p_i^{(0)}}{K_1^{p} + p_i^{(0)}} + V_2^{p}\frac{p_i^{(1)}}{K_2^{p} + p_i^{(1)}} + k_i^{s,p} m_i^{p}\\
\frac{\mathrm{d}p_i^{(1)}}{\mathrm{d}t} &= - k^{d} p_i^{(1)} + V_1^{p}\frac{p_i^{(0)}}{K_1^{p} + p_i^{(0)}} - V_2^{p}\frac{p_i^{(1)}}{K_2^{p} + p_i^{(1)}} - V_3^{p}\frac{p_i^{(1)}}{K_3^{p} + p_i^{(1)}} + V_4^{p}\frac{p_i^{(2)}}{K_4^{p} + p_i^{(2)}}  \\
\frac{\mathrm{d}p_i^{(2)}}{\mathrm{d}t} &= - k^{d} p_i^{(2)} + V_3^{p}\frac{p_i^{(1)}}{K_3^{p} + p_i^{(1)}} - V_4^{p}\frac{p_i^{(2)}}{K_4^{p} + p_i^{(2)}} - k_3 p_i^{(2)} t_i^{(2)} + k_4 c_i - v_i^{d,p}\frac{p_i^{(2)}}{K^{d,p} + p_i^{(2)}} \end{aligned}
\end{cases}\\
\text{Protein (TIM):\,}&
\begin{cases}
\begin{aligned}\frac{\mathrm{d}t_i^{(0)}}{\mathrm{d}t} &= - k^{d} t_i^{(0)}  - V_1^{t}\frac{t_i^{(0)}}{K_1^{t} + t_i^{(0)}} + V_2^{t}\frac{t_i^{(1)}}{K_2^{t} + t_i^{(1)}} + k_i^{s,t} m_i^{t} \\
\frac{\mathrm{d}t_i^{(1)}}{\mathrm{d}t} &= - k^{d} t_i^{(1)} + V_1^{t}\frac{t_i^{(0)}}{K_1^{t} + t_i^{(0)}} - V_2^{t}\frac{t_i^{(1)}}{K_2^{t} + t_i^{(1)}} - V_3^{t}\frac{t_i^{(1)}}{K_3^{t} + t_i^{(1)}} + V_4^{t}\frac{t_i^{(2)}}{K_4^{t} + t_i^{(2)}}  \\
\frac{\mathrm{d}t_i^{(2)}}{\mathrm{d}t} &= - k^{d} t_i^{(2)} + V_3^{t}\frac{t_i^{(1)}}{K_3^{t} + t_i^{(1)}} - V_4^{t}\frac{t_i^{(2)}}{K_4^{t} + t_i^{(2)}} - k_3 p_i^{(2)} t_i^{(2)} + k_4 c_i {\color{blue}{- \tilde{v}_i^{d,t}(t)\frac{t_i^{(2)}}{K^{d,t} + t_i^{(2)}}}} \end{aligned} 
\end{cases}\\
\text{Repressor:\,}&
\begin{cases}\begin{aligned}
\frac{\mathrm{d}c_i}{\mathrm{d}t} &= - k^{d,c} c_i + k_3 p_i^{(2)} t_i^{(2)} - k_4 c_i - k_i^{\mathrm{in}} c_i + k_i^{\mathrm{out}} c_{i}^{(N)}  \\
\frac{\mathrm{d}c_{i}^{(N)}}{\mathrm{d}t} &= - k^{d,N} c_{i}^{(N)} + k_i^{\mathrm{in}} c_i - k_i^{\mathrm{out}} c_{i}^{(N)} \end{aligned}
\end{cases}
\end{align*}
$$

总蛋白浓度派生观测量由下式给出：

$$p_i^{\mathrm{tot}}(t) = p_i^{(0)} + p_i^{(1)} + p_i^{(2)} + c_i + c_{i}^{(N)}, \qquad t_i^{\mathrm{tot}}(t) = t_i^{(0)} + t_i^{(1)} + t_i^{(2)} + c_i + c_{i}^{(N)}$$

### 2.3 机制溯源与关键建模说明
1. **核心反应结构 `[Fact]`**：10 维骨架与线性背景清除项 $k^{d}, k^{d,c}, k^{d,N}$ 完全引自 Leloup & Goldbeter (1998, Eqs. 1a–1j, pp. 72–73)。保留微小正值 $k^{d} = 0.01\ \mathrm{h^{-1}}$ 可保证当特异性酶促降解被强抑制时系统状态依然严格有界。
2. **光与 PDF 在 TIM 上的拮抗 `[Fact]` + `[Hyp]`**：
   - `[Fact]` 光激活 CRY 经 JET 触发 TIM 快速降解（Leloup & Goldbeter, 1998, Fig. 4D；Dubowy & Sehgal, 2017）；同时 PDF–PDFR–cAMP–PKA 通路在不依赖功能性 PER 的条件下直接提高 TIM 蛋白丰度/稳定性（Seluzicki et al., 2014, Figs. 4, 6, 7, 13）。
   - `[Hyp]` 原实验尚未直接测定微观反应常数 $v_i^{d,t}$ 的变化；上式用正定有理分式 $\displaystyle \frac{1}{1 + \kappa_i^{\mathrm{PKA}} r_i^{\mathrm{PDF}}}$ 抑制 $t_i^{(2)}$ 最大降解率，是“有效 TIM 稳定化”的最简保正数学实现。代码实现中应将 PDF 对时钟参数的调制封装为独立映射，以便后续无侵入地对比“稳定 PER（调制 $v_i^{d,p}$，Li et al., 2014）”或“促进复合物入核（调制 $k_i^{\mathrm{in}}$，Diambra & Malta, 2012）”。
3. **两类生理工作点（Regime A vs Regime B）`[Hyp]`**：
   同一套微分方程支持两组经分岔分析标定的基准参数工作点，用以区分电活动在单细胞中的角色：
   - **Regime A（内禀自持 / 调制型工作点）**：基础参数 $(v_i^{s,p}, v_i^{s,t})$ 取在 Leloup–Goldbeter 超临界振荡区内，即完全电沉默（$u_i = 0, r_i^{\mathrm{PDF}} = 0$）时单细胞仍具稳定极限环，电活动仅调制周期、振幅与相位响应（对应成虫期沉默仍保留分子振荡，Depetris-Chauvin et al., 2011）。
   - **Regime B（亚临界阻尼 / 维持型工作点）**：基础参数 $(v_i^{s,p}, v_i^{s,t})$ 取在低端 Hopf 分岔阈值以下，使孤立静息态（$u_i = 0, r_i^{\mathrm{PDF}} = 0$）收敛至稳定不动点（阻尼振荡）；而在正常生理活动（$u_i = u^{\mathrm{WT}} > 0$，胞内维持假说 H1a）或网络 PDF 输入（$r_i^{\mathrm{PDF}} > 0$，网络维持假说 H1b；Bernard et al., 2007）作用下跨越 Hopf 分岔进入稳定极限环（对应持续沉默终止分子振荡，Nitabach et al., 2002）。标定 Regime B 时须核查 Leloup & Goldbeter (1998, Fig. 3B) 中合成速率的上下双侧 Hopf 边界。
4. **内禀周期异质性 `[Fact]`**：群体模型中不同细胞的内禀周期差异不采用人为时间重标度因子 $s_i$（仅保留为纯频率失配理论对照），而是通过对降解或核转运参数（如 $v_i^{d,p}, v_i^{d,t}$ 或 $k_i^{\mathrm{in}}$）施加细胞间小幅分布自然产生（Leloup & Goldbeter, 1998, Fig. 3）。

---

## 3. 模块二：膜兴奋性与慢包络电活动（Bicycle 模型与速率耦合）

### 3.1 状态变量与物理参数符号定义
- $F_+(\vec{x}_i),\, F_-(\vec{x}_i) \in (0, 1)$：由核内阻遏复合物浓度 $c_{i}^{(N)}$ 构造的一对互补无量纲希尔门控函数，满足 $F_+(\vec{x}_i) + F_-(\vec{x}_i) = 1$；
- $K^{g} > 0$ 与 $m > 0$：分子钟到膜电导读出门控的半激活浓度（$\mathrm{nM}$）与陡峭度指数（无量纲）；
- $\mathcal{G}_i^{\mathrm{Na}}(\vec{x}_i),\, \mathcal{G}_i^{\mathrm{K}}(\vec{x}_i) \in (0, 1)$：细胞类型特异性的钠、钾漏电导昼夜读出函数（无量纲）；
- $g_i^{\mathrm{Na}}(\vec{x}_i),\, g_i^{\mathrm{K}}(\vec{x}_i) > 0$：神经元 $i$ 受分子钟调控的静息 $\mathrm{Na}^+$ 漏电导（NALCN）与静息 $\mathrm{K}^+$ 漏电导（单位：$\mathrm{nS}$）；
- $g_0^{\mathrm{Na}},\, g_0^{\mathrm{K}} > 0$ 与 $\Delta g^{\mathrm{Na}},\, \Delta g^{\mathrm{K}} \ge 0$：分别为钠、钾漏通道的基础电导（$\mathrm{nS}$）与分子钟昼夜调制幅值（$\mathrm{nS}$）；
- $E^{\mathrm{Na}},\, E^{\mathrm{K}}$：$\mathrm{Na}^+$ 与 $\mathrm{K}^+$ 漏电流的能斯特反转电位（单位：$\mathrm{mV}$）；
- $W_{ij}^{\mathrm{syn}}$：从突触前神经元 $j$ 到突触后神经元 $i$ 的经典神经递质快突触有效电流权重（单位：$\mathrm{pA}$；兴奋性胆碱能连接 $>0$，抑制性谷氨酸/甘氨酸能连接 $<0$；最简 M–E 网络中跨群连接权重取 $0$）；
- $I_i^{\mathrm{syn}}(t)$：神经元 $i$ 接收的快突触总电流（单位：$\mathrm{pA}$）；
- $\gamma_i^{\mathrm{elec}} \ge 0$：靶细胞 $i$ 中 PDFR 经 AC–cAMP（PKA 非依赖）激活阳离子通道所能产生的最大急性去极化内向电流幅值（单位：$\mathrm{pA}$）；
- $I_i^{\mathrm{PDF}}(t)$：神经元 $i$ 接收的 PDF 急性电兴奋内向电流（单位：$\mathrm{pA}$）；
- $V_i(t)$：小时尺度准静态静息膜电位 RMP（单位：$\mathrm{mV}$；满足量纲恒等式 $\mathrm{pA}/\mathrm{nS} = \mathrm{mV}$）；
- $a_i(t) \in [0, 1]$：神经元 $i$ 归一化的慢包络放电活动率（无量纲）；
- $\tau^{a} > 0$：放电活动率包络的弛豫时间常数（单位：$\mathrm{h}$，满足 $\tau^{a} \ll 24\ \mathrm{h}$）；
- $V_i^{\mathrm{th}}$ 与 $\Delta V_i > 0$：膜电位–放电率 S 型转换函数 $\Phi(\cdot)$ 的半激活阈值电位（$\mathrm{mV}$）与斜率宽度（$\mathrm{mV}$）；
- $V^{\min},\, V^{\max}$ 与 $\rho(V)$：单细胞无外部电流时的生理膜电位谷值、峰值（$\mathrm{mV}$）及达到电位 $V$ 所需的钠钾电导比（无量纲）。

### 3.2 准静态膜电位与慢包络放电率方程

定义分子钟核内阻遏态的互补读出基函数：

$$F_+(\vec{x}_i) = \frac{(c_{i}^{(N)})^m}{(K^{g})^m + (c_{i}^{(N)})^m}, \qquad F_-(\vec{x}_i) = 1 - F_+(\vec{x}_i) = \frac{(K^{g})^m}{(K^{g})^m + (c_{i}^{(N)})^m}$$

M 细胞与 E 细胞的钠、钾漏电导采用如下细胞类型特异性反相读出映射：

$$\begin{aligned}
\tau_i = \mathrm{M}: \quad & \mathcal{G}_i^{\mathrm{Na}}(\vec{x}_i) = F_+(\vec{x}_i), \qquad \mathcal{G}_i^{\mathrm{K}}(\vec{x}_i) = F_-(\vec{x}_i) \\
\tau_i = \mathrm{E}: \quad & \mathcal{G}_i^{\mathrm{Na}}(\vec{x}_i) = F_-(\vec{x}_i), \qquad \mathcal{G}_i^{\mathrm{K}}(\vec{x}_i) = F_+(\vec{x}_i)
\end{aligned}$$

$$g_i^{\mathrm{Na}}(\vec{x}_i) = g_0^{\mathrm{Na}} + \Delta g^{\mathrm{Na}}\,\mathcal{G}_i^{\mathrm{Na}}(\vec{x}_i), \qquad g_i^{\mathrm{K}}(\vec{x}_i) = g_0^{\mathrm{K}} + \Delta g^{\mathrm{K}}\,\mathcal{G}_i^{\mathrm{K}}(\vec{x}_i)$$

神经元间的快突触输入电流与 PDF 急性电兴奋电流分别为：

$$I_i^{\mathrm{syn}}(t) = \sum_{j=1}^{N} W_{ij}^{\mathrm{syn}}\, a_j(t), \qquad I_i^{\mathrm{PDF}}(t) = \gamma_i^{\mathrm{elec}}\, r_i^{\mathrm{PDF}}(t)$$

由于细胞膜电容时间常数（$10\text{–}50\ \mathrm{ms}$）比昼夜尺度小五个数量级以上，膜电容方程在小时尺度取准静态平衡，得到显式膜电位 $V_i(t)$ 及慢包络放电率方程：

$$V_i(t) = \frac{g_i^{\mathrm{Na}}(\vec{x}_i)\,E^{\mathrm{Na}} + g_i^{\mathrm{K}}(\vec{x}_i)\,E^{\mathrm{K}} + I_i^{\mathrm{syn}}(t) + I_i^{\mathrm{PDF}}(t)}{g_i^{\mathrm{Na}}(\vec{x}_i) + g_i^{\mathrm{K}}(\vec{x}_i)}$$

$$\tau^{a} \frac{\mathrm{d}a_i}{\mathrm{d}t} = -a_i(t) + \Phi\!\left(\frac{V_i(t) - V_i^{\mathrm{th}}}{\Delta V_i}\right), \qquad \Phi(z) = \frac{1}{1 + e^{-z}}$$

### 3.3 机制溯源、时序验证与电导比校准约束
1. **单细胞 Bicycle 机制 `[Fact]` vs 跨细胞类型反相读出 `[Hyp]`**：
   - `[Fact]` 同一时钟神经元内，分子钟通过反向调节 $\mathrm{Na}^+$ 漏电流（NALCN/NLF-1）与静息 $\mathrm{K}^+$ 电流产生昼夜兴奋性节律（Flourakis et al., 2015；Allen et al., 2017, pp. 2–4, 7–8）。
   - `[Fact]` 活体钙成像与全细胞膜片钳均观察到：M 细胞与 E 细胞的分子钟相位接近一致，但二者的静息膜电位与胞内钙节律呈反相（Tang et al., 2022, Fig. 5C；Liang et al., 2016）。
   - `[Hyp]` 上式通过交换 M 与 E 的 $(F_+, F_-)$ 极性作为细胞类型特异性输出读出的最简假说。依据 Leloup & Goldbeter (1998, Fig. 4E–F)，12:12 LD 下 $c_{i}^{(N)}$ 谷值位于 ZT 9–11（使 E 细胞 $F_-$ 自然在黄昏关灯前达峰），峰值位于 ZT 19–21（后半夜至黎明前）。因此在单细胞实现阶段（Phase 1）必须实测无耦合条件下 $c_{i}^{(N)}$ 与 M/E 膜电位的真实峰值时刻，并允许替换 $\mathcal{G}_i^{\mathrm{Na}}$ 所依赖的具体时钟变量以精确对齐生理时相。
2. **电导与阈值的联合数量级校准约束**：
   在无外部突触与神经肽电流（$I_i^{\mathrm{syn}} = I_i^{\mathrm{PDF}} = 0$）时，目标静息膜电位 $V$ 与电导比 $\displaystyle \rho(V) = \frac{g^{\mathrm{Na}}}{g^{\mathrm{K}}}$ 必须满足精确代数关系：
   $$\rho(V) = \frac{g^{\mathrm{Na}}}{g^{\mathrm{K}}} = \frac{V - E^{\mathrm{K}}}{E^{\mathrm{Na}} - V}$$
   取标准反转电位 $E^{\mathrm{Na}} = +50\ \mathrm{mV},\, E^{\mathrm{K}} = -80\ \mathrm{mV}$，为复现实验观测的生理电位摆幅 $[V^{\min}, V^{\max}] \approx [-65\ \mathrm{mV}, -50\ \mathrm{mV}]$（Tang et al., 2022, Fig. 5C），参数必须联合满足 $\displaystyle \frac{g_0^{\mathrm{Na}}}{g_0^{\mathrm{K}} + \Delta g^{\mathrm{K}}} \approx 0.130$ 且 $\displaystyle \frac{g_0^{\mathrm{Na}} + \Delta g^{\mathrm{Na}}}{g_0^{\mathrm{K}}} \approx 0.300$；同时 $V_i^{\mathrm{th}}$ 须置于摆幅中段（约 $-57\ \mathrm{mV}$），防止 $a_i(t)$ 陷入恒静息或恒饱和。

---

## 4. 模块三：胞内慢钙/第二信使模块（`电活动 → 分子钟`）

### 4.1 状态变量与物理参数符号定义
- $u_i(t) \in [0, 1]$：神经元 $i$ 中由膜去极化及动作电位触发电压门控钙内流后，经胞内慢时间尺度积分形成的有效 $\mathrm{Ca}^{2+}$ / 第二信使浓度（无量纲）；
- $\tau^{u} > 0$：胞内钙及下游激酶信号的时间积分常数（单位：$\mathrm{h}$，满足 $\tau^{u} \ll 24\ \mathrm{h}$）。

### 4.2 动力学方程

$$\tau^{u} \frac{\mathrm{d}u_i}{\mathrm{d}t} = a_i(t) - u_i(t)$$

### 4.3 机制溯源与说明
- `[Fact]` 放电频率通过电压门控钙通道调控胞内 $\mathrm{Ca}^{2+}$ 水平，并经 CaM/CaMKII 或钙依赖性腺苷酸环化酶影响分子钟周期与转录组时相（Harrisingh et al., 2007；Mizrak et al., 2012；Allen et al., 2017, pp. 5–7）。
- `[Approx-v0]` & `[Hyp]` $u_i(t)$ 通过第 2.2 节的 $\tilde{v}_i^{s,p}, \tilde{v}_i^{s,t}$ 进入分子钟（活动依赖转录假说 F1）。当研究需要对比翻译后反馈假说（如钙信号调制蛋白降解或磷酸化速率 F3）时，保持本模块方程不变，仅替换 $u_i(t)$ 在模块一中的目标参数入口。

---

## 5. 模块四：胞外 PDF 浓度与 Dual PDF 受体分叉模块

### 5.1 状态变量与物理参数符号定义
- $p_j^{\mathrm{PDF}}(t) \ge 0$：由发送端 M 神经元 $j \in \mathcal{I}_{\mathrm{M}}$ 释放并存在于胞外有效扩散域中的相对 PDF 神经肽浓度（无量纲）；
- $\mathcal{R}_j(a_j, \vec{x}_j) \ge 0$：神经元 $j$ 的神经肽分泌通量函数（单位：$\mathrm{h^{-1}}$）；
- $k_j^{\mathrm{rel}} \ge 0$：v0 线性释放基线下的最大释放速率常数（单位：$\mathrm{h^{-1}}$；对 $j \in \mathcal{I}_{\mathrm{M}}$ 有 $k_j^{\mathrm{rel}} > 0$，对 $j \in \mathcal{I}_{\mathrm{E}}$ 恒取 $k_j^{\mathrm{rel}} = 0$）；
- $\beta^{\mathrm{PDF}} > 0$：胞外 PDF 经扩散稀释与蛋白酶降解的一阶清除速率常数（单位：$\mathrm{h^{-1}}$）；
- $\tilde{E}_{ij}^{\mathrm{PDF}} \ge 0$：从发送细胞 $j \in \mathcal{I}_{\mathrm{M}}$ 到接收细胞 $i$ 的未归一化旁分泌解剖/受体兼容性权重（无量纲）；
- $E_{ij}^{\mathrm{PDF}} \ge 0$：按 M 细胞规模 $N_{\mathrm{M}}$ 归一化后的旁分泌暴露权重（无量纲），确保改变模型分辨率（如由 `1M` 扩至 `2M` 或 `4M`）时靶细胞总暴露量保持尺度不变；
- $\ell_i(t) \ge 0$：接收细胞 $i$ 感受到的总有效胞外 PDF 暴露浓度（无量纲）；
- $K^{q} > 0$：G 蛋白偶联受体 PDFR 的半饱和解离常数（无量纲）；
- $r_i^{\mathrm{PDF}}(t) \in [0, 1)$：接收细胞 $i$ 的归一化 PDFR–cAMP 受体激活度（无量纲），分叉进入模块二的 $I_i^{\mathrm{PDF}}(t)$ 与模块一的 $\tilde{v}_i^{d,t}(t)$。

### 5.2 动力学与受体激活方程

发送端 M 神经元（$j \in \mathcal{I}_{\mathrm{M}}$）的胞外 PDF 释放–清除动力学为：

$$\frac{\mathrm{d}p_j^{\mathrm{PDF}}}{\mathrm{d}t} = \mathcal{R}_j(a_j, \vec{x}_j) - \beta^{\mathrm{PDF}}\, p_j^{\mathrm{PDF}}(t), \qquad \text{v0 基线取 } \mathcal{R}_j^{(0)}(a_j) = k_j^{\mathrm{rel}}\, a_j(t)$$

接收端细胞 $i \in \{1,\dots,N\}$ 的归一化暴露浓度与受体激活水平为：

$$E_{ij}^{\mathrm{PDF}} = \frac{\tilde{E}_{ij}^{\mathrm{PDF}}}{N_{\mathrm{M}}}, \qquad \ell_i(t) = \sum_{j \in \mathcal{I}_{\mathrm{M}}} E_{ij}^{\mathrm{PDF}}\, p_j^{\mathrm{PDF}}(t), \qquad r_i^{\mathrm{PDF}}(t) = \frac{\ell_i(t)}{K^{q} + \ell_i(t)}$$

### 5.3 机制溯源与快慢分叉自洽性说明
1. **Dual PDF 双分支结构 `[Fact]`**：Seluzicki et al. (2014, Figs. 9–13) 证实 PDFR 激活腺苷酸环化酶产生 cAMP 后分为两支：一支不依赖 PKA、直接激活阳离子内向电流急性去极化靶细胞（由模块二的 $\gamma_i^{\mathrm{elec}} r_i^{\mathrm{PDF}}(t)$ 实现）；另一支依赖 PKA 稳定靶细胞 TIM 蛋白（由模块一的 $\kappa_i^{\mathrm{PKA}} r_i^{\mathrm{PDF}}(t)$ 实现）。s-LNv 自身及部分 LNd 均表达 PDFR（Shafer et al., 2008），因此 M–M 与 M–E 的旁分泌暴露权重均为正。
2. **消除参数简并与快慢尺度自然分离 `[Approx-v0]`**：
   - 将受体占有率统一为单一无量纲量 $r_i^{\mathrm{PDF}}(t)$，避免了在分子钟分支额外引入常数接收增益所造成的乘积不可辨识性；
   - 在 v0 中不额外引入 PKA 慢弛豫微分方程：因为 $r_i^{\mathrm{PDF}}(t)$ 对膜电位 $V_i(t)$ 是**瞬时代数作用**（急性兴奋），而对分子钟则通过改变 $\dot{t}_i^{(2)}$ 的降解速率、经数小时蛋白池累积（$t_i^{(2)} \to c_i \to c_{i}^{(N)}$）才产生相位移动（慢速重置），快慢效应已在动力学结构中自然分离。
   - 后续若需检验接收端 PKA 转录的昼夜节律门控（Seluzicki et al., 2014, Fig. 3E–G），只需将分子钟分支输入替换为 $\bigl[1 + \eta_i^{G}\tilde{g}(\vec{x}_i)\bigr]r_i^{\mathrm{PDF}}(t)$（基线 $\eta_i^{G} = 0$）。

---

## 6. 四条通路的唯一耦合参数映射与外部仿真协议

### 6.1 四条通路开关与消融映射表
模型中每条跨模块耦合通路均由明确、无冗余的参数控制，置零即可在消融实验中精确切断对应通路：

| 通路编号与方向 | 物理机制摘要 | 核心控制参数 | 切断该通路的操作 |
| :--- | :--- | :--- | :--- |
| **Pathway 1**：分子钟 $\to$ 电活动 | $c_{i}^{(N)}$ 反向调制 $g_i^{\mathrm{Na}}, g_i^{\mathrm{K}}$ | $\Delta g^{\mathrm{Na}},\, \Delta g^{\mathrm{K}}$ | $\Delta g^{\mathrm{Na}} = \Delta g^{\mathrm{K}} = 0$ |
| **Pathway 2**：电活动 $\to$ 分子钟 | $a_i \to u_i$ 调制 *per/tim* 转录 | $\beta_i^{A}$ | $\beta_i^{A} = 0$ |
| **Pathway 3a**：电活动 $\to$ 电活动（快突触） | 经典递质速率耦合 $I_i^{\mathrm{syn}}$ | $W_{ij}^{\mathrm{syn}}$ | $W_{ij}^{\mathrm{syn}} = 0$ |
| **Pathway 3b**：电活动 $\to$ 电活动（慢肽能） | PDF–cAMP 急性去极化电流 $I_i^{\mathrm{PDF}}$ | $\gamma_i^{\mathrm{elec}}$ | $\gamma_i^{\mathrm{elec}} = 0$ |
| **Pathway 4**：分子钟 $\to$ 肽 $\to$ 分子钟 | $a_j \to p_j^{\mathrm{PDF}} \to$ PDF–PKA 稳定 $t_i^{(2)}$ | $k_j^{\mathrm{rel}},\, \kappa_i^{\mathrm{PKA}}$ | $\kappa_i^{\mathrm{PKA}} = 0$（保留电分支）或 $k_j^{\mathrm{rel}} = 0$（全切 PDF） |

### 6.2 外部仿真协议（Simulation Protocols，不修改基线方程）
所有环境干预、突变体对照与电生理扰动均定义为对外部输入或既有生理参数的协议级覆写：
- **光照协议**：12:12 LD 循环取方波 $L(t) \in \{0, 1\}$；恒暗自由运行（DD）取 $L(t) \equiv 0$；恒亮（LL）取 $L(t) \equiv 1$；PRC 实验在 DD 稳态极限环选定相位施加短时脉冲 $L(t) = 1$。
- **内禀基因与肽信号协议**：`Pdf^0` 无神经肽对应 $k_j^{\mathrm{rel}} = 0$（$j \in \mathcal{I}_{\mathrm{M}}$）；非 PDF 细胞特异性抑制 PKA（`PKA-R1dn`）对应 $\kappa_i^{\mathrm{PKA}} = 0$（$i \in \mathcal{I}_{\mathrm{E}}$）且保留 $\gamma_i^{\mathrm{elec}} > 0$；`per^S` 短周期对照对应上调核复合物降解率 $k^{d,N}$（Leloup & Goldbeter, 1998, Fig. 6C）；`cry^b` 对应 $\chi_i^{L} = 0$。
- **电生理干预协议**：异位表达 `Kir2.1` 电沉默定义为在协议层向模块二分母与分子附加外源钾漏电导 $g_i^{\mathrm{Kir}}(V_i - E^{\mathrm{K}})$（将 $V_i$ 钳制向 $E^{\mathrm{K}}$，使 $a_i \to 0$）；胞内钙缓冲协议定义为衰减 $u_i$ 幅度或增大 $\tau^{u}$。

---

## 7. 定量诊断观测量定义

### 7.1 诊断物理量符号定义
- $[t_1, t_2]$：充分衰减初始暂态后的稳态统计时间窗口（单位：$\mathrm{h}$）；
- $A_i^{\mathrm{clock}}$ 与 $A_i^{\mathrm{elec}}$：神经元 $i$ 在 $[t_1, t_2]$ 内的分子钟核复合物半峰全幅振幅（单位：$\mathrm{nM}$）与归一化放电率半峰全幅振幅（无量纲）；
- $t_i^{\mathrm{pk},k}$：神经元 $i$ 的核复合物轨迹 $c_{i}^{(N)}(t)$ 第 $k$ 个局部极大值时刻（单位：$\mathrm{h}$）；
- $T_i^{(k)} = t_i^{\mathrm{pk},k+1} - t_i^{\mathrm{pk},k}$ 与 $\bar{T}_i$：神经元 $i$ 的第 $k$ 周期瞬时周期与窗口内平均自由运行周期（单位：$\mathrm{h}$）；
- $\theta_i(t) \in [0, 2\pi)$：针对非正弦生化极限环定义的相邻峰值线性插值瞬时相位（单位：$\mathrm{rad}$）；
- $R^{\mathrm{M}}(t),\, R^{\mathrm{E}}(t) \in [0, 1]$：分别为 M 亚群内部与 E 亚群内部的 Kuramoto 相位相干序参量（无量纲）；
- $\bar{\theta}^{\mathrm{M}}(t),\, \bar{\theta}^{\mathrm{E}}(t) \in (-\pi, \pi]$：分别为 M 亚群与 E 亚群的群体平均相位（单位：$\mathrm{rad}$）；
- $\Delta^{\mathrm{ME}}(t) \in (-\pi, \pi]$：E 亚群相对于 M 亚群的分子钟相位差（单位：$\mathrm{rad}$；同理以 $V_i(t)$ 峰值定义电活动相位差 $\Delta^{\mathrm{ME,elec}}(t)$），其中 $\operatorname{wrap}_{(-\pi,\pi]}(\cdot)$ 表示将角度折叠至 $(-\pi, \pi]$ 区间。

### 7.2 观测量计算公式与动力学状态判据

$$A_i^{\mathrm{clock}} = \frac{1}{2}\!\left(\max_{t \in [t_1, t_2]} c_{i}^{(N)}(t) - \min_{t \in [t_1, t_2]} c_{i}^{(N)}(t)\right), \qquad A_i^{\mathrm{elec}} = \frac{1}{2}\!\left(\max_{t \in [t_1, t_2]} a_i(t) - \min_{t \in [t_1, t_2]} a_i(t)\right)$$

$$\theta_i(t) = 2\pi\,\frac{t - t_i^{\mathrm{pk},k}}{t_i^{\mathrm{pk},k+1} - t_i^{\mathrm{pk},k}}, \qquad t \in \bigl[t_i^{\mathrm{pk},k},\, t_i^{\mathrm{pk},k+1}\bigr)$$

$$R^{\mathrm{M}}(t)\,e^{\mathrm{i}\bar{\theta}^{\mathrm{M}}(t)} = \frac{1}{N_{\mathrm{M}}}\sum_{i \in \mathcal{I}_{\mathrm{M}}} e^{\mathrm{i}\theta_i(t)}, \qquad R^{\mathrm{E}}(t)\,e^{\mathrm{i}\bar{\theta}^{\mathrm{E}}(t)} = \frac{1}{N_{\mathrm{E}}}\sum_{i \in \mathcal{I}_{\mathrm{E}}} e^{\mathrm{i}\theta_i(t)}$$

$$\Delta^{\mathrm{ME}}(t) = \operatorname{wrap}_{(-\pi,\pi]}\!\bigl(\bar{\theta}^{\mathrm{E}}(t) - \bar{\theta}^{\mathrm{M}}(t)\bigr)$$

> **重要规范**：严禁将 M 与 E 神经元直接合并计算单一全网序参量，因为两亚群可在非零相位差下稳定锁相（电活动甚至接近反相 $\Delta^{\mathrm{ME,elec}} \approx \pi$）。四类关键表型由上述指标正交区分：
> 1. **单细胞振幅衰减/停振（Amplitude damping）**：$A_i^{\mathrm{clock}} \to 0$；
> 2. **亚群内失同步（Within-group desynchronization）**：$A_i^{\mathrm{clock}} > 0$，但 $R^{\mathrm{M}}(t)$ 或 $R^{\mathrm{E}}(t)$ 随时间下降；
> 3. **亚群间锁相 vs 相位滑移（Phase locking vs Phase slipping）**：若 $\Delta^{\mathrm{ME}}(t) \to \Delta^{\mathrm{ME},*}$（常数）且两亚群平均周期一致则为锁相；若 $\Delta^{\mathrm{ME}}(t)$ 持续卷绕漂移则为内部失同步；
> 4. **时钟输出解耦/失效（Output failure）**：$A_i^{\mathrm{clock}}$ 正常维持，但 $A_i^{\mathrm{elec}} \to 0$。

---

## 8. 基准参数表与分阶段数值验收规范

### 8.1 单细胞 PER–TIM 分子钟对称基准参数表（Regime A 起点）
以下基准值逐项引自 **Leloup & Goldbeter (1998, p. 74 Fig. 2 & p. 80 Fig. 6)**，在无耦合恒暗（DD，$L=0, \beta_i^{A}=0, \kappa_i^{\mathrm{PKA}}=0$）下产生唯一稳定极限环，理论自由运行周期为 $T = 24.135\ \mathrm{h}$：

| 本文符号 | 原文符号 | 基准数值 | 单位 | 物理含义与备注 |
| :--- | :--- | :--- | :--- | :--- |
| $v_i^{s,p},\, v_i^{s,t}$ | $v_{sP},\, v_{sT}$ | $1.0$ | $\mathrm{nM\cdot h^{-1}}$ | 最大基础转录速率（Regime B 下调此项至低端 Hopf 点以下） |
| $v_i^{m,p},\, v_i^{m,t}$ | $v_{mP},\, v_{mT}$ | $0.7$ | $\mathrm{nM\cdot h^{-1}}$ | mRNA 最大酶促降解速率 |
| $K^{m,p},\, K^{m,t}$ | $K_{mP},\, K_{mT}$ | $0.2$ | $\mathrm{nM}$ | mRNA 酶促降解米氏常数 |
| $K^{I,p},\, K^{I,t}$ | $K_{IP},\, K_{IT}$ | $1.0$ | $\mathrm{nM}$ | 核复合物转录阻遏半抑制常数 |
| $n$ | $n$ | $4$ | 无量纲 | 转录阻遏 Hill 协同系数 |
| $k_i^{s,p},\, k_i^{s,t}$ | $k_{sP},\, k_{sT}$ | $0.9$ | $\mathrm{h^{-1}}$ | 蛋白质一阶翻译速率常数 |
| $V_1^{p}, V_1^{t}, V_3^{p}, V_3^{t}$ | $V_{1P}, V_{1T}, V_{3P}, V_{3T}$ | $8.0$ | $\mathrm{nM\cdot h^{-1}}$ | 两步磷酸化激酶最大速率 |
| $V_2^{p}, V_2^{t}, V_4^{p}, V_4^{t}$ | $V_{2P}, V_{2T}, V_{4P}, V_{4T}$ | $1.0$ | $\mathrm{nM\cdot h^{-1}}$ | 两步去磷酸化磷酸酶最大速率 |
| $K_{1\dots 4}^{p},\, K_{1\dots 4}^{t}$ | $K_{1P\dots 4P},\, K_{1T\dots 4T}$ | $2.0$ | $\mathrm{nM}$ | 全部磷酸化与去磷酸化步骤的米氏常数 |
| $v_i^{d,p},\, v_i^{d,t}$ | $v_{dP},\, v_{dT}$ | $2.0$ | $\mathrm{nM\cdot h^{-1}}$ | 双磷酸化 $p_i^{(2)}, t_i^{(2)}$ 基础最大降解速率 |
| $K^{d,p},\, K^{d,t}$ | $K_{dP},\, K_{dT}$ | $0.2$ | $\mathrm{nM}$ | $p_i^{(2)}, t_i^{(2)}$ 酶促降解米氏常数 |
| $k_3$ | $k_3$ | $1.2$ | $\mathrm{nM^{-1}\cdot h^{-1}}$ | PER–TIM 胞质复合物结合速率常数 |
| $k_4$ | $k_4$ | $0.6$ | $\mathrm{h^{-1}}$ | PER–TIM 胞质复合物解离速率常数 |
| $k_i^{\mathrm{in}},\, k_i^{\mathrm{out}}$ | $k_1,\, k_2$ | $0.6,\, 0.2$ | $\mathrm{h^{-1}}$ | 复合物入核与出核一阶速率常数 |
| $k^{d},\, k^{d,c},\, k^{d,N}$ | $k_d,\, k_{dC},\, k_{dN}$ | $0.01$ | $\mathrm{h^{-1}}$ | 非特异性线性背景清除率（`per^S` 验证时取 $k^{d,N}=0.45\ \mathrm{h^{-1}}$，理论周期 $18.025\ \mathrm{h}$） |
| $\chi_i^{L}$ | — | $1.0$ | 无量纲 | 12:12 LD 光相使 $\tilde{v}_i^{d,t}$ 翻倍（Leloup & Goldbeter, 1998, Fig. 4D） |

### 8.2 分阶段实现与数值验收表（Staged Validation）
代码落地时严禁一次性堆叠全部闭环参数，须按以下六个阶段逐级锁定并自动验证物理不变量（状态非负性、有界性、求解器容差收敛性）：

| 阶段 | 实现范围 | 定量验收判据 |
| :--- | :--- | :--- |
| **Phase 0** | 孤立 10D PER–TIM 单细胞核心 | DD 下收敛至稳定极限环，周期精确匹配 $24.135 \pm 0.05\ \mathrm{h}$；$k^{d,N}=0.45\ \mathrm{h^{-1}}$ 时匹配 $18.025 \pm 0.05\ \mathrm{h}$；12:12 LD（$\chi_i^{L}=1$）实现 24.0 h 稳定夹带且 $m_i^{p}, c_{i}^{(N)}$ 相位差约 $5\ \mathrm{h}$。 |
| **Phase 1** | 接入 `分子钟 → 电活动`（模块二，开环 $\beta_i^{A}=0$） | 无外源正弦驱动下，$V_i(t)$ 在 $[-65, -50]\ \mathrm{mV}$ 生理区间内自持振荡，$a_i(t) \in (0, 1)$ 不恒饱和；记录并核验 M 与 E 在 LD/DD 下的真实电位峰值时刻（ZT/CT）。 |
| **Phase 2** | 闭合单细胞 `电活动 ↔ 分子钟`（接入模块三，$\beta_i^{A} > 0$） | 扫描基础转录率完成分岔定位，分别标定 Regime A（$u_i=0$ 仍振荡）与 Regime B（$u_i=0$ 阻尼停振、$u_i=u^{\mathrm{WT}}$ 恢复极限环）两组工作点；测量单细胞周期与振幅随 $\beta_i^{A}$ 的连续变化曲线。 |
| **Phase 3** | Prototype A（`1M + 1E`）接入模块四（Dual PDF） | 验证 DD 下具有微小固有周期差的 M 与 E 通过 PDF 实现稳定锁相（$\Delta^{\mathrm{ME}}(t) \to \Delta^{\mathrm{ME},*}$）；对比单独开启电分支 $\gamma_i^{\mathrm{elec}}$ 与时钟分支 $\kappa_i^{\mathrm{PKA}}$ 的效应差异。 |
| **Phase 4** | Prototype B（`2M + 1E`）异质起搏器互同步 | 给两个 M 细胞赋予不同内禀参数（如 $v_i^{d,p}$ 或 $k_i^{\mathrm{in}}$ 差异产生 $1\text{–}2\ \mathrm{h}$ 固有周期差），验证 PDF 互耦合使 $R^{\mathrm{M}} \to 1$ 并稳定牵引 E 细胞；检验 $N_{\mathrm{M}}$ 归一化不变性。 |
| **Phase 5** | 四通路系统消融与仿真协议测试 | 固定工作点执行第 6 节消融与协议（`Pdf^0`、`PKA-R1dn`、`Kir2.1` 沉默、钙缓冲），在 $(A_i^{\mathrm{clock}}, A_i^{\mathrm{elec}}, R^{\mathrm{M}}, \Delta^{\mathrm{ME}})$ 空间输出完整诊断对照表。 |

---

## 9. 核心溯源参考文献清单

1. **Leloup, J.-C., & Goldbeter, A. (1998).** A model for circadian rhythms in *Drosophila* incorporating the formation of a complex between the PER and TIM proteins. *Journal of Biological Rhythms*, 13(1), 70–87.（模块一核心 10D 方程、基准参数、LD 夹带与光脉冲 PRC）
2. **Seluzicki, A., Flourakis, M., Kula-Eversole, E., et al. (2014).** Dual PDF signaling pathways reset clocks via TIMELESS and acutely excite target neurons to control circadian behavior. *PLoS Biology*, 12(3), e1001810.（模块四 PDFR–cAMP 双分支分叉：PKA 依赖型 TIM 稳定化 vs PKA 非依赖型急性去极化内向电流）
3. **Flourakis, M., Kula-Eversole, E., Hutchison, A. L., et al. (2015).** A conserved bicycle model for circadian clock control of membrane excitability. *Cell*, 162(4), 836–848.（模块二反相钠/钾漏电导驱动昼夜静息膜电位节律）
4. **Allen, C. N., Nitabach, M. N., & Colwell, C. S. (2017).** Membrane currents, gene expression, and circadian clocks. *Cold Spring Harbor Perspectives in Biology*, 9(5), a027714.（模块二与模块三：离子通道昼夜调控、电压门控钙内流及电活动向分子钟反馈综述）
5. **Tang, M., Cao, L.-H., Yang, T., et al. (2022).** An extra-clock ultradian brain oscillator sustains circadian timekeeping. *Science Advances*, 8(35), eabo5506.（模块二 M/E 反相静息膜电位实测范围、RMP 对放电模式的阈值门控，以及秒级 xCEO 边界说明）
6. **Helfrich-Förster, C., & Reinhard, N. (2025).** Mutual coupling of neurons in the circadian master clock: What we can learn from fruit flies. *Neurobiology of Sleep and Circadian Rhythms*, 18, 100112.（第 1 节网络拓扑：s-LNv 与 LNd 缺乏直接突触连接、旁分泌 PDF 耦合及 M/E 非对称响应）
7. **Liang, X., Holy, T. E., & Taghert, P. H. (2016).** Synchronous *Drosophila* circadian pacemakers display nonsynchronous $\mathrm{Ca}^{2+}$ rhythms in vivo. *Science*, 351(6276), 976–981.（M 与 E 细胞分子钟同步而胞内钙节律分相的实验依据）
8. **Gonze, D., Bernard, S., Waltermann, C., Kramer, A., & Herzel, H. (2005).** Spontaneous synchronization of coupled circadian oscillators. *Biophysical Journal*, 89(1), 120–129. & **Bernard, S., et al. (2007).** *PLoS Computational Biology*, 3(4), e68.（神经肽平均场耦合与网络维持阻尼振子节律理论）
9. **Diambra, L., & Malta, C. P. (2012).** Modeling the emergence of circadian rhythms in a clock neuron network. *PLoS ONE*, 7(3), e33912.（果蝇分子钟网络不同耦合作用位点对 DD 同步能力的影响对照）
