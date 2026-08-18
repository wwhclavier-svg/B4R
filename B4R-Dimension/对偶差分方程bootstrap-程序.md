# 解析约束 + 采样重构的约化系数 bootstrap（TB123 算例验证）

> **程序**: `H:/work/tmp/bootstrap_tb123.wl`（Mathematica，WSL 运行）
> **日期**: 2026-08-17
> **状态**: 核心机制（极点消除匹配方程 + k_max 递增）已验证——corner/dot1/rank1 三目标重构与 Blade 精确一致。

## 目标与思想

不依赖 Laporta/BladeReduce 求解全 IBP 系统，仅由 **Blade 生成的 DRR 矩阵 R(d)**、**U 单项式**、**极点结构 + 吸收约束**出发，重建目标积分的约化系数 $c_\nu(d)$（22 个 effMaster 上的有理函数）。

核心思想：约化系数是 $d$ 的有理函数，其**极点结构**（位置 + 阶数）可由 DRR 的奇异点集先行确定；极点主部（残量）由**对偶差分方程的逐阶匹配**（极点消除匹配方程）+ **吸收约束**（残量 ∈ ker[leading-order 矩阵]ᵀ）+ **主积分归一化**钉死；未知量经**采样重构**（FiniteFlow 有限域 + CRT）精确求解。

## 算法步骤

### Step 1 — 极点候选集（rank/dot 界定范围）

奇异点集 $S$ = det R 零点/极点 + R 元素极点（逐元素分母扫描）。范围端点：
- $d_R$ = 最小 det R 零点（下界端点）；TB123: 8/3
- $d_L$ = 最大 det L 零点（上界端点），$L(d) = R(d+2)^{-1}$（闭包），det L 零点 = det R 极点 − 2；TB123: 4

对目标 $\nu$（rank $r = -\nu_7$，dot $d = \sum_a \max(0, \nu_a-1)$）：

$$P(\nu) \subseteq [\,d_R - 2\,\mathrm{rank},\; d_L + 2\,\mathrm{dot}\,] \cap (S \cup \{s_0 \pm 2k\})$$

验证：corner (r=0,d=0) 区间 [8/3,4] ⊇ {4} ✓；dot4 集中 3+3 (d=4) 区间 [8/3,12] ⊇ {4,6,8,10,12}（恰到上界）✓。

### Step 2 — 极点主部 ansatz（k_max 递增分层）

$$c_\nu(d) = \sum_{d_0 \in P(\nu)} \sum_{k=1}^{k_{\max}} \frac{r_{d_0,k}}{(d-d_0)^k} + P_\nu(d)$$

$r_{d_0,k}$ 为 22 维未知残量向量，$P_\nu(d)$ 为多项式部分（次数 degPoly，由渐近界定）。

### Step 3 — 极点消除匹配方程（从下至上）

对偶方程 $c_\nu(d_0)\cdot R(d_0+2) = \sum_\alpha U_\alpha\,[\prod_a(\nu_a+\alpha_a-1)_{\alpha_a}]\,c_{\nu+\alpha}(d_0+2)$ 在每个候选极点 $d_0$ 做 Laurent 展开，逐阶匹配（最负阶起、从下至上）：

$$\sum_k r_k \cdot R_{n-k}(d_0+2) = \sum_\alpha U_\alpha\, (\nu)^{\alpha}\, s_n^{(\alpha)}$$

其中 $(\nu)^{\alpha} = \prod_a (\nu_a)^{\alpha_a}$（上升 Pochhammer 记号，$\alpha_a\in\{0,1\}$ 时与 Theory.md 的 $(\nu+\alpha-1)_{\alpha}$ 一致）。实现上直接对 $E(d) = c_\nu(d)\cdot R(d+2) - \sum_\alpha U_\alpha (\nu)^{\alpha}\, c_{\nu+\alpha}(d+2)$ 在每个候选极点用 `SeriesCoefficient[E, {d, p, n}]` 提取逐阶系数并令其为零（避免全局 `Together`，稳健）。

### Step 4 — 约束（含核约化）

- **主积分归一化**：$c_{m_i} = e_i$（常数，无极点）——非齐次边界；
- **核约化（极点主部约束）**：吸收极点处残量 $r \in \ker[\mathrm{leadM}(sp)]^T$，**按核基参数化** $r = \sum_j a_j\, u_j$（$u_j$ 为核基向量）——把每个残量从 22 维压到核维（TB123：sp=5 处 3 维、sp=8/3、10/3 处 6 维、sp=6/4 处 19 维）；传播极点（leadM 可逆、核维 0）残量自由、由平衡方程定；
- **多项式部分**：渐近次数界 + generic d 采样。

核约化实测减幅（per-target）：corner 242→198（18%）、rank1 418→296（29%）；全闭包时收益更大（吸收极点落在低维核）。

### Step 5 — k_max 递增扫描（核心策略）

**从最小 k_max=1 开始逐级递增**：每级把已被更小 k_max 参数化的自由度代入为已知量删去，只求新增的更高阶残量：
- 若某极点真实阶 > 当前 k_max，首阶匹配方程无解/不一致 ⟹ 信号升 k_max；
- 不同 k_max ⟹ 不同解空间；每级解空间 = 上级解空间投影 + 本级新增自由度；
- 终止于物理上界 max(2L, L)（L=2 → 4）或收敛。

### Step 6 — 采样重构（FiniteFlow）

未知量（残量 + 多项式系数）的线性方程组用 `FFSparseSolve[eqs, vars]`（有限域采样 + CRT）精确重构。小规模 MVP 用精确 `LinearSolve`/`RowReduce`/`NullSpace` 交叉验证。

## 验证结果（TB123，固定运动学 s=3, s1=2, s2=4，精确有理数）

| 目标 | 候选极点 | kmax=1 | kmax=2 |
|---|---|---|---|
| corner `{1,1,1,1,1,1,0}` | {8/3, 3, 10/3, 4} | 无解（检出 2 阶极点） | **唯一解，重构 == Blade** |
| dot1 `{2,1,1,1,1,1,0}` | {8/3,3,10/3,4,14/3,5,16/3,6} | 无解 | **唯一解，重构 == Blade** |
| rank1 `{1,1,1,1,1,1,-1}` | {2/3,1,4/3,2,8/3,3,10/3,4} | 无解 | **唯一解，重构 == Blade** |

- 候选极点集**超覆盖**（含非实际极点），匹配方程自动把多余残量解为零；
- k_max 递增正确检出极点真实阶（corner/dot1/rank1 的 4 极点均为 2 阶，k=1 无解 → k=2 唯一解）。

## 现状与下一步

- ✅ **per-target 机制验证**：给定极点结构 + 吸收约束 + 对偶方程匹配，约化系数被唯一确定并与 Blade 精确一致（MVP 阶段伙伴系数暂取自 Blade 作脚手架）。
- ✅ **数值版验证**（`program/bootstrap_numeric_tb123.wl`，2026-08-17 已并入 clean 模式并删除原文件，见 `program/README.md` 集成说明）：伙伴数据改由**固定 d 的数值后端** `numBackend[nu, d0]`（可替换）逐项数值化，generic d 采样重构——corner/dot1/rank1 三目标 == Blade True。修复了"采样点未避开伙伴极点 → rhs 发散 → 系统无解"的根因（详见 README 踩坑记录）。
- ⚠️ **全闭包 bootstrap**（伙伴也未知、去 Blade 依赖）进行中：corner 1 步闭包（12 目标、~6500 未知量）的解空间诊断在建方程阶段；F 塔（dot 方向）开放的结构性问题需要渐近边界或更紧的闭包处理。
- 下一步：全闭包求解（FiniteFlow 稀疏求解替换精确求解）、符号运动学采样重构、自动 k_max/解空间扫描。

## 数据与脚本

- R 矩阵: `sr212_tb123_R15.mx`（22×22, 符号运动学；Windows 备份 `tmp/tb123data/`）
- 规则（验证用）: `sr212_tb123_rules22x.mx`（87 条 Blade 规则）
- 主程序: `program/bootstrap_tb123.wl`；诊断: `program/dev/bootstrap_diag.wl`、`program/dev/bootstrap_full.wl`
