# Reduction Bootstrap：仅用积分族性质约束约化系数的算法纲领

> **命名**：Module Bootstrap for Reduction Coefficients（约化系数的模 bootstrap）。
> 与 Landau bootstrap（arXiv:2410.02424）同谱系——由解析结构圈定有限参数 ansatz、以自洽性压缩、以少量外部输入封口——但对象不同：这里 bootstrap 的是 **IBP 约化系数**（有理函数），而非积分本身的函数值 [^1^]。

---

## 0. 问题设定与核心思想

设某相空间变量 $s$（可以是运动学变量、辅助质量 $\eta$、或维数参数 $d$），目标积分约化到 $N$ 个主积分：

$$
J(s)=\sum_{i=1}^{N} c_i(s)\,J_i(s),\qquad
c_i(s)=\sum_{a}\sum_{k=1}^{K_{i,a}}\frac{c_{i,a,k}}{(s-s_a)^k}+(\text{多项式部分}).
$$

**问题**：只用主积分（积分族）的性质——即微分方程系统

$$
\frac{d\vec J}{ds}=A(s)\,\vec J
$$

所定义的**微分模** $(V,\nabla)$ 的不变量——能把留数 $c_{i,a,k}$ 约束到什么程度？

**核心结论**（本纲领的三条支柱）：

1. 常点处的 Taylor 匹配本身不约束 $c$；纯主积分约束全部来自**对 $J$ 的解析性假设**（$J$ 在 $s_a$ 正则 ⟹ 右边极部齐次消去）。
2. "$\ell_n$ 待定的标量 Picard–Fuchs 约束" $\sum_n\ell_n\mathcal D^n c=0$ 是**空的**（$N+1$ 个 $N$ 维向量必然线性相关）；实质约束来自**基本解矩阵 $S_a(s)$ 的 jet 定义的逐点可允 Laurent 尾子空间**。
3. 模只确定"所有解的空间"，不确定"$J$ 是哪一个解"；残余自由度 = $J$ 在各 $s_a$ 处的局部解组合常数，必须由**一项** per-$J$ 数据（边界值/割/区域展开）封口。

---

## 1. 理论准备

### 1.1 微分模 $(V,\nabla)$

- $V=\mathbb Q(s)^N$：主积分的形式线性组合空间；联络 $\nabla v=v'-vA$（行向量约定）；$\vec J$ 是平坦截面。
- 族中每个积分 $J=c\cdot\vec J$ 是同一联络同一解的不同配对。**模是族性质，与目标积分无关。**
- 等价地，$V$ 是 $\mathcal D=\mathbb Q(s)\langle\partial_s\rangle$ 上的左模（D-模）；几何上是 twisted de Rham 上同调及其 Gauss–Manin 联络，约化系数是与对偶模（twisted 余同调）的配对，即相交数 [^2^][^3^]。

### 1.2 模的不变量（算法的全部原料）

| 不变量 | 定义 | 用途 |
|---|---|---|
| 奇点集 $\operatorname{Sing}(\text{模})$ | 模的规范不变奇异轨迹 | 候选极点集（经表观奇点剪枝） |
| 局部指数多重集 $\{\rho_{a,j}\}$ | $s_a$ 处 indicial 方程的根 | 允许的局部行为、$K_a$ 的来源 |
| 共振 / $\log$ 结构、Poincaré rank | $E_a$ 的 Jordan 结构 | 分块消去条件 |
| 基本解矩阵 jet $S_a(s)$ | $\vec J=S_a(s)(s-s_a)^{E_a}$ | 消去矩阵的系数 |

### 1.3 标量 PF 算子与表观奇点（关键澄清）

- **cyclic vector 方法**：取 $v_0$，在行向量上定义 $\mathcal Dv:=v'+vA$，求 $v_0,\mathcal Dv_0,\dots,\mathcal D^Nv_0$ 在 $\mathbb Q(s)$ 上的首次线性相关，得 $L_{\text{cyc}}=\sum_{n=0}^N\ell_n\partial_s^n$。
- **$L_{\text{cyc}}$ 依赖 $v_0$，模不依赖**。不同积分 $J$ 的标量算子 $L_J$ 是 $L_{\text{cyc}}$ 的右因子：$\operatorname{Sing}(L_J)\subseteq\operatorname{Sing}(L_{\text{cyc}})$，一般 $J$ 取等号；局部指数取自模的指数多重集子集。
- **首项系数零点集是超集**：
$$
\{\ell_N=0\}=\underbrace{\operatorname{Sing}(\text{模})}_{\subseteq\{A\text{ 的极点}\}}\ \cup\ \underbrace{\{\Delta_{v_0}=0\}\text{ 中的表观奇点}}_{v_0\text{ 依赖}},
\qquad
\Delta_{v_0}=\det[v_0;\mathcal Dv_0;\dots;\mathcal D^{N-1}v_0].
$$
- **取单位向量 $v_0=e_i$ 不能消去表观奇点**。例：$A=\begin{pmatrix}0&s\\1&0\end{pmatrix}$（全平面正则），$v_0=e_1$ 给出 $\Delta_{e_1}=s$，标量方程 $y_1''-\frac1s y_1'-sy_1=0$ 在 $s=0$ 有表观奇点。只有伴随形（companion form）系统免费避免此问题。
- 退化 $v_0$ 也可能**丢失**真奇点 ⟹ 用随机/多个 $v_0$ 取并集。

### 1.4 奇点分类：物理 vs. spurious

对候选奇点 $s_a$，需要区分两类：

- **物理奇点**：对应费曼积分的 Landau 奇点或阈值。在此处 $J(s)$ 和 $M_i(s)$ 均出现分支或极点。例如：$s=0$ 处的无质量伪阈值，$s=4m^2$ 处的正常双粒子阈值。
- **spurious（虚假）奇点**：仅因基的选择或规范固定引入，物理积分在该处必须全纯（无极点、无分支）。判据：能否通过全纯基变换 $M_i' = T_{ij} M_j$ 消除该奇点；若能，即为 spurious。

**关键观察**：哪些 Landau 奇点表现为 $A(s)$ 的极点是 $d$ 依赖的。例如 bubEqual 在 $d=6$ 时 $s=0$ 与 $s=4$ **均为** $A(s)$ 的极点（解析验证：$A_{22}=\frac{2(s-2)}{s(s-4)}$，两极点留数矩阵特征值均为 $\{1,0\}$，差为整数 → 均共振），在 $d=7/3$ 时亦然。这意味着 spurious/physical 的分类也依赖于维数选择。

| 奇点类型 | $A(s)$ 行为 | Bootstrap 约束类型 |
|----------|------------|-------------------|
| Landau + pole | 极点 | **Joint**：D-module tail space + Landau（最强） |
| Landau only | 正则 | 被基吸收；或 per-target 指数界 |
| Pole only | 极点 | D-module 齐次约束 |
| Irregular | 非正则奇点 | Stokes / 渐近界 |

### 1.5 $c_i$ 极点来源的分类

| 情形 | $s_a$ 的性质 | 消去机制 |
|---|---|---|
| (a) 基底赝极 | 连 $A$ 都正则；来自 $\det\mathcal M$ 零点 | Taylor 型齐次消去；好基底中应消失 [^4^] |
| (b) 系统奇点但非 $J$ 奇点 | $A$ 有极点（子拓扑阈值/伪阈值/表观奇点），$J$ 正则 | 组合须落入局部单色群不变子空间 |
| (c) $J$ 的真奇点 | $J$ 的 Landau 奇点 | 留数匹配 $J$ 的奇异首项（非齐次，需 per-$J$ 数据） |

注意非蕴含关系：$c_i$ 在 $s_a$ 有极点不要求任何 $J_i$ 在 $s_a$ 奇异（情形 a）；反之亦然。

---

## 2. 算法：Reduction Bootstrap

**输入**：族的微分方程矩阵 $A(s)$（$N$ 个主积分）。
**输出**：有限参数拟设
$$
c_i(s)=\sum_{a\in\mathcal S}\sum_{k=1}^{K_a}\frac{c_{i,a,k}}{(s-s_a)^k}+\sum_{m=0}^{d_\infty}p_{i,m}s^m,
\qquad
c_{\cdot,a,k}\in\mathcal V_a^{(k)}\ (\text{显式线性子空间}),
$$
及参数总数 $\dim=\sum_{a,k}\dim\mathcal V_a^{(k)}+N(d_\infty+1)+\#\{\text{允许指数的离散选择}\}$。

### 第 0 步（可选，强烈建议）：基底预处理

- 用 Libra 类算法将 $A$ 规范到 Fuchsian/$\epsilon$-form [^5^]，或执行 Smirnov–Smirnov 好基底算法 [^4^]。
- **效果**：消除情形 (a) 的 $\det\mathcal M$ 赝极，最小化后续候选集。
- 若跳过：候选集须并入 $\det\mathcal M(s)$ 的零点，并依赖第 4 步诊断兜底。

### 第 1 步：候选极点集 $\mathcal S$

1. 取 $v_0=e_1$，cyclic vector 方法求 $L_{\text{cyc}}$，取首项系数零点；
2. 再取若干**随机** $v_0$ 重复，**取并集**（防欠包含；过包含由第 3 步自动剪除）；
3. （交叉验证，可选）与 $\epsilon$-form 极点集 / Landau 判别式轨迹（可自动化 [^6^]）/ symbol 字母零点比对。

得 $\mathcal S=\{s_a\}\cup\{\infty\}$。

### 第 2 步：逐点局部不变量

对每个 $s_a$ 做 $A$ 的 Frobenius/Levelt 分析：

- indicial 方程 ⟹ 指数多重集 $\{\rho_{a,j}\}$、共振/$\log$ 结构、Poincaré rank；
- 形式基本解 $\vec J=S_a(s)(s-s_a)^{E_a}$，$S_a$ 展开到足够阶；
- $\infty$ 处同样处理。

**逐点分类**：
- 全部 $\rho_{a,j}$ 为非负整数、无 $\log$、单色群平凡 ⟹ **表观/正则点**；
- 否则 ⟹ **真奇点**。

### 第 3 步：可允 Laurent 尾空间与阶数上界 $K_a$（核心步骤）

在 $s_a$ 处，$c$ 的 Laurent 尾必须使 $c\cdot\vec J$ 实现模允许的局部行为：

$$
\big[\,c(s)\,S_a(s)\,\big]_{\text{禁区}}=0,
$$

"禁区"= 低于允许指数的分量（正则点：全部负幂与 $\log$ 系数）。这是关于尾系数 $\{c_{i,a,k}\}$ 的**逐阶线性系统**（消去矩阵由 $S_a$ 的 jet 构成，纯主积分数据）。

执行：

1. 从 $K=1$ 起逐阶加深极点 ansatz，记录可允零空间维数 $d_a(K)$；
2. $d_a(K)$ 非增并稳定（消去理想有限生成）⟹ 稳定阶记为 $K_a$，稳定空间为 $\mathcal V_a$；这给出**涌现的极点阶上界**（一般情形正则点上 $d_a$ 降到 0，对应"一般联络无有理伴随解"）；
3. 若 $\mathcal V_a=\{0\}$ ⟹ **从 $\mathcal S$ 删除 $s_a$**（表观奇点在此自动剪除）；
4. 真奇点：允许指数取遍多重集各 $\rho_{a,j}$，可允空间为相应仿射子空间之并；每个分支对应目标积分可能含有的局部解（有限离散自由度）；
5. 共振点：按 Jordan 块分块处理，$\log$ 系数消去与负幂消去耦合。

### 第 4 步：相容性诊断（自检）

- 第 3 步后 $\mathcal S$ 为空但已知约化系数非多项式 ⟹ 欠包含：增加 $v_0$ 或并入 $\det\mathcal M$ 零点，回第 1 步；
- 某 $s_a$ 物理上必须非空（割分析表明 $J$ 有阈值）但零空间平凡 ⟹ 检查 $S_a$ 展开阶数与共振处理。

### 第 5 步：无穷远与多项式部分

由 $\infty$ 处指数给出多项式次数上界 $d_\infty$（Fuchsian 情形直接由 $\{\rho_{\infty,j}\}$ 的离散读出）。

### 第 6 步：组装拟设

按输出形式组装，逐层留数限制在 $\mathcal V_a^{(k)}$ 内，计数自由参数。

### 第 7 步（唯一的 per-$J$ 入口）：封口

残余自由度 = $J$ 在各 $s_a$ 的局部解组合常数（连接常数）。输入**一项**目标积分数据定死，任选其一：

- 某点边界值/展开首项（如 $s\to0$ 或 Euclidean 点）；
- $s$ 道割在某 $s_a$ 的非零首项（同时决定该点走真奇点分支还是常点分支）；
- expansion by regions 的渐近首项。

---

## 3. 辅助质量 $\eta$ 框架下的系统实现

辅助质量法通过给某个传播子添加质量项 $\eta$，为积分族引入一个可微参数。这让我们可以：
- 建立关于 $\eta$ 的封闭微分方程；
- 利用 $\eta\to\infty$（退耦极限）和 $\eta=0$（目标物理点）的边界条件；
- 用解析约束直接构造出任意积分 $J(\eta)$ 到主积分基 $\vec{M}(\eta)$ 的约化关系。

### 3.1 准备工作：引入 $\eta$ 并构造微分方程

1. **选择传播子**：在积分族的一条传播子中加上 $\eta$，即分母变为 $\cdots(l^2 - m^2 - \eta)$。
2. **定义主积分基**：选定一组线性无关的积分 $\vec{M}(\eta)$，要求在 IBP 和维度移位下封闭。通常可取原积分族的 sector 主积分，每条传播子允许有不同幂次。
3. **推导微分方程**：对 $\vec{M}(\eta)$ 关于 $\eta$ 求导，并用 IBP 将结果重新表示为主积分的线性组合。得到

   $$ \frac{\partial}{\partial\eta} \vec{M} = A(\eta) \vec{M},\qquad A(\eta) = \sum_{\alpha} \frac{A^{(\alpha)}}{\eta-\alpha}. $$

   这一步可利用自动工具（如 `LiteRed`、`Kira` 配合微分方程功能）完成。

### 3.2 奇点辨识与分类

- 找出 $A(\eta)$ 的所有极点位置 $\alpha$（通常是有理数或符号量）。
- **物理奇点**：
  - $\eta = 0$：对应原物理积分，是当然的物理奇点。
  - $\eta \to \infty$：辅助质量无穷大，传播子退耦，通常对应一个更简单的子积分族。
  - 某些有限 $\eta$ 可能对应 Landau 奇点（例如当 $\eta$ 使得修正后的传播子与其它传播子出现阈值）。
- **spurious 奇点**：其余不能归属于物理奇点的有限极点。它们不应对应任何物理分支。

### 3.3 目标积分 $J(\eta)$ 的约化拟设

对每个待约化的积分 $J(\eta)$，假设约化形式：

$$ J(\eta) = \sum_i R_i(\eta) M_i(\eta),\qquad R_i(\eta) = \sum_{\alpha\in\Sigma} \sum_{k=1}^{K_\alpha} \frac{c_{i,\alpha}^{(k)}}{(\eta-\alpha)^k} + \sum_{n=0}^{N_i} p_{i,n} \eta^n. $$

多项式最高次数 $N_i$ 由 $\eta\to\infty$ 时 $J(\eta)$ 与 $M_i(\eta)$ 的量纲分析（标度行为）预估。

### 3.4 获取主积分在奇点处的渐近数据

这是完全代数化的步骤：
- 对于每个奇点 $\alpha$（包括 $\infty$），从留数矩阵 $A^{(\alpha)}$ 出发，利用 Frobenius 方法计算 $M_i(\eta)$ 在 $\eta=\alpha$ 附近的广义幂级数展开（含可能的对数及负幂次）。
- 这些展开系数是已知常数（或有理数、Gamma 值等），**可通过微分方程递推获得**，无需再做积分。

### 3.5 施加解析约束

**A. 在 spurious 奇点 $\alpha_s$：**
   - 将 $R_i(\eta)$ 的极点项与 $M_i(\eta)$ 的渐近级数相乘，要求所有 $(\eta-\alpha_s)^{-m}$ 项及 $\log(\eta-\alpha_s)$ 项的系数恒为零。
   - 这给出关于系数 $c_{i,\alpha_s}^{(k)}$ 的齐次线性方程。方程数量通常足以大幅减少自由参数。

**B. 在物理奇点 $\eta=0$：**
   - 利用区域展开（或对已知简单积分的匹配）获得 $J(\eta)$ 在 $\eta\to0$ 的奇异首项。若原积分在 $\eta=0$ 处有限，则 $J$ 无极点，且其泰勒展开可由原积分值确定。但对约化关系而言，我们只需要 $J$ 奇异部分的形式来匹配。
   - 令 $\sum R_i M_i$ 的奇异部分与 $J$ 的奇异部分一致，得出非齐次方程。

**C. 在 $\eta\to\infty$ 边界：**
   - 利用物理信息：当 $\eta\to\infty$ 时，带 $\eta$ 的传播子收缩，原积分退化为少一条传播子的积分族。此退耦极限下的 $J(\infty)$ 与 $\vec{M}(\infty)$ 的关系通常是可解析求得的（甚至可直接是更低圈的约化结果）。
   - 将拟设两边都做 $1/\eta$ 展开，令逐阶系数匹配。这给出关于多项式系数 $p_{i,n}$ 以及极点系数 $c_{i,\alpha}^{(k)}$ 中尚未被确定的部分的方程。

### 3.6 求解线性系统与验证

- 汇集从(A)(B)(C)得到的所有线性方程，它们构成关于全体待定系数的封闭方程组。
- 因约束个数恰好等于未知量个数（若拟设正确），可唯一解出所有系数。
- 将解得的 $R_i(\eta)$ 代回原式，可在某非奇点数值验证等式，确保无误。
- 最终取 $\eta\to0$，即得原物理积分 $J(0)$ 到主积分 $M_i(0)$ 的约化关系。

---

## 4. 伪代码

```
输入: A(s)  (N×N 有理矩阵)
输出: S, {K_a}, {V_a^{(k)}}, d_inf, 参数空间维数

# 第0步（可选）
A ← EpsilonForm(A)            # Libra / 好基底

# 第1步：候选集
S ← {}
for v0 in {e1} ∪ {若干随机有理向量}:
    L ← CyclicVector(A, v0)   # ℓ_n: 首次线性相关的系数
    S ← S ∪ Zeros(LeadingCoeff(L))
S ← S ∪ {∞}

# 第2步：局部不变量
for a in S:
    {ρ_aj}, E_a, S_a(s) ← FrobeniusAnalysis(A, s_a, 阶数足够)
    class[a] ← (全为非负整数指数 且 无log 且 单色群平凡) ? 正则 : 真奇点

# 第3步：可允尾空间
for a in S:
    K ← 0;  d_prev ← ∞
    loop:
        K ← K + 1
        M_K ← 消去矩阵( S_a 的 jet, 禁区 = 低于允许指数的分量, 极点阶 ≤ K )
        V_K ← NullSpace(M_K)
        if dim(V_K) == d_prev:  K_a ← K;  V_a ← V_K;  break
        d_prev ← dim(V_K)
    if V_a == {0}:  S ← S \ {a}          # 表观奇点剪枝

# 第4步：诊断
if S 为空 且 已知系数非多项式: 并入 det(M) 零点或增加 v0, 回第1步

# 第5步
d_inf ← InfinityExponentBound(E_∞)

# 第6步
返回 拟设与参数计数

# 第7步（唯一 per-J 输入）
用 边界值 / s道割首项 / 区域展开首项 固定组合常数
```

---

## 5. 各阶段数据来源一览

| 步骤 | 输出 | 来源 | 是否纯族性质 |
|---|---|---|---|
| 0 | 好基底 | $A$ 本身 | ✔ |
| 1 | $\mathcal S$ | cyclic vector / Landau / letters | ✔ |
| 2 | 指数、$S_a$、单色群 | Frobenius 分析 | ✔ |
| 3 | $K_a$、$\mathcal V_a^{(k)}$ | $S_a$ 的 jet | ✔ |
| 4 | 诊断 | 相容性 | ✔ |
| 5 | $d_\infty$ | $\infty$ 处指数 | ✔ |
| 6 | 拟设 | 组装 | ✔ |
| 7 | 定死 $c$ | 边界/割/区域展开 | ✘（唯一入口） |

---

## 6. 讨论过程中确立的逻辑要点（备查）

1. **常点 Taylor 匹配不约束 $c$**：$J^{[m]}(s_0)=\sum_i c_i^{[m-n]}J_i^{[n]}$ 只是插值恒等式；纯主积分约束全部来自"$J$ 在某候选点正则"这一解析假设下的齐次极部消去。
2. **一步伴随方程 $c'+cA=d$ 在无源时几乎不给约束**：$d$ 的极点阶无先验上界，连最高阶留数方程都带未知右端（除非假设 $d$ 极点阶有界）。
3. **标量 PF（$\ell_n$ 待定）是空约束**：$N+1$ 个 $N$ 维向量必然相关；加上模相容极点条件后仍自动成立（$\ell_n$ 为子式，分母不出候选集）。
4. **实质约束 = 逐点可允 Laurent 尾子空间**：由 $S_a$ 的 jet 与指数多重集定义的有限秩线性系统；极点阶上界是秩稳定的涌现结论。
5. **$L_{\text{cyc}}$ 给舞台不给剧本**：候选点集 + 局部指数；其首项系数零点是模奇点集的**超集**（含 $v_0$ 依赖的表观奇点，单位向量也不例外），过包含由第 3 步剪枝，欠包含由多 $v_0$ 并集防范。
6. **好基底 ⟺ 紧拟设**：基底越好，族数据对 $c$ 的约束越紧；$\det\mathcal M$ 零点是好基底极限下应当消失、且消去零空间维数趋于零的点 [^4^]。

---

## 7. 方法优势与适用范围

- **绕过了大型 IBP**：将约化问题转化为微分方程奇点处的局部线性代数，系统规模由奇点数量和主积分个数决定，远小于 IBP 方程。
- **解析完成约化**：获得的约化关系是对整个 $\eta$ 平面的解析函数，可作为后续微分方程求解主积分的输入。
- **适用于多尺度**：当传统 IBP 因代数复杂度难以完成时，辅助质量流配合解析约束提供了一条可行路径。
- **可自动化**：微分方程推导、Frobenius 展开、方程匹配等步骤均可通过符号计算实现。

---

## 8. 局限与诚实声明

1. 算法**各构件**均有文献支撑：D-模/参量湮灭算子 [^2^]、Libra [^5^]、好基底定理 [^4^]、相交数局部 Laurent 配对 [^3^]、Landau 自动化 [^6^]；但**以此完整纲领成文的算法目前文献中尚未出现**，属新组合。
2. 第 3 步秩稳定的**终止性证明**（消去理想有限生成性在非 Fuchsian/共振情形的技术细节）尚需补强。
3. 共振点的 Jordan 分块与 $\log$ 耦合使实现比陈述复杂。
4. 多变量（多个相空间变量同时展开）的系统化目前只有部分文献覆盖，属理论上自然、尚未系统化的方向。

---

## 参考文献

[^1^]: M. Hannesdottir, S. Mizera, et al., *Landau bootstrap*, arXiv:2410.02424.
[^2^]: T. Bitoun, C. Bogner, R. P. Klausen, E. Panzer, *Feynman integral relations from parametric annihilators*, Lett. Math. Phys. 109 (2019) 497–564, arXiv:1712.09215.
[^3^]: V. Chestnov, H. Frellesvig, F. Gasparotto, M. K. Mandal, P. Mastrolia, et al., *Intersection Numbers, Polynomial Division and Relative Cohomology*, arXiv:2401.01897.
[^4^]: A. V. Smirnov, V. A. Smirnov, *How to choose master integrals*, Nucl. Phys. B 960 (2020) 115213, arXiv:2002.08042.
[^5^]: R. N. Lee, *Libra: a package for transformation of differential systems for multiloop integrals*, arXiv:1908.02884 (及 2012.00279 更新版).
[^6^]: A. Correia, J. Giroux, S. Mizera, *SOFIA: Singularities Of Feynman Integrals Automatized*, Comput. Phys. Commun. 320 (2026) 109970, arXiv:2503.16601.

其他相关工作：J. Usovitsch, *Factorization of denominators in IBP reduction*, arXiv:2002.08173；F. Bertolini, F. Fontana, T. Peraro, *CALICO*, arXiv:2506.13653。
