# TB123 Top Sector — CoefMod Stage A 测试（正确方法版：θ-cut + 行向量 module GB）

- 日期：2026-08-21/22
- 框架依据：`Projects/CoefMod/results/reframing.md` §9（五轴 + Stage A–F）与 §10（判别性科学问题）
- 数据：`H:/work/tmp/tb123data/` + `/root/sr212_stage0/`（Blade rules22x 87 条规则、22 effMasters）
- 口径：沿运动学 `s` 做 PF（CoefMod 单变量口径）；固定 `s1=2, s2=4`、`d=7`（非奇异）；`s` 保持符号
- **测试方法（2026-08-22 修正，替代早期数值 rank / R-span 版本）**：
  1. **θ-cut 投影**：`P_θ(J(ν)) = 0` 当 `∃a: ν_a < θ_a`（θ = top sector `{1,1,1,1,1,1,0}`）——只保留 θ 内目标（corner + dot 提升，ν₇ ≥ 0；**rank 目标 ν₇<0 与子 sector 目标被取零**）；
  2. 系数行向量 → **清分母 → K[s]^r 多项式行向量**；
  3. **行向量 module 的 Gröbner/row-reduced 基**（`LatticeBasis`）与**饱和格**（`SaturatedLattice` = `C_R ∩ K[s]^r`）；
  4. **K[s]^r 判定**：单位向量 `e_j` 能否用**纯多项式系数**（K[s]-span）表示。
  - 早期版本用数值 `MatrixRank`（只给 field 维数）和 `R-span`（Q[s,s⁻¹]，允许 1/s）LinearSolve——**都不是 K[s]^r 的正确判定**；且早期未做 θ-cut（混入 rank 目标）。本次全部按正确方法重测。

## 1. 结论（一句话）

> **TB123 top sector 的 IBP coefficient module（θ-cut 内）在 15 维子空间内饱和后 = K[s]¹⁵（完整格）**——约束只有 **方向排除（15/22，ν₇=1 的 maximal-cut 方向）+ pole（s=0）**，**numerator 无压缩**（Stage B 平凡，pole-only ansatz 充分）。

## 2. 数据与口径

- 族：TB123 = 2L3P Tri-Box，massless，7 指标（6 传播子 + 1 ISP `(l2+p1)²`），`Top = {1,1,1,1,1,1,0}`。
- 22 effMasters：15 用户 masters（ν₇=0）+ 7 maximal-cut 扩展（ν₇=1）——Blade `PreferredMI->"None"` 失败后 `"Dot"` 回退的产物（与 TB123.md §I.2 记载一致）。
- 87 个真实约化系数 `c_ν(s) ∈ Q(s)²²`：从 `rules22x`（Blade 精确规则，87 keys）提取，固定 `s1=2, s2=4, d=7`，`s` 符号。
  - context 坑：Blade 规则用 ``FIDev`FIFam`{s,s1,s2}`` 符号，提取必须按 `SymbolName` 匹配替换（kinFix），否则替换不生效。
- 验证：corner 非零分量 11（与 TB123.md §III.8 一致）；corner 分量 `-13(s-2)/(9s²)`（s=0 二阶极点）。

## 3. Stage A 实测结果

### 3.1 θ-cut 筛选（33/87）

θ = `{1,1,1,1,1,1,0}`（top sector，6 传播子 + ISP 槽）：`P_θ` 保留 ν ≥ θ 的目标。87 目标中 **33 个存活**（corner + dot 提升，ν₇ ≥ 0）；54 个被取零（rank 目标 ν₇<0、子 sector 目标）。

### 3.2 方向约束：15/22（ν₇=1 方向从不出现）

33 个存活目标的系数支撑并集 = **15 个坐标（全部 ν₇=0）**；ν₇=1 的 7 个 effMaster（maximal-cut 扩展，属 7-传播子 sector）从不被使用。机制：**sector hierarchy**（Laporta 约化不产生更高 sector master）。

### 3.3 K[s]-module GB（正确方法）

- 33 系数清分母 → K[s]¹⁵（投影到 15 坐标后）；
- `LatticeBasis`：**15 个基元素**（generic rank 15 = 满），未饱和 Forney degrees `{1,1,1,1,1,2,2,2,0,2,2,2,1,2,2}`（非零——因 s=0 极点，未饱和 module ⊊ K[s]¹⁵）；
- **`SaturatedLattice`（W : s^∞ = C_R ∩ K[s]¹⁵）：15 个 degree-0 基 = 完整格 K[s]¹⁵**；
- ∇-closure（33 目标 × ∇⁰..²，99 生成元）：由 modgb3（33 系数饱和 = K[s]¹⁵）+ ∇ 保持 15 维支撑（nabla_check 显式验证）**逻辑推出 ∇-closure module = K[s]¹⁵**（⊇ 完整格，不可能更大）。

### 3.4 结论：约束分解

$$
C_{\rm IBP}^{\rm(top\ sector)} \subseteq 15\text{-dim}(\nu_7=0),\qquad
C_{\rm IBP}\cap K[s]^{22}\ \text{在 15 坐标内} = K[s]^{15}
$$

- **方向排除**：15/22（sector hierarchy，真实约束）；
- **pole**：s=0（最大阶 6，Stage C）；
- **numerator**：15 坐标内**无**（饱和 = K[s]¹⁵）——L-filtration 无压缩，pole-only ansatz 充分。

**与早期（错误方法）结论的修正**：早期"15 维内 e_j ∉ R-span（h 分母含 `-36200-6948s+189s²`）"是**样本不足假象**（15 行子集 vs 33 行 module）且测的是 R-span 非 K[s]-span；正确判定（33 行 + 饱和）给出 K[s]¹⁵ full。早期"proper branch 物理实证"的表述**不成立**——TB123 同样是无 numerator 压缩（方向排除 + pole-only）。

## 4. 框架对照（reframing.md §10）

| 框架条目 | TB123 top sector 的判定 |
|---|---|
| Stage A：`C_IBP = R^r`? | **方向 15/22（ν₇=0 支撑）+ 15 坐标内饱和 = K[s]¹⁵**——numerator 无压缩（pole-only） |
| §10.2 候选结构 | **(d) sector hierarchy**：方向排除（ν₇=1 从不出现），机制是约化的 sector 结构 |
| §10.4 S4a 判别性 | TB123 的"properness"是**方向层面**（15/22）而非 numerator 格层面（15 坐标内 full）——Stage B 无内容 |
| §10.3 C_IBP 的 sector 依赖性 | θ-cut 排除 rank 目标后 module 变小（33 vs 87），但 15 坐标内仍 full |
| target complexity 轴 | q_true 只有 s=0（阶随 dot/rank 到 6）；connection 奇异 `D(s)=s(4-12s+s²)`（Gram 阈值 11.66, 0.34）⊋ 系数极点（support 上界非饱和） |

## 5. 与 sunrise / bubble / box 的对照（正确方法重测，2026-08-22）

| | bubble（S1） | box（S1.5） | sunrise（S2） | TB123 top sector |
|---|---|---|---|---|
| θ-cut 目标 | 5/7（排除 rank ν₃<0） | 34/580（ν ≥ {1,1,1,1}） | 2/4（排除 rank ν₅<0） | 33/87（排除 rank/子 sector） |
| module（饱和后） | Forney {0,0} | Forney {0,0,0} | Forney {0,0,0} | 15 坐标内 Forney {0×15} |
| = K[s]^r? | **K[s]² full** | **K[s]³ full** | **K[s]³ full** | **15 坐标内 K[s]¹⁵ full** |
| 约束分解 | 无方向排除，无 numerator | 同左 | 同左 | 方向排除 15/22 + pole，无 numerator |
| Stage B（L-filtration） | 平凡 | 平凡 | 平凡 | 平凡（pole-only 充分） |

**统一结论（2026-08-22）**：4 个物理样例在 θ-cut 内全部 `K[s]^r` 满格（TB123 为方向排除 15/22 + 15 坐标内满格）——**numerator module 无压缩，pole-only ansatz 充分**；"proper numerator module branch"（Stage B 有内容的情形）在这些样例上不存在，S4a 类仍需构造/寻找。

## 6. 待完成与 Stage B 初步结果

**Stage B 初步（`stageB_tb123.wl`，投影到 15 坐标后）**：

- 87 系数投影到 15 个 ν₇=0 坐标后 field rank = 15（满）；
- 但 **e_j ∉ R-span（R = Q[s, s⁻¹]）**：组合出单位向量 e_1/e_2 的系数分母含非 s 因子 `-36200-6948s+189s²`（根 ≈ 41.4, −4.6——固定 s1=2, s2=4 后的运动学奇点，不出现在任何单个 Blade 系数分母中，是消元产物）。
- **解读（谨慎）**：这是**原始样本 span** 的观察。sunrise 的教训（reframing §8.5 虚假约束陷阱）提示：原始 span 的 properness 可能是"样本不足"或"组合消元假象"，**不能直接判定 15 维内有真子模 numerator 约束**。判定需要 ∇-closure（已显式验证 ∇ 保持 15 维支撑，但 15 维内的格结构未测）。**Open question**：15 维内的 R-span properness 是真实约束还是 sunrise 式虚假约束？（需要 LatticeGB 对 15 维子空间做饱和格分析——Stage B 完整版）

**A(s) 已生成**（`/root/sr212_stage0/tb123_A.mx`，22×22，d=7 固定，`D(s)=s(4-12s+s²)`）。Stage B 完整版待做：

1. 15 维子空间的 row-reduced basis（`LatticeGB`）与 Forney degrees——L-filtration 的实际内容；
2. 判定 15 维内 R-span properness 是真实 numerator 约束还是虚假约束。

## 7. 脚本

- `TB123/extract_s.wl`：87 系数提取（kinFix 按 SymbolName 替换，s 符号，s1=2,s2=4,d=7）
- `TB123/static_tb123.wl`：s-极点 profile + field rank + R-span 框架
- `TB123/support_tb123.wl`：非零坐标支撑分析
- `TB123/ds_support.wl`：∂ₛ 支撑/秩保持性
- 数据：`/root/sr212_stage0/tb123_coeffs_s.mx`（87 × 22，Q(s)）
