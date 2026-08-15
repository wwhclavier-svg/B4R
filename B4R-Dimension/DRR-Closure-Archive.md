# B4R-Dimension 子任务归档：约化系数 d 极点/零点 + DRR 闭合（2026-08-13）

> 本归档记录 sunrise（SR212）家族上，约化系数关于 `d` 的极点/零点结构、与主积分极点/零点及 DRR 极点/Det 零点的关系，以及在验证 raising/lowering DRR 互逆过程中发现的 FIDev 问题。
> 兄弟文档：`ReductionCoeffPoles.md`（约化系数极点表）、`Status-Archive-2026-08.md`（核心纲领验证，原 Status §1–§10）。

---

## 0. 目标（本子任务）

在具体例子上：

1. 得到 **约化系数关于 `d` 的极点与零点结构**；
2. 与 **主积分的极点/零点** 比较；
3. 确认与 **DRR 的极点** 及 **Det 零点** 的关系；
4. 验证 raising/lowering DRR 的互逆（闭合）。

**当前状态（2026-08-14 更新）**：约化系数极点已获得系统数据；FIDev 的 DRR 关系准备中发现并修复的问题（含 2026-08-14 的单项式变量序根因修正，见 §2.2 与 UsageNotes B4 坑 1）已全部解决；**`L=2`（sunrise）DRR 闭合在修复后精确成立**——massive 8×8 与 massless 2×2 均验证 `C(d+2)L(d)=L(d-2)C(d)=I`（符号零矩阵）。旧"无质量下 2/3 归一化因子"是错位单项式 bug 的产物，**不是真实归一化问题**（详见 §3.1 更新与 `B4R-Dimension.md` §3 ⚠ item 6）。

---

## 1. 约化系数关于 d 的极点/零点（已归档于 ReductionCoeffPoles.md）

### 1.1 家族与主积分

- 文献 sunrise 定义：2-loop、3 传播子围成圈 + 1 外动量（1612.06637）。
- FIDev `SR212-3m`：topsector 传播子 `{1,3,5}`，相对 ISP `{2,4}`。
- 完整主积分基 **8 个**（corner 约化确定）：
  `j[1,0,1,0,0]`, `j[1,1,1,0,0]`, `j[0,1,0,1,1]`, `j[0,1,-1,1,1]`, `j[1,0,1,0,1]`, `j[1,-1,1,-1,1]`, `j[1,1,1,1,0]`, `j[1,1,1,1,1]`。

### 1.2 d 极点（rank 扫描）

- 纯 ISP（dot=0）目标：rank≤2 无 d 极点；rank=3 出现 `{0, 2/3}`；rank=6 达 `{-2,-4/3,-2/3,0,2/3}`。
- 极点落在 **`2k/3` 格点**（`(L+1)=3`）；`d=0` 在 rank≥4 变二重。
- 机制：LP 表示 `Γ(3d/2 - ν)` 的极点格点 `2ν/3`；约化系数极点 = 该格点**去掉前导 `{2, 4/3}`**（被主积分共享奇点抵消）。

### 1.3 运动学极点

- dot≥1 目标出现 `{msq, msq-s, 9msq-s}`（无质量/阈值/伪阈值），与 d 极点**因子化解耦**。
- 退化运动学（`s=msq`）处运动学极点消失、**额外 d 极点出现**（UV/IR 奇点的运动学↔维数切换）。

### 1.4 与主积分极点/零点的关系

- 主积分 sunrise corner `M5 = Γ(3-3d/2)Γ(d/2-1)³/Γ(3d/2-3)`：在 `d=2,4/3,2/3,0,-2/3`（`Γ(3d/2-3)` 极点）处 **`1/Γ(3d/2-3)` 因子致零**，即主积分在这些点有零点。
- 约化系数 = 目标/主积分：主积分的前导极点 `{2,4/3}` 在系数中抵消 → 系数极点只保留 `d≤2/3` 的尾部。

---

## 2. DRR 定义与两个 FIDev 问题

### 2.1 文献公式（0911.0252）

- Raising `J(D-2) = μ^L Σ_trees A_{i_1}…A_{i_L} J(D)`，`A_i J(n)=n_i J(n+e_i)`。
- Lowering `J(D+2) = (2μ)^L [V(p)]^{-1}/(D-E-L+1)_L · P(B) J(D)`，`P` = 全图 Baikov，`B_i` 下降指标。
- `μ=±1`（欧氏/伪欧）；FIDev 约定 `∫d^d l/(iπ^{d/2})`、`l²-m²`（Minkowski）→ **`μ=-1`**。

### 2.2 发现并修复的问题

| # | 问题 | 影响 | 修复 |
|---|------|------|------|
| 1 | `RaisingDRR` 用**全图 U**，漏子图生成树项（`x₁x₃` 等，`L≥2` 才出现） | 不连通/子扇区 master 的 raising 行错误为 0（如 tadpole²） | 按扇区取**子图 U**（连通分量分解） |
| 2 | raising/lowering 前置因子取 `μ=1`，缺 `(-1)^L` | `L=1` 时符号错 | 两处改为 `(-1)^L`（`FIDev/FIDRR/FIDRR.wl`） |

- 问题 1 的根因：`L≥2` 时全图 `U` 的二次单项式缺「纯子扇区弦对」（如 `x₁x₃`）；`L=1` 时 `U` 是单传播子单项式，无此问题。
- 问题 2 用 1-loop tadpole 解析验证：`T(d)=-Γ(1-d/2)m^{d-2}`，`T(d-2)=-T[2](d)`，需 `μ=-1`。

---

## 3. DRR 闭合验证（raising/lowering 互逆）

互逆条件：`C(d+2)L(d)=I`，`L(d-2)C(d)=I`。

| 拓扑 | L | 主积分 | 闭合 |
|---|---|---|---|
| tadpole（解析） | 1 | 1 | ✅ `C(d+2)L(d)=1` |
| TRI（1L3P） | 1 | 7 | ✅ 精确（符号零矩阵） |
| BOX（1L4P） | 1 | 15 | ✅ 精确（符号零矩阵） |
| sunrise（3 质量） | 2 | 8 | ✅ **精确（符号零矩阵，2026-08-14 修复后重建，`sr212m3_rebuild_v2.wl`）** |
| sunrise（无质量） | 2 | 2 | ✅ **精确（符号零矩阵 + 数值 4 点，2026-08-14，`massless_sunrise_close_v2.wl`）** |

**结论（2026-08-14）**：`L=1` 与 `L=2` 全部精确闭合。旧 `L=2` 失败源于 `RaisingDRR` 单项式变量序错位（`SortBy` 修复，FIDev commit 0cfd87f），非结构性问题。

### 3.1 无质量 sunrise 的最干净诊断（2 master，DRR 对角）—— 2026-08-14 已闭合

**旧（错位单项式）结果**：

```
M1 = j[1,0,1,0,1]（无质量 banana corner）
M2 = j[1,1,1,1,0]（bubble·bubble）

C(d+2)L(d) = diag( 2/3,  (5-2d)/(2(d-1)) )   ≠ I
L(d-2)C(d) = diag( 2/3,  (-9+2d)/(2(d-3)) )   ≠ I
```

- 残差为对角矩阵；`M1` 块残差是**与 d 无关的常数 `-1/3`**（即 `C_{11}(d+2)L_{11}(d)=2/3` 而非 1）。
- 当时指向 sunrise corner 的**归一化常数因子**（`3/2` 或 `2/3`）——**此判断错误**。

**修复后（2026-08-14，`massless_sunrise_close_v2.wl`）**：

```
C(d+2)L(d) - I = 0  (符号零矩阵),   L(d-2)C(d) - I = 0  (符号零矩阵)
数值: d=5,6,7,11/2 全部 ||·||=0
banana 块: C[1,1](d) = 4(-240+242d-81d^2+9d^3)/(3(d-4)),
           L[1,1](d) = 3(d-2)/(4(d-1)(3d-4)(3d-2)),
           C[1,1](d+2)·L[1,1](d) = 1  (符号成立)
```

- **`2/3` 残差消失**：根因是 `RaisingDRR` 用错位单项式（圈对 {1,2},{3,4} 代替 {1,3},{2,4}）生成错误的 raising 目标集 → C 行全错；`SortBy` 修复后闭合精确成立。"归一化常数因子"假说被否证。

### 3.2 排除的根因

- **Baikov 多项式正确**：FIDev `BaikovPolynomial` 与 LandauTools/**BaikovLetter** 的标准 Baikov 表示（Gram 行列式 `V(l1,l2,p)`）一致。
- **子图 Baikov 不存在**：banana 子图 `{1,3,5}` 有 `N=3 < csp=5`（标量积数），标准 Baikov 表示不闭合；lowering 必须用全图 Baikov（正确）。

### 3.3 剩余真因（2026-08-14 已定位）

`L=2` sunrise 闭合失败的根因 = **`RaisingDRR` 单项式变量序错位**（`SymanzikMonomials`/`BaikovMonomials` 信任 `Variables` 顺序，SR212m3 上 $x_2 \leftrightarrow x_3$ 错位 → raising 单项式 {1,3},{2,4} 被错记为 {1,2},{3,4}；`FPRepresentation` 的 $U$ 本身正确）。修复：`FIDRR.wl` 两处 `SortBy[…,First]`（FIDev commit 0cfd87f）。修复后 `L=2` 闭合精确成立，无需引入任何 banana 归一化因子（§3.1 假说否证）。

注：无质量 banana 的解析核对该假说当时看似合理的残留证据，现可作废（`J(d-2)/J(d)` 对比已无意义）。

---

## 4. 数据与脚本清单（`Projects/B4R/B4R-Dimension/`）

### 约化系数极点

- `sr212_3m_isp_poles_v3.wl/.txt/.log` — 54 目标 d 极点/零点（含重数、因子化分母）
- `sr212_3m_highrank.wl/.mx/.log`, `sr212_3m_highrank_poles.txt` — rank≤6、dot≤2 的 d 极点扫描
- `sr212_3m_symbolic_s.wl/.txt` — 符号运动学（`msq,s`）极点
- `sr212_3m_s_scan.wl/.txt` — 数值 s 扫描（退化运动学）
- `ReductionCoeffPoles.md` — 汇总文档（§1-§7）

### DRR 矩阵与闭合

- `sr212_3m_drr8.wl/.mx/.txt` — raising 8×8（子图 U 之前/之后）
- `sr212_lowering_drr.wl/.mx/.log`, `sr212_lowering_analysis.wl/.log` — lowering 8×8 + 行列式
- `sr212_inverse_check.wl/.mx` — C·L 互逆核对
- `sr212_block_inverse.wl`, `sr212_subdet.wl`, `sr212_polezero_corr.wl` — 块行列式/极点零点对应
- `tri_drr_close.wl/.mx/.log` — TRI 闭合（✅ 7×7）
- `box_drr_close.wl/.mx/.log` — BOX 闭合（✅ 15×15）
- `massless_sunrise_close.wl/.mx/.log` — 无质量 sunrise（❌ 2×2 对角残差）
- `baikovletter_*.wl/.log` — BaikovLetter 标准 Baikov 交叉验证

### FIDev 修改

- `FIDev/FIDRR/FIDRR.wl`：
  - `RaisingDRR` 前置因子 `1 → (-1)^L`
  - `LoweringDRR` 前置因子 `2^L → (-1)^L 2^L`
  - 注：子图 U 修复为**独立脚本**（`sr212_raising_subgraph2.wl`），未合入 FIDev `RaisingDRR`（后者仍用全图 `U`）

---

## 5. 待办（下一步）

1. ~~**定位无质量 banana 的 `2/3` 归一化因子**~~ — **已关闭（2026-08-14）**：`2/3` 是错位单项式 bug 的产物，`SortBy` 修复后闭合精确成立（§3.1 更新）。
2. ~~修正 FIDev raising/lowering 的 banana 归一化~~ — **不需要**（假说否证）。
3. ~~**将子图 U 修复正式合入 `FIDev/FIDRR/RaisingDRR`**（当前为独立脚本 `sr212_raising_subgraph2.wl`）~~ — **已确认不需要（2026-08-14）**：重建的 R8 row 1（tadpole²）自动正确 $((d-2)^2/4msq^2, 0, \ldots)$，且 `fidev_drr_check.wl` 用修复后 `RaisingDRR`（全图 U + 正确单项式）直接成立——旧"漏子图生成树项"症状实为单项式错位的另一表现（错位单项式 {1,2},{3,4} 使 seed {1,0,1,0,0} 的系数 $U_\alpha\prod(\nu_a{+}\alpha_a{-}1)_{\alpha_a} = \nu_1\nu_2 = 0$ → 行退化为 0）；正确 {1,3} 单项式给出系数 $= \nu_1\nu_3 = 1 \to J_{2,0,2,0,0}$ 自动正确。独立脚本 `sr212_raising_subgraph2.wl` 可归档删除。
4. ~~修正后重跑 sunrise `L=2` 闭合~~ — **已完成（2026-08-14）**：massive 8×8（`sr212m3_rebuild_v2.wl`）+ massless 2×2（`massless_sunrise_close_v2.wl`）均符号精确闭合。
5. 新数据（2026-08-14 产出）：8×8 CM `sr212m3_drr8_v2.mx`/`sr212m3_lowering_v2.mx`；det R8 零点 $\{2^{(4)},3^{(8)},4/3,8/3^{(2)},10/3\}$；吸收检查（rank-3/5/6 极点残量 ∥ ker R8^T；$-2$、$-4/3$ 非 ker 吸收）详见 `B4R-Dimension.md` §3 ⚠ item 6。
