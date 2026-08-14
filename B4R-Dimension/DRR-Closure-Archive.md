# B4R-Dimension 子任务归档：约化系数 d 极点/零点 + DRR 闭合（2026-08-13）

> 本归档记录 sunrise（SR212）家族上，约化系数关于 `d` 的极点/零点结构、与主积分极点/零点及 DRR 极点/Det 零点的关系，以及在验证 raising/lowering DRR 互逆过程中发现的 FIDev 问题。
> 兄弟文档：`ReductionCoeffPoles.md`（约化系数极点表）、`B4R-Dimension-Status.md`（核心纲领验证）。

---

## 0. 目标（本子任务）

在具体例子上：

1. 得到 **约化系数关于 `d` 的极点与零点结构**；
2. 与 **主积分的极点/零点** 比较；
3. 确认与 **DRR 的极点** 及 **Det 零点** 的关系；
4. 验证 raising/lowering DRR 的互逆（闭合）。

**当前状态**：约化系数极点已获得系统数据；FIDev 的 DRR 关系准备（`RaisingDRR`/`LoweringDRR`）中发现并修复 2 个问题，但 `L≥2`（sunrise）的 DRR 闭合仍不成立，根因收敛到一个归一化常数因子（无质量下孤立为 `2/3`）。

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
| sunrise（3 质量） | 2 | 8 | ❌ 块互逆失败 |
| sunrise（无质量） | 2 | 2 | ❌ 对角残差 |

**结论**：`L=1` 全部精确闭合（`(-1)^L` 修复正确）；`L=2` 不闭合。

### 3.1 无质量 sunrise 的最干净诊断（2 master，DRR 对角）

```
M1 = j[1,0,1,0,1]（无质量 banana corner）
M2 = j[1,1,1,1,0]（bubble·bubble）

C(d+2)L(d) = diag( 2/3,  (5-2d)/(2(d-1)) )   ≠ I
L(d-2)C(d) = diag( 2/3,  (-9+2d)/(2(d-3)) )   ≠ I
```

- 残差为对角矩阵；`M1` 块残差是**与 d 无关的常数 `-1/3`**（即 `C_{11}(d+2)L_{11}(d)=2/3` 而非 1）。
- 指向 sunrise corner 的**归一化常数因子**（`3/2` 或 `2/3`），而非结构/符号错误。

### 3.2 排除的根因

- **Baikov 多项式正确**：FIDev `BaikovPolynomial` 与 LandauTools/**BaikovLetter** 的标准 Baikov 表示（Gram 行列式 `V(l1,l2,p)`）一致。
- **子图 Baikov 不存在**：banana 子图 `{1,3,5}` 有 `N=3 < csp=5`（标量积数），标准 Baikov 表示不闭合；lowering 必须用全图 Baikov（正确）。

### 3.3 剩余真因（待定位）

`L=2` sunrise 闭合失败最可能是 sunrise corner（banana）的归一化常数因子。下一步：解析核对无质量 banana

$$J(d)=\Gamma(3-\tfrac{3d}{2})\Gamma(\tfrac d2-1)^3/\Gamma(\tfrac{3d}{2}-3)\cdot(-s)^{3d/2-3}$$

直接算 `J(d-2)/J(d)` 与 `J(d+2)/J(d)`，与 FIDev `C[1,1]`、`L[1,1]` 对比，定出 `2/3` 来自哪个前置因子（π 幂 / Γ 前置 / `(-s)^{3d/2-3}` 系数）。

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

1. **定位无质量 banana 的 `2/3` 归一化因子**（解析 `J(d±2)/J(d)` 对比）。
2. 若确认为前置因子，修正 FIDev raising/lowering 的 banana 归一化。
3. 将**子图 U 修复**正式合入 `FIDev/FIDRR/RaisingDRR`（当前为独立脚本）。
4. 修正后重跑 sunrise `L=2` 闭合，逐块验 `C(d+2)L(d)=L(d-2)C(d)=I`。
