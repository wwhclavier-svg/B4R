# 对偶差分方程 bootstrap 程序（TB123 算例）

> 解析约束 + 采样重构得到约化系数 c_ν(d) 的 Mathematica 程序。
> 算法说明见 `../对偶差分方程bootstrap-程序.md`；理论背景见 `../B4R-Dimension.md` §2。
> 日期: 2026-08-17。

## 目录结构

```
program/
  bootstrap_tb123.wl        # 主程序 (核约化 + k_max 递增, Laurent 匹配版)
  bootstrap_clean_tb123.wl  # 干净自举版 (R/L 由 FIDev DimensionalRecurrence 生成/缓存)
  bootstrap_numeric_tb123.wl# 数值版 (generic d 采样 + numBackend 可替换数值后端)
  bootstrap_semi_tb123.wl   # 半自举采样重构版 (generic d 采样, 精确重建)
  bootstrap_kr.wl           # 核约化演示 (吸收核参数化 + 减幅统计)
  tests/
    check_cand_complete.wl  # Q1: 候选极点集完备性 (87 目标全检查)
    dotrank_poles.wl        # dot+rank 极点集 + 参数空间维数
    check_d01.wl            # d0=1 各携带者 r1@1 吸收归属 (sp=3)
  dev/
    bootstrap_mvp4.wl       # per-target 递增 k_max 开发版
    bootstrap_full.wl       # 全闭包诊断 (进行中)
    bootstrap_diag.wl       # 全闭包解空间测量
```

## 运行

WSL + Mathematica:
```bash
wolframscript -script bootstrap_tb123.wl
```

## 数据依赖

程序读取（WSL 路径 `/root/sr212_stage0/`，Windows 备份在 `H:/work/tmp/tb123data/`）：
- `sr212_tb123_effM22.mx` — 22 个 effMasters（**输入**：主积分集）
- `sr212_tb123_R22_fidev.mx` — raising DRR R(d)（**FIDev `DimensionalRecurrence` 生成产物**，
  缓存优先；缺缓存时程序内联生成，约 10 分钟）
- `sr212_tb123_L22_fidev.mx` — lowering DRR L(d)（同上；closure `R(d+2)·L(d)=I` 已验证）
- `sr212_tb123_rules22x.mx` — 87 条 Blade 约化规则（**仅用于验证比对**；半自举 MVP 的 numBackend 脚手架）

## 验证状态

- corner / dot1 / rank1 三目标重构与 Blade **精确一致**（误差 0）；
- **干净自举**（`bootstrap_clean_tb123.wl`）：输入仅 masters + 目标，R/L 由 FIDev
  `DimensionalRecurrence` 生成，极点结构/吸收核从 R(d) 推导，边界 c=e_i 内置——
  三目标同样 == Blade True（26 采样点 × 22 分量 = 572 方程，解空间 0）；
- 候选极点集覆盖全部 87 目标实际极点（`tests/check_cand_complete.wl`：未覆盖数 0）；
- k_max 递增正确检出极点真实阶（k=1 无解 → k=2 唯一解）；
- 核约化减幅：corner 242→198（18%）、rank1 418→296（29%）；
- **数值版**（`bootstrap_numeric_tb123.wl`）：固定 d 数值后端（`numBackend[nu, d0]`，可替换）
  采样重构三目标均 == Blade True（60 采样点 × 22 分量 = 1320 方程，解空间 0）。
  修复 2026-08-17：采样点集合加入全部伙伴候选极点后通过（见踩坑记录）。

## lowering 对偶方程结论（2026-08-17）

- closure 已验证：`R(d+2)·L(d)=I`、`L(d−2)·R(d)=I`（L 列基与 R 一致）。
- FIDev 语义：`R: M_i(d−2)=Σ R_ij(d) M_j(d)`（raising 降维）；`L: M_i(d+2)=Σ L_ij(d) M_j(d)`（lowering 升维）。
- Tarasov lowering（Baikov 展开）与 raising 给出**同方向**对偶方程（高 dot 决定低 dot）；
  唯一可用的 lowering 形式 = raising + closure 重排
  `c_ν(d) = Σ_α U_α kc_α(ν) c_{ν+α}(d+2)·L(d)`，递推沿 d→d+2 传播，须在奇异点由极点链截断。
- **纯 lowering 递推不终止**（负 ISP 指标无限下降）——实证"只有 raising 或 lowering 都并不保证回到主积分"。
- FIDev `TarasovShift` lowering 系数（纯运动学、无指标因子）与 raising（含 ∏n_i^{α_i}）不对称，
  不能直接用于构造对偶方程逐项系数；**CMatrix 本身正确**（closure 通过），程序直接用 CMatrix。

## 已知限制

- 当前为**半自举**：伙伴系数取自固定 d 的数值约化（MVP 由 rules22x 固定 d 求值，后端
  可替换为固定 d 的 BladeReduce/数值 IBP）。全闭包（伙伴也未知、零 Blade 系数输入）需
  masters 锚定的联合系统 + FiniteFlow 稀疏求解（见 dev/ 诊断脚本）——为下一阶段。
- 核约化目前对所有阶套用首阶核；对"首阶吸收、低阶逃逸"的极点（如 rank3@1）需修正为
  只参数化首阶。

## 踩坑记录

- **采样点必须避开伙伴积分的极点**（本次数值版不一致的根因）：对偶方程
  `c_ν(d-2)·R(d) = Σ U_α kc c_{ν+α}(d)` 的 RHS 逐项数值化时，若采样点落在某伙伴
  `ν+α` 的候选极点 `P(ν+α)` 上（如 corner 的 dot≥2 伙伴在 d=7,9,11… 有
  `Sset+2k` 平移极点），`numBackend[nuP, sd] = 1/0 → ∞` 污染整行方程，表现为
  系统无解（rank(A)=nv 但 rank([A|b])=nv+1）。符号版（半自举）无此问题——恒等式
  的极点自动抵消，逐项数值化则必须在组装前规避。
  修复：`allP` 加入 `Union @@ (candPoles /@ 伙伴)`（±2 平移），并加运行时检查
  `FreeQ[cb, ComplexInfinity|DirectedInfinity|Indeterminate]` 作最后防线。
  诊断要点：`debug_num`（符号 rhs）全点残差 0 而采样版无解，优先怀疑采样点奇异。

- **迭代变量禁用 `s`**：采样循环 `Do[..., {s, ...}]` 与运动学符号 `s` 冲突——循环体内
  引用全局 `kinNum = {s -> 3, ...}` 时，`s` 被绑定为循环序号，规则被篡改成 `{1->3, ...}`
  或 `{3->3, ...}`，RHS 数值被污染（表现为方程组矛盾或假残差，且随迭代次数随机变化）。
  修复：迭代变量改名 `si`。诊断要点：同一恒等式在同一采样点"时而成立时而不成立"、
  且依赖迭代序号时，优先怀疑符号冲突。

- **核基 Gram 矩阵奇异**（仅影响诊断脚本的"真解分解"）：`kb` 为 `kd×22` 核基时，
  `Transpose[kb].kb`（22×22）秩亏，`LinearSolve` 返回未求值形式，`[[j]]` 取分量报
  `Part::partw` 并污染分解。应解 `kd×kd` 的 `kb.Transpose[kb]`（行线性无关 ⟹ 满秩）
  或用 `LeastSquares[kb, rk]`。用精确有理数检查残量可表示性：
  `MatrixRank[Append[kb, rk]] == Length[kb]`。
