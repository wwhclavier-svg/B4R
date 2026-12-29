# 对偶差分方程 bootstrap 程序（TB123 算例 + SR212m3 本机验证）

> 解析约束 + 采样重构得到约化系数 c_ν(d) 的 Mathematica 程序。
> 算法说明见 `../对偶差分方程bootstrap-程序.md`；理论背景见 `../B4R-Dimension.md` §2。
> 日期: 2026-08-17（2026-08-17 集成 4 个版本为单程序）。
> 2026-08-18: 本机 (非 WSL) 迁移 + SR212m3 数据管线 + B 段 v2 直接采样重构验证。

## 目录结构

```
program/
  bootstrap_tb123.wl        # 统一程序: 单文件 5 模式 (laurent/kr/semi/clean/trans) — TB123
  bootstrap_sr212m3.wl      # SR212m3 本机版 (trans 模式; 数据在 ../data/)
  tests/
    check_cand_complete.wl  # Q1: 候选极点集完备性 (87 目标全检查) [TB123]
    dotrank_poles.wl        # dot+rank 极点集 + 参数空间维数 [TB123]
    check_d01.wl            # d0=1 各携带者 r1@1 吸收归属 (sp=3) [TB123]
    test_trans_aonly.wl     # A 段搬运公式 vs Blade 主部 (TB123 3 目标)
    test_sr212_transport.wl # SR212m3 rank-6 搬运验证 (WSL 数据版, 3-master 基; 本机用 local 版)
    test_sr212_transport_local.wl  # 本机版 (8-master 基, data/sr212m3_R.mx) ✅ 已测
    test_trans_small.wl     # 综合小规模测试 (A 段通过; B 段求解验证进行中)
    test_direct_recon.wl    # B 段 v2 直接采样重构 (TB123, 有限域 PolynomialMod)
    test_direct_recon_sr212m3.wl   # B 段 v2 SR212m3 本机版 ✅ 已测 (4 目标全过)
    cache/                  # FIDev/Blade 运行缓存 (SR212m3, 本地生成)
  dev/
    bootstrap_full.wl       # 全闭包诊断 (进行中)
    bootstrap_diag.wl       # 全闭包解空间测量
```

数据 (本机): `../data/` 下 `sr212m3_masters.mx` (8 masters + 111 targets + rules)、
`sr212m3_R.mx` / `sr212m3_L.mx` (FIDev DimensionalRecurrence 生成, closure 已验证)、
`sr212m3_rules_ext.mx` (171 条扩展规则, 覆盖 U 伙伴闭包)。

`bootstrap_tb123.wl` 按命令行参数选择模式（默认 `laurent`）：

| mode | 原独立版本（已并入） | 要点 |
|------|----------------------|------|
| `laurent` | `bootstrap_tb123.wl` | 核约化 + k_max 递增, Laurent 逐极点匹配, 精确有理数 |
| `kr` | `bootstrap_kr.wl` | 核约化演示: 吸收核参数化 + 减幅统计 (kmax=2 固定) |
| `semi` | `bootstrap_semi_tb123.wl` | 半自举采样重构: 实际极点+阶数参数化, 精确重建 |
| `clean` | `bootstrap_clean_tb123.wl` | 干净自举: R/L 由 FIDev `DimensionalRecurrence` 生成 (缓存优先) |

## 运行

本机 + Mathematica:
```bash
wolframscript -script bootstrap_tb123.wl          # 默认 laurent
wolframscript -script bootstrap_tb123.wl semi     # 其他模式
wolframscript -script bootstrap_tb123.wl clean
```

## 数据依赖

TB123 数据在**本地** `../data/tb123/`（目录已建；`.mx` 文件需从
WSL `/root/sr212_stage0/` 或 Windows 备份 `H:/work/tmp/tb123data/` 拷贝一次）：
- `sr212_tb123_effM22.mx` — 22 个 effMasters（**输入**：主积分集，所有模式必需）
- `sr212_tb123_R15.mx` — 旧 Blade DRR 缓存（laurent/kr/semi 模式用；R22 = R15）
- `sr212_tb123_R22_fidev.mx` — raising DRR R(d)（**FIDev `DimensionalRecurrence` 生成产物**，
  clean 模式缓存优先；缺缓存时程序内联生成，约 10 分钟）
- `sr212_tb123_L22_fidev.mx` — lowering DRR L(d)（同上；closure `R(d+2)·L(d)=I` 已验证）
- `sr212_tb123_rules22x.mx` — 87 条 Blade 约化规则（**仅用于验证比对/伙伴数值**；半自举的 numBackend 脚手架）

程序/脚本依赖（本机路径，已本地化）：Blade `Projects/blade/Blade.wl`、
`Common/B4RCommon.wl`；SR212m3 版另需 FIDev `Projects/FIDev`（数据在 `../data/`）。
程序输出（dev/ 诊断、测试 txt）写入 `../data/tb123/out/`。

laurent/kr/semi 缺 `R15.mx` 时程序报错并提示改用 clean 模式（FIDev 生成），
或从 WSL 拷贝 `sr212_tb123_R15.mx` 到 `../data/tb123/`。

## 验证状态（各模式均 == Blade 精确一致）

- **laurent**：corner / dot1 / rank1 三目标重构与 Blade **精确一致**（误差 0）；
  极点消除 + k_max 递增正确检出极点真实阶（k=1 无解 → k=2 唯一解）。
- **kr**：核约化减幅：corner 242→198（18%）、rank1 418→296（29%）。
- **semi**：实际极点参数化 + 采样精确重建，三目标同样 == Blade True。
- **clean**：输入仅 masters + 目标，R/L 由 FIDev `DimensionalRecurrence` 生成，
  极点结构/吸收核从 R(d) 推导，边界 c=e_i 内置——
  三目标 == Blade True（26 采样点 × 22 分量 = 572 方程，解空间 0）。
- 候选极点集覆盖全部 87 目标实际极点（`tests/check_cand_complete.wl`：未覆盖数 0）；
- **数值版**（已删除，其修复已并入 clean 的采样点逻辑）：固定 d 数值后端采样重构
  三目标均 == Blade True（60 采样点 × 22 分量 = 1320 方程，解空间 0）。
  修复 2026-08-17：采样点集合加入全部伙伴候选极点后通过（见踩坑记录）。

## lowering 对偶方程结论（2026-08-17）

- closure 已验证：`R(d+2)·L(d)=I`、`L(d−2)·R(d)=I`（L 列基与 R 一致）。
- FIDev 语义：`R: M_i(d−2)=Σ R_ij(d) M_j(d)`（raising 降维）；`L: M_i(d+2)=Σ L_ij(d) M_j(d)`（lowering 升维）。
- Tarasov lowering（Baikov 展开）与 raising 给出**同方向**对偶方程（高 dot 决定低 dot）；
  唯一可用的 lowering 形式 = raising + closure 重排
  `c_ν(d) = Σ_α U_α (ν)^α c_{ν+α}(d+2)·L(d)`，递推沿 d→d+2 传播，须在奇异点由极点链截断。
  （$(ν)^α = ∏_a (ν_a)^{α_a}$，$\alpha_a∈\{0,1\}$ 时与 Theory.md 的 $(\nu+\alpha-1)_\alpha$ 一致）
- **纯 lowering 递推不终止**（负 ISP 指标无限下降）——实证"只有 raising 或 lowering 都并不保证回到主积分"。
- FIDev `TarasovShift` lowering 系数（纯运动学、无指标因子）与 raising（含 ∏n_i^{α_i}）不对称，
  不能直接用于构造对偶方程逐项系数；**DRRMatrix 本身正确**（closure 通过），程序直接用 DRRMatrix。

## 已知限制

- 当前为**半自举**：伙伴系数取自固定 d 的数值约化（MVP 由 rules22x 固定 d 求值，后端
  可替换为固定 d 的 BladeReduce/数值 IBP）。全闭包（伙伴也未知、零 Blade 系数输入）需
  masters 锚定的联合系统 + FiniteFlow 稀疏求解（见 dev/ 诊断脚本）——为下一阶段。
- 核约化目前对所有阶套用首阶核；对"首阶吸收、低阶逃逸"的极点（如 rank3@1）需修正为
  只参数化首阶。
- clean 模式采样点数固定 60（`bootNumeric` 的 `nSamp0` 参数可调）。

## 踩坑记录

- **采样点必须避开伙伴积分的极点**（数值版不一致的根因）：对偶方程
  `c_ν(d-2)·R(d) = Σ U_α (ν)^α c_{ν+α}(d)` 的 RHS 逐项数值化时，若采样点落在某伙伴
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

## 集成说明（2026-08-17）

- 原 5 个独立脚本（tb123/kr/semi/clean/numeric）合并为 `bootstrap_tb123.wl` 单程序；
  numeric 版被 clean 完全取代（其采样点修复已并入），已删除；kr/semi/clean 内容并入
  对应模式。git 历史（提交 f655de3）保留全部原文件，可随时恢复。
- clean 模式的 R/L 生成确为 FIDev 函数：`DimensionalRecurrence` 定义于
  `FIDev/FIDev/FIDRR/FIDRR.wl:370`（`Method->"Blade"` 走
  ``FIDev`FIDRR`BladeDimensionalRecurrence``）；`R22_fidev.mx`/`L22_fidev.mx`
  即其 DumpSave 产物——缓存存在时直接读缓存，缺缓存才内联生成。
- 统一程序共享加载/工具（uTerms、candPoles、leadM/absorbKer、coeffBlade/coeffSym），
  各模式逻辑与原独立脚本一致；semi 模式内部符号（r[nu,p,k,i]、pc[nu,j,i]）与其他
  模式（r[p,k,i]、pc[j,i]）不冲突。

## 本机迁移与 SR212m3 验证（2026-08-18）

本机环境（非 WSL，无 `/root/`、`/mnt/h/`）依赖位置：
- FIDev: `~/work-knowledge/Projects/FIDev`（`$FIDevRoot` 需覆盖，见 `B4RCommon.wl`）
- Blade: `~/work-knowledge/Projects/blade/Blade.wl`（`loadBlade` 候选已含本机路径）
- 数据: `~/work-knowledge/Projects/B4R/B4R-Dimension/data/`

### SR212m3 数据管线（全部 FIDev + Blade 本机生成）

| 产物 | 生成脚本 | 要点 |
|------|---------|------|
| `data/sr212m3_masters.mx` | `sr212m3_gen_all.wl` | 端到端 `BladeReduce` 自动发现 8 masters + 111 规则 (corner+dot1, 56s) |
| `data/sr212m3_R.mx` / `L.mx` | 同上 | `DimensionalRecurrence[..., Method->"Blade"]`；**Blade 路径返回 `"CMatrix"` key 而非 `"RaisingDRRMatrix"`**（Native 路径才有后者）；closure `R(d+2)·L(d)=I` True |
| `data/sr212m3_rules_ext.mx` | `sr212m3_gen_rules_ext.wl` | 171 条规则 (U 伙伴 2 层闭包, 62 目标, 91s) |

8 masters: `{10100, 11100, 01011, 01-111, 10101, 1-11-11, 11110, 11111}`（与 bench 已知基一致）。
`BladeMasters` 只返回 topsector maximal-cut master（1 个），完整基须用端到端
`BladeReduce[top, targets]` 的 `res["Masters"]`。

### 测试状态

| 测试 | 状态 |
|------|------|
| `test_sr212_transport_local.wl` (rank-6 搬运) | ✅ 8-master 基 + 本机 R(d); 传播极点 -2, -4/3 搬运==Blade 精确, -4 伪极点, 吸收判据正确 |
| `test_direct_recon_sr212m3.wl` (B 段 v2 直接采样重构) | ✅ 4 目标全过 (dot1/rank1/rank3/rank6); 伪极点自动归零, 真实传播极点 -2, -4/3 残量非零; rank6 需 60 采样点 (220 未知量) |
| TB123 系 6 个测试 | ⏳ 需 TB123 数据 (effM22/rules22x/R15) 本机重生成 |

### 踩坑记录（2026-08-18 新增）

- **`denZ` 为空时 `dLmax` 退化**：detR 是纯多项式（无 d 分母）时 `denZ={}`，
  `Max[{}] = -∞` 使候选极点集为空、方程组 0 个。修复：`dLmax = If[Length[denZ]>0, Max[denZ]-2, Max[Sset]-2]`。
- **BladeDRR 返回 key 是 `"CMatrix"`**：`DimensionalRecurrence` 的 Blade 路径
  （`FIDev\`BladeDimensionalRecurrence`）返回含 `"CMatrix"` 的 Association；
  `"RaisingDRRMatrix"`/`"LoweringDRRMatrix"` 是 Native 路径的 key。脚本须兼容两者。
- **U 伙伴规则覆盖**：111 条 corner+dot1 规则不足以支撑 trans 模式（U 伙伴如
  `{3,0,2,0,1}` 无规则 → 搬运数据缺失，全部退回自由残量）。已生成 `rules_ext`
  171 条覆盖 2 层 U 闭包。
- **方向决策（2026-08-18）**：trans（U 项搬运）依赖伙伴 c_{ν+α} 迭代，已在采样重构
  讨论中排除——正确方向是 **B 段 v2 直接采样重构**（`test_direct_recon*.wl`）：
  伪极点不预判不删除、全部候选保留为参数，采样方程自然解零残量；
  真实传播极点由采样解出（残量非零），无需 U 伙伴数据。
- **R(d) 在 d=2 展开**（msq=1, s=3/2）：R0=R(2) rank 5 corank 3，
  R1=R'(2) rank 7 corank 1；ker(R0) 3 维（master 2,4,6 方向）。
  完整矩阵见 `/tmp/R_expand_d2.out`。
