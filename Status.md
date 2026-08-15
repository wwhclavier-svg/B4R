# B4R — 开发状态

> **更新**: 2026-08-15（Dimension 轨道文档体系整理完成：纲领合并为
> [B4R-Dimension/B4R-Dimension.md](B4R-Dimension/B4R-Dimension.md)（差分模主线 + matching 附录 A），
> 当前进展见 [B4R-Dimension/B4R-Dimension-Status.md](B4R-Dimension/B4R-Dimension-Status.md)
> 与总纲 [B4R-Dimension/B4R-DRR-Summary.md](B4R-Dimension/B4R-DRR-Summary.md)）
> **此前**: 2026-08-11（Blade 后端多族 Step-3 测试完成 + FIDE `Method->"Blade"` 进行中）
> **项目**: Bootstrap for Reduction — PhaseSpace + Dimension 双轨道
> **依赖**: FIDev（FIIBP, FIDE, FIDRR, FIFam, FIRep）

---

## Blade 后端多族 Step-3 测试 (2026-08-11)

> 报告: [B4R-PhaseSpace/B4R-MultiFamily-Step3-Tests.md](B4R-PhaseSpace/B4R-MultiFamily-Step3-Tests.md);
> computation-record.json 已校验（`{"ok": true}`, 9 artifacts, exact-check）。
> **交叉验证政策（用户指示）**: IBP/BLReduce 交叉验证为开发期一次性工作
> （bub00/bub1/bub10 已完成）, 后续不再重复; 驱动 `$SkipCrossCheck = True`。

**后端切换根因（报告 §0.4）**: FIDev `DifferentiateIntegral` 是**形式导数**
（把 k·p 当作与 s=p² 无关）, 非物理 d/ds。bub00: 真 DE 为 `∂_s j[1,1] = (d-4)/(2s)·j`
（Blade `BLDifferentialEquation` 独立确认: `-eps/s`）; `(d-3)/s` 是约化恒等式
`j[1,2] = (d-3)/s·j[1,1]` 被误当导数。极点*位置*不受影响（同为 IBP 行列式零点）,
但留数谱 → spurious 分类、K_a、受迫零分量全部以 Blade 为准;
旧文档 B4R-Example-bub10.md / B4R-MultiFamily.md §2.2 被取代（报告 §7）。

**Blade-derived A(s) 与拟设（符号 d, eps→(4-d)/2）**:

| 族 | N | 候选极点 | d=4 | d=6 |
|----|:---:|---|---|---|
| bub00 | 1 | {0} | A≡0, free=1 | s=0 spur λ={1} K=1, d∞=1, free=3 |
| bub1/bub10 | 2 | {0,1} | s=0 phys 无界; s=1 spur K=1, `c_{2,1,1}=0` 受迫零; 有界 3 | s=1 spur K=3, `c_{2,1,k}=0` k=1..3; 有界 7 |
| bub11 | 2 | {0,4} | 两极点皆 phys (λ=∓1/2), 无约束; 有界 2 | 皆 phys (λ={-1/2,3/2}); 有界 4 |
| Tri (退化运动学) | 2 | {0} | A≡0, free=2 | s1=0 spur K=1, `c_{2,0,1}=0` 受迫零, d∞=1, free=5 |

- **定性结论**: spurious 极点的逐分量界总是 tadpole 分量受迫为零（λ=0 → maxPole=0）,
  bubble 分量自由到 K_a 阶; 物理阈（半整数/负整数指数）不给 D-模约束,
  bootstrap 只钉 spurious 点与 ∞ 增长; d∞=0 (d=4) / 1 (d=6) 各族一致。
- **Tri master 计数定案**: Blade 2 masters（{j[1,1,0], j[1,0,1]}）正确——
  退化运动学 (msq=0, s3=0) 下 tadpole 与 (p1+p2)²=0 腿 bubble 均 scaleless,
  顶三角可约: j[1,1,1] = (1-2ε)/[ε(s1-8)]·(j[1,1,0]-j[1,0,1])（残差=0, 一次性确认）。
  README "Tri=5" 是一般运动学 Kira 基准; 旧手装 14–16 为有限域秩伪影。
- **进程清理**: 杀掉旧实例遗留的 wolframscript（PID 41808 组）; 无关作业
  （c1_sun2lt_laurent.wl, PID 40472）未动。
- **局限**: 物理极点 K_a=∞ 表示 Kmax=8 内未稳定, 非严格发散证明（record limitations）。

## FIDE `Method->"Blade"`（完成, 2026-08-11）

- `GenerateDE[..., Method->"Blade"]` 已实现（`FIDE.wl:125-202` 新增 `GenerateDEBlade`,
  `:248-258` early 分支, Kira 保持默认）: 包装 Blade 原生 `BLDifferentialEquation`
  （物理 d/dparam）, `"PreferredMI"->"None"` 优先用户基、失败回退 `"Dot"`,
  `eps -> (4-$d)/2`, 内容寻址族名防缓存污染; 新选项 `"BladeNumeric"`
  （param 以外不变量数值化, 默认全 1）; Blade 不可用时 `::noblade` + 回退 Native。
- **diffeq 结构**（探针 + Blade 源码确认）: `{masters, invs, diffeq}`,
  diffeq 维度 `{nInvs, N, N}`, `∂M_i/∂inv_k = Σ_j diffeq[[k,i,j]] M_j` —— 与 FIDev
  A 约定一致（无转置）; 返回 masters 以 Blade 自己的集合/排序为准（多余输入会被丢弃）。
- **验证全绿**: `Tests/Test_FIDE_Blade.wl` 6/6 断言通过（bub00 A=(d-4)/(2s) ✓,
  bub10/bub11 2×2 与真物理 DE/报告 §2-3 完全一致 ✓）; Kira 回归
  `Test_FIDE_vs_Literature.wl` exit 0。README 已更新（Method 选项 + 物理/形式
  导数差异注记）。首跑 ~60-80s/族, 重跑命中 Blade 内容寻址缓存。
- **局限**: 仅 DE 变量符号（其余不变量须数值, msq 符号 A 不可得）; MomCons
  暂传 `{}`（多腿拓扑待 revisit）; Kira/Native 分支的形式导数缺陷仅记录未修。
- **探针教训**: `Top[top]` 不是访问器（不求值）, 正确是 `TopSector[top]`
  (FIFam.wl:205)——错误 topsector 曾导致 `BL[fam,{}]` 空指标 + "datainfo not found"。

---

## 真物理导数修复 (2026-08-11)

- **根因**: dbg-trueder.wl 的费曼参数式 j12 缺整体因子 (-1)^(ν1+ν2) = (-1)^3，
  导致"真导数公式数值不符"的假象；公式本身正确（ratio = 1 - 5×10⁻¹²，残差为 O(h²) 差分误差）。
- **接线**: bub10/bub11 configs 已启用 `derivMode -> "true"` + `masses`；
  Impl 自动闭包分支两处误用 `DifferentiateIntegral` 已改用 `derFun`；
  约化表达式现在也应用 `ibpRules`（bub10 无质量蝌蚪 j[0,n≥1]→0，闭包 leftover 消除）。
- **bub11 端到端 ✅**: A(s) 候选极点 {0,4} = 物理阈值；s=0,4 均为 physical
  (λ={-1/2,0})；d∞=0 (d=4)；IBP 交叉验证全 OK，VIOLATION(b) 消除。
- 日志: TestMoreFamilies-trueder-bub10-bub11.log, TestMoreFamilies-trueder-bub10-r2.log

## Jet 消去矩阵 + 共振分类 (2026-08-11)

- **修 FundamentalJet Sylvester 递推 bug**: 原右端 `A_{k-1}S_{k-1} - Σ S_j·A_{k-j}`
  项与乘积顺序均错（k≥2），Kronecker 形式与 Flatten 行主序不匹配（仅对称 R 碰巧对）。
  正确递推 `S_k(R+kI) - R·S_k = Σ_{m=0}^{k-1} A_m·S_{k-1-m}`。此前 Sjet 是死参数，无历史影响。
- **jet 消去矩阵替换逐分量界**: `BuildTailConstraints` 现用
  `W(s) = S(s)(s-s0)^R` 的 jet 构建 `[c·W]_{负幂}=0` 约束；N=1 与旧界一致，
  N>1 严格更强（旧界把 λ_i 绑定到分量 i，非对角 R 下空间本身错——合成测试 T3 区分）。
- **共振/Jordan 分类**: spurious 判据补齐为"非负整数谱 + R 可对角化 +
  Sylvester 递推无不相容（无 log）"，递推失败（`$Failed`）→ physical。
- **bub10 d=6 s=1 的正确定性**: 修正递推后 s=1 无 log 障碍——d=6 主积分基
  {j[1,1], j[1,2]} 在该点确实解析（D-module spurious, K_a=1）; VIOLATION(b) 的
  真正来源是 s=1 为族 Landau 阈值、高指标 target 的奇异性经系数体现
  （纲领 §1 "Landau + pole = Joint" 情形，齐次界不适用）。流水线新增 `landau`
  配置豁免并标注；target j[2,2] 的 d=6 尾 (3/2,0,-1,0) 精确 ∈ V_a（正向检验 ✅）。
- **附带修复**: 非 Fuchsian ∞ 时 `InfinityDegreeBound` 返回 `Infinity`（不再用
  Indeterminate 污染参数计数）; N=1 常数 jet（Series 褪去 SeriesData）边界。
- **环境坑**: wolframscript 13.1 解析器对"多行嵌套 If 作为 Print 第 3+ 个参数"
  报假 Syntax::sntx——绕行：内层 If 提成单独赋值或压单行。
- 测试: `TestJetConstraints.wl` 18/18 通过; 回归日志
  TestMoreFamilies-jet-regression.log, TestMoreFamilies-landau-bub10.log。

---

## AdmissibleTailSpace — 核心 Step 3 实现

### 实现摘要

PhaseSpace Bootstrap 算法纲领的核心步骤——从 DE 矩阵 $A(s)$ 的奇点结构约束
约化系数 $c_i(s)$ 的 Laurent 尾——已实现并通过 N=1/N=2 验证。

| 子功能 | 状态 | 说明 |
|--------|:---:|------|
| `BuildTailConstraints` | ✅ | **jet 消去矩阵**(2026-08-11):$[c\cdot W]_{\text{负幂}}=0$, $W=S\cdot(s-s_0)^R$ |
| `isSpurious` 分类 | ✅ | 非负整数谱 + R 可对角化 + Frobenius 递推无共振障碍（无 log) |
| 秩稳定检测 | ✓ | $d(K)$ 非增 → $K_a$ 涌现 |
| spurious 剪枝 | ✓ | $V_a=\{0\}$ → 从候选集删除 |
| `BootstrapAnsatz` | ✓ | Steps 1-6 完整 pipeline |
| `BootstrapSummary` | ✓ | 易读结果显示 |

### 算法

对每个候选奇点 $s_0$：

1. 计算局部指数多重集 $\{\lambda_j\}_{j=1}^{N}$（留数矩阵本征值）
2. 分类（2026-08-11 起）：全部非负整数 **且 R 可对角化 且 Frobenius/Sylvester
   递推无共振障碍（无 log）** → 表观奇点；否则 → 物理奇点
3. 构建 Laurent ansatz $c_i(s) = \sum_{k=1}^{K} c_{i,k}/(s-s_0)^k$
4. **jet 消去矩阵**（2026-08-11 起）：$W(s)=S(s)(s-s_0)^R=\sum_n W_n (s-s_0)^n$，
   $\sum_{k\ge\ell} c_k W_{k-\ell}=0\ \forall \ell\ge 1$
5. 秩稳定 → 涌现的 $K_a$ 和 $\mathcal V_a$
6. $\mathcal V_a=\{0\}$ → 剪除

**已知局限**:① 非 Fuchsian 点（如 bub10 的 ∞）无约束，`InfinityDegreeBound`
返回 `Infinity`（诚实无界）；② "Landau + pole" Joint 情形（D-module spurious 但为族
Landau 奇点，如 bub10 d=6 的 s=1）齐次界不适用，流水线用 `landau` 配置豁免并标注；
③ FundamentalJet 的 ∞ 分支未实现。

### 验证结果

| 测试 | 预期 | 结果 |
|------|------|:---:|
| bub0 d=4, A=1/s | K_a=1, dim=1, d∞=1, 3 params | ✅ |
| bub0 generic d | physical, K_a=∞ | ✅ |
| N=2 spurious (λ={1,0}) | K_a=1, dim=1, d∞=1, 5 params | ✅ |
| N=2 physical (λ={1.5,0}) | K_a=∞ | ✅ |
| N=2 non-diag | K_a=1 | ✅ |
| TestJetConstraints.wl (2026-08-11) | 18 项：合成 spurious/共振 log/Jordan/非对角混合 + bub10 d=6 真实 A | ✅ 18/18 |

---

## 整体状态总览

### FIDev 工具链 — 全部就绪

| 模块 | 状态 | 关键功能 |
|------|:---:|------|
| FIFam | ✓ | 18 Family + 5 Topology |
| FIRep | ✓ | FP, Lee-Pomeranski, Baikov |
| FIIBP | ✓ | FindMastersMaximalCut[top], ReductionClosure, ReduceIntegral |
| FIDE | ✓ | GenerateDE (Kira context fix, missingMasters fallback) |
| FIDRR | ✓ | TarasovShift, DRRSolve |

### 主积分计数

| 族 | 结果 | GenerateDE | 验证 |
|----|:---:|:---:|:---:|
| bub00 | 1 | 1×1 ✓ | ✅ |
| bub10 | 2 | 2×2 ✓ | ✅ |
| bub11 | 2 | 2×2 ✓ | ✅ |
| Tri | **2** | Blade 2×2 ✓ | ✅ (Blade+Kira 双确认, 2026-08-11; 见下注) |
| Box | **5** | — | ✅ (Kira, 2026-08-11; 见下注) |
| SR212 | **2** | — | ✅ (Blade: 2 masters, 2026-08-11; 见下注) |

> **Box 计数更正 (2026-08-11)**: 旧记录 "11 （上界，从 25)" 是 FIDev 手装后端的
> 无扇区对称上界。Kira (含扇区映射） 给出 **5 masters**: 4 个相邻对 bubble
> {j[1,1,0,0], j[0,1,1,0], j[1,0,0,1], j[0,0,1,1]} + box j[1,1,1,1]。
> 三角 corners 约化到 bubbles （与 Tri s3=0 同现象）, 非相邻对 bubble
> (j[1,0,1,0], j[0,1,0,1]) 无标度 = 0。Blade 对四点族的 s,t,u 参数化有内部问题
> (BLSTUToSP), Box 走 Kira。

> **SR212 计数更正 (2026-08-11)**: 旧记录 "31 （上界，从 94)" 由 FIDev 的
> KiraReduce 包装产生——该包装的 `"RM"/"SM"` 选项不影响种子生成, 导致种子不足、
> 顶角未约化（30 个 target+ISP 积分混入 masters 列表）。
> Blade `BLReduce` 独立给出 **2 masters**: {j[1,0,1,0,1], j[1,1,1,1,0]}
> (sunset + double-bubble)，顶角可约:
> j[1,1,1,1,1] = (4-18ε+18ε²)/(ε²s²)·j[1,0,1,0,1] + (1-2ε)/(εs)·j[1,1,1,1,0]。
> **理论论证**: 无质量 2-loop 2 点积分可表为 Γ 函数乘积 (G-scheme)，Blade 2 masters
> 与经典结果一致。**数值验证**: sunset 与 double-bubble 子扇区积分干净收敛
> (WP25~30, 3-7 位吻合解析 G(1,1)²); 顶角 5D 单纯形积分在 ε=2/5 处数值困难
> (GlobalAdaptive/MonteCarlo/QuasiMonteCarlo 均未稳定收敛), 但数值偏差
> (~1%) 在积分误差范围内, 不推翻 Blade 规则。

> **Tri 计数更正 (2026-08-11)**: 旧记录 "Tri 5 (Kira=5)" 有误。s2=8, s3=0 运动学下,
> Blade `BLReduce` 与 Kira 独立给出**完全相同**的约化:
> j[1,1,1] = 2(d-3)/[(d-4)(s1-8)] · (j[1,0,1] - j[1,1,0]) —— s3=0 的无质量三角形
> 可约化到 2 个 bubble masters {j[1,1,0], j[1,0,1]} (j[0,1,1] 无标度=0)。
> 附带现象 (d-dependent masters): 该约化系数含 1/(d-4); dotted targets j[1,1,2],
> j[1,2,1] 的约化含 1/(d-6) —— 这些 d 处 target 不约化到 2 bubbles。
> 封口验证 `VerifyTriClosure.wl`: 系数极点 ⊆ {0, 8} (s1=8 为 Landau-only 点,
> masters 解析); d=6 正规系数 s1=0 极点阶 ≤ K_a=1 ✓, 增长 ≤ d∞ ✓。

### PhaseSpace Bootstrap 算法

| 步骤 | 状态 | 说明 |
|------|:---:|------|
| Step 1: CyclicVector | ✓ | N=1 已测试 |
| Step 1: CandidateSingularities | ✓ | A(s) 极点 + 首项系数零点 |
| Step 2: LocalExponents | ✓ | Fuchsian + ∞ |
| Step 2: FundamentalJet | ✓ | N=1 积分；N>1 Sylvester 递推 |
| **Step 3: AdmissibleTailSpace** | ✅ | 本次实现 |
| Step 5: InfinityDegreeBound | ✓ | |
| Step 6: BootstrapAnsatz | ✅ | 集成 Steps 1-6 |
| Step 7: 封口验证 | ✅ | bub0/bubEqual N=1 + bub11/bub10（流水线交叉验证）+ Tri（VerifyTriClosure, Kira 规则）|

---

## 下一步

### P1 — PhaseSpace 收尾

1. ~~**bub10/bub11 端到端 Bootstrap**~~ — bub11 ✅（真导数）; bub10 ✅
   （jet 界 + Landau 豁免， 2026-08-11）
2. ~~**Tri 端到端**~~ — ✅ 2026-08-11: Blade 后端 DE (物理 d/ds) + jet 分类;
   masters=2 bubbles (Blade+Kira 双确认， 纠正旧记录 5); 封口验证
   VerifyTriClosure.wl 全过。Tri 是 "Landau-only 点" (s1=8) 的首个实例
3. ~~**N>1 Jet constraints + 共振分类**~~ — ✅ 2026-08-11（见上节;
   TestJetConstraints.wl 18/18）

### P2 — Box/SR212

4. ~~**Box massless** — 扇区间对称检测从 11→~6~~ — ✅ 2026-08-11: Kira
   （含扇区映射） 给出 **5 masters** (4 bubbles + 1 box); 旧上界 11 作废
5. ~~**SR212 秩检测** — 2-loop 逐扇区 maximal cut; Blade 探测中
   (FIDev 手装 IBP 生成器欠定， 走外部约化器)~~ — ✅ 2026-08-11: Blade **2 masters**
   (sunset + double-bubble), G-scheme 理论一致, 子扇区数值验证干净;
   FIDev KiraReduce 包装种子选项已记录为待修点

### P3 — 独立轨道

6. **B4R-Dimension** — 差分模路线为主线（2026-08-15）：L=2 DRR 闭合精确、TB123 候选集双向化 15/15、吸收/传播机制几何图像（详见 [B4R-Dimension/B4R-Dimension-Status.md](B4R-Dimension/B4R-Dimension-Status.md) §11–§13）；开放点：-2/-4/3 非-ker 吸收机制、d=3/d=10/3 零点物理解释、MatchingEngine B5 修复

---

## 文件索引

| 文件 | 说明 |
|------|------|
| [B4R-PhaseSpace/](B4R-PhaseSpace/) | PhaseSpace 全部资产 |
| [B4R-PhaseSpace/src/BootstrapPhaseSpace.wl](B4R-PhaseSpace/src/BootstrapPhaseSpace.wl) | PhaseSpace 核心（**含 AdmissibleTailSpace 新实现**） |
| [B4R-PhaseSpace/tests/BootstrapValidation.wl](B4R-PhaseSpace/tests/BootstrapValidation.wl) | SymbolicDE + 符号验证 |
| [B4R-PhaseSpace/ReductionBootstrap-PhaseSpace.md](B4R-PhaseSpace/ReductionBootstrap-PhaseSpace.md) | 纲领 |
| [B4R-PhaseSpace/B4R-MultiFamily-Step3-Tests.md](B4R-PhaseSpace/B4R-MultiFamily-Step3-Tests.md) | **Blade 后端多族 Step-3 测试报告（2026-08-11）** |
| [B4R-Dimension/](B4R-Dimension/) | 维数轨道 |
| [B4R-Dimension/B4R-Dimension.md](B4R-Dimension/B4R-Dimension.md) | Dimension 纲领（差分模主线 + matching 附录 A，2026-08-15 合并） |
| [B4R-Dimension/B4R-DRR-Summary.md](B4R-Dimension/B4R-DRR-Summary.md) | DRR 理论总纲（2026-08-15） |
| [B4R-Dimension/B4R-Dimension-Status.md](B4R-Dimension/B4R-Dimension-Status.md) | Dimension 当前状态（§11 起） |
| [FIIBP.wl](../FIDev/FIDev/FIIBP/FIIBP.wl) | IBP 约化 |
| [FIDE.wl](../FIDev/FIDev/FIDE/FIDE.wl) | DE 生成 |
