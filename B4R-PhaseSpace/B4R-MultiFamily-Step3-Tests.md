# Bootstrap for Reduction — Step 3 多族流水线测试报告 (Blade 后端)

> **任务**: 将 B4R-PhaseSpace Bootstrap 流水线 (CandidateSingularities → LocalExponents → AdmissibleTailSpace → InfinityDegreeBound → BootstrapAnsatz) 运行到更多积分族, 逐族给出具体拟设与被约束的自由参数。
> **交叉验证政策 (2026-08-11 用户指示)**: IBP/BLReduce 交叉验证属开发期一次性工作,
> 已完成于 bub00/bub1/bub10 (见旧日志), **不再重复**; 本版驱动 `$SkipCrossCheck = True`。
> **日期**: 2026-08-10/11 (初版手装后端; 2026-08-11 改用 Blade 后端重算)
> **后端**: **Blade** (`/tmp/blade/Blade.wl`, version 2024/05/23) — `BLFamilyDefine` + `BLDifferentialEquation` 生成物理 d/ds 的 DE (符号维数, `eps -> (4-$d)/2` 转换); Bootstrap 步骤 1–6 用项目自带 [BootstrapPhaseSpace.wl](BootstrapPhaseSpace.wl)。
> **运行环境**: Wolfram Language 13.1.0 (Linux x86, WSL Ubuntu); 驱动 [TestBladeFamilies.wl](TestBladeFamilies.wl) (+ [TestBladeFamiliesImpl.wl](TestBladeFamiliesImpl.wl)); 日志: `TestBladeFamilies-bub00-bub1-bub10.log`, `TestBladeFamilies-bub11-Tri.log` (bub11), `TestBladeFamilies-Tri-r2.log` (Tri, 清缓存重跑), `ProbeBladeBub00.log` (bub00 探针), `TestTriTriangleReduce.log` (Tri 顶三角可约性一次性确认)。初版手装后端驱动 [TestMoreFamilies.wl](TestMoreFamilies.wl) 及其日志保留作对照 (§6)。

---

## 0. 环境修复、已知 bug 与后端切换缘由

### 0.1 FIDev 加载路径 bug (确认: 即项目笔记中的 "SymbolicDE 加载路径" 阻塞)

旧验证脚本 (`ValidateBub0.wl` 等) 用 `FileNameJoin[{testDir,"..","FIDev"}]` 定位 FIDev,
解析为 `/mnt/h/Work/Projects/BootstrapForReduction/FIDev` —— **不存在**。
真实路径 `/mnt/h/Work/Projects/FIDev/FIDev.wl`。本驱动用绝对路径加载; 旧脚本未动。

### 0.2 BootstrapPhaseSpace.wl 修复 (最小改动, 注释标记 2026-08-10)

1. **CyclicVector 左零空间 bug**: 原 `NullSpace[M][[1]]` 取 (N+1)×N 矩阵的*右*零空间,
   N=1 恒为空 (`Part::partw`), 破坏所有 1-master 族候选极点提取。
   修复为 `NullSpace[Transpose[M]][[1]]`。
2. **InfinityDegreeBound 未导出**: 文档列为公开接口但无 `::usage` (Private 符号),
   外部调用不求值。补 usage 导出。

### 0.3 驱动层发现 (不改库)

3. **``Global` `` 遮蔽符号**: FIDev 加载时在 ``Global` `` 创建 `j`,`s` 等 → 脚本中的 `_j`/`s`
   解析错误; 驱动加载库后 `Remove` 同名 ``Global` `` 符号。
4. **FindMasters 基方向**: 返回*非 pivot*变量; vars 需按 LaportaSort **降序**传入才得
   简单基。且单点有限域赋值对 Tri 严重低估秩 (给出 14–16 个假 masters) ——
   这是 Tri 在手装后端失败的根因; Blade 的 maximal-cut 主积分判定无此问题。
5. **GenerateDE 不可用**: 默认 `Method->"Kira"` 对部分族返回空 masters 并回退
   `Method->"Native"` (有限域数值矩阵, 无符号信息)。故初版驱动手装 DE, 本版改用 Blade。
6. **匿名派生拓扑**: `Topology["bub1",{m->1}]` 未注册, IBP 以 "Fam" 为族名 ——
   Blade 后端直接从 Topology 字段构造族, 规避。
7. **wolframscript -file 直读主脚本把 UTF-8 按 Latin-1 解析** —— 薄包装 (ASCII) +
   Get 实现文件 (UTF-8) 拆分。
8. `AdmissibleTailSpace` 内部的 `Set::nosym` 来自系统 `Limit/Series` 内部, 良性。
9. **Blade 缓存位置**: 在项目 `cache/BLF<fam>_*` 目录 (非 WSL /tmp)。首跑 Tri 时另一
   wolframscript 作业争用资源, 出现 `datainfo not found` 瞬时错误并给出可疑结果;
   删除 BLFTri 缓存目录后干净重跑, 结果与首跑数值一致 (错误未复现)。
10. **Blade DE 调用限时 300s** (`TimeConstrained`); 超时后缓存保留, 重跑可续。

### 0.4 重要发现: FIDev 朴素导数公式 ≠ 物理 d/ds (后端切换的根本原因)

FIDev `DifferentiateIntegral` 用朴素公式 `∂j[ν]/∂s = -Σ_a ν_a (∂D_a/∂s) j[ν+e_a]`,
把传播子中的 `k·p` 当作与 `s=p²` 无关。**这不是物理 d/ds**:

- **解析反例 (bub00)**: 无质量泡泡 `j[1,1] ∝ s^{d/2-2}` ⟹ 真 `j' = (d-4)/(2s)·j`;
  朴素公式给出 `-j[1,2] = (d-3)/s·j`。两者仅在 `d=10/3` 处偶然相等。
- **数值验证** (`dbg-trueder.wl`): bub11 在 `d=4-2ε, s=2` 处, 真导数公式
  `2s·j[1,1]' = j[0,2] - j[1,1] - s·j[1,2]` (FIDev 号差约定) 与参数积分有限差分
  **精确一致**; 朴素公式明显不符。
  (2026-08-11 补: 该 dbg 脚本最初的 j12 费曼参数式漏了整体因子 (-1)^(ν1+ν2)=(-1)^3,
  造成"真公式也不符"的假象; 修正后 ratio = 1 - 5×10⁻¹², 残差即 O(h²) 差分误差。)
- **Blade 独立确认** (`ProbeBladeBub00.log`): Blade `BLDifferentialEquation` 给出
  bub00 的 `∂_s j[1,1] = -(eps/s)·j[1,1]` = `(d-4)/(2s)·j` (eps=(4-d)/2) ——
  与真导数公式一致; 且 `BLReduce j[1,2] = (1-2eps)/s·j[1,1]` = `(d-3)/s·j[1,1]`,
  即朴素公式恰好是"约化恒等式"而非"导数"。
- **后果**: 手装后端 (及项目此前所有用 FIDE `GenerateDE`/`DifferentiateIntegral` 的
  分析, 包括 [B4R-MultiFamily.md](B4R-MultiFamily.md) §2.2 的 bub0 `A=(d-3)/s` 与
  "j[1,1]∝s^{d-3}" 指数表) 的 A(s) 是**形式导数的 DE**, 其留数/局部指数与物理 d/ds
  不同。极点*位置*集大致保持 (都由 IBP 矩阵行列式零点决定), 但 spurious 分类与
  逐分量界 (依赖留数本征值) 会变。本报告以 **Blade DE 为准**, 手装结果仅作对照
  (§6, §7)。

### 0.5 流水线适用范围

`LocalExponents`/`AdmissibleTailSpace` 假定 Fuchsian 奇点 (A 单极点)。
非 Fuchsian 点留数出现 `Indeterminate`, 记为 ANALYSIS-FAILED, 不产生约束。

### 0.6 驱动版本注记

bub00/bub1/bub10/bub11 的日志由驱动 v1 产生 (spurious 判据: 留数本征值全非负整数);
Tri 由 v2 产生 (判据改用 `AdmissibleTailSpace` 返回的 `Type`, 并加 Landau 覆盖)。
两版对本报告各族给出相同分类。

---

(以下各族结果全部由 Blade 后端产生。)

## 1. bub00 (无质量泡泡)

**Blade 设置**: PD = {k1², (k1−p1)²}, p1²→s, DE 变量 s。

**Blade-derived A(s)**: N = 1, master = {BL[BLFbub00,{1,1}]} (= j[1,1]);

$$A(s) = \left[\frac{d-4}{2s}\right] \qquad \bigl(\text{Blade 原始输出 } -\mathrm{eps}/s,\ \mathrm{eps}=(4-d)/2\bigr)$$

与解析结果 j[1,1] ∝ s^{d/2−2} ⟹ j′ = (d−4)/(2s)·j 完全一致 (§0.4)。
符号-d 候选极点集: **{0}**。

**d = 4**: A(s) ≡ 0 (标度幂 s⁰, 积分与 s 无关)。

| 奇点 | λ | 类型 | K_a | dim V_a |
|---|---|---|---|---|
| — (无候选极点) | | | | |

d∞ = 0。**拟设**: c₁(s) = p_{1,0} —— 仅多项式部分。**自由参数: 1**。

**d = 6**: A(s) = [1/s]。

| 奇点 | λ | 类型 | K_a | dim V_a |
|---|---|---|---|---|
| s=0 | {1} | spurious | 1 | 1 |

d∞ = 1。**拟设**:
c₁(s) = c_{1,0,1}/s + p_{1,0} + p_{1,1} s。
spurious 极点允许 1 阶 (c_{1,0,1} 自由; 单分量无受迫零)。**自由参数: 3**。

## 2. bub1 / bub10 (单质量泡泡, 两种注册)

**Blade 设置**: bub1: PD = {l²−1, (l+p1)²}, 动量守恒 p2→−p1; bub10: PD = {k1²−1, (k1−p1)²}; 均 p1²→s, m=1。
两族 Blade DE **完全相同** (下同, 只写一遍)。

**Blade-derived A(s)**: N = 2, masters = {BL[·,{1,0}] (tadpole), BL[·,{1,1}] (bubble)};

$$A(s) = \begin{pmatrix} 0 & 0 \\[2pt] \dfrac{2-d}{2(s-1)s} & \dfrac{-2-4s+d+sd}{2(s-1)s} \end{pmatrix}$$

符号-d 候选极点集: **{0, 1}** (s=0 为运动学伪阈, s=1=m² 为物理阈)。
Fuchsian: 两处均为单极点。

**d = 4**: A 第二行 = {−1/((s−1)s), 1/((s−1)s)}。

| 奇点 | λ | 类型 | K_a | dim V_a |
|---|---|---|---|---|
| s=0 | {−1, 0} | physical | ∞ (Kmax=8 内不稳定) | ∞ |
| s=1 | {1, 0} | spurious | 1 | 1 |

d∞ = 0。**拟设**:
cᵢ(s) = c_{i,1,1}/(s−1) + p_{i,0}, i=1,2;
spurious 极点 s=1: c_{1,1,1} 自由, **c_{2,1,k}=0 (k=1..1) 受迫为零**;
物理极点 s=0 无 D-模上界。
**自由参数: ∞** (物理极点存在; 有界部分 = 1 + 2·1 = 3)。

**d = 6**: A 第二行 = {−2/((s−1)s), (2+s)/((s−1)s)}。

| 奇点 | λ | 类型 | K_a | dim V_a |
|---|---|---|---|---|
| s=0 | {−2, 0} | physical | ∞ | ∞ |
| s=1 | {3, 0} | spurious | 3 | 3 |

d∞ = 1。**拟设**:
cᵢ(s) = Σ_{k=1..3} c_{i,1,k}/(s−1)^k + p_{i,0} + p_{i,1} s;
s=1: c_{1,1,k} (k=1..3) 自由, **c_{2,1,k}=0 (k=1..3) 受迫为零**; s=0 无上界。
**自由参数: ∞** (有界部分 = 3 + 2·2 = 7)。

## 3. bub11 (双等质量泡泡)

**Blade 设置**: PD = {k1²−1, (k1−p1)²−1}, p1²→s, m²=1。

**Blade-derived A(s)**: N = 2, masters = {BL[BLFbub11,{1,0}], BL[BLFbub11,{1,1}]};

$$A(s) = \begin{pmatrix} 0 & 0 \\[2pt] \dfrac{2-d}{(s-4)s} & \dfrac{4-4s+sd}{2(s-4)s} \end{pmatrix}$$

符号-d 候选极点集: **{0, 4}** (s=0 伪阈, s=4=(2m)² 物理阈)。

**d = 4**: A 第二行 = {−2/((s−4)s), 2/((s−4)s)}。

| 奇点 | λ | 类型 | K_a | dim V_a |
|---|---|---|---|---|
| s=0 | {−1/2, 0} | physical | ∞ | ∞ |
| s=4 | {1/2, 0} | physical | ∞ | ∞ |

d∞ = 0。**拟设**: cᵢ(s) = p_{i,0} + (s=0, s=4 处不受 D-模界限制的尾部);
**自由参数: ∞** (两极点皆物理, 无受迫零; 有界部分仅 2·1 = 2 个多项式参数)。

**d = 6**: A 第二行 = {−4/((s−4)s), (2+s)/((s−4)s)}。

| 奇点 | λ | 类型 | K_a | dim V_a |
|---|---|---|---|---|
| s=0 | {−1/2, 0} | physical | ∞ | ∞ |
| s=4 | {3/2, 0} | physical | ∞ | ∞ |

d∞ = 1。**拟设**: 多项式部分 p_{i,0} + p_{i,1} s, 尾部无界。
**自由参数: ∞** (有界部分 2·2 = 4)。

注: bub11 两阈的半整数指数 (−1/2, 1/2, 3/2) 是 √ 型阈割的体现 ——
与手装后端 (整数指数, 部分 spurious) 定性不同, 见 §6。

## 4. Tri (无质量三角形, s2=8, s3=0, 变量 s1)

**Blade 设置**: PD = {k1², (k1−p1)², (k1+p2)²}, p1²→s1, p2²→8, (p1+p2)²→0。

**Blade-derived A(s1)**: N = 2, masters = {BL[BLFTri,{1,1,0}] (s1-bubble), BL[BLFTri,{1,0,1}] (s2=8-bubble, 常数)};

$$A(s_1) = \begin{pmatrix} \dfrac{d-4}{2 s_1} & 0 \\[4pt] 0 & 0 \end{pmatrix}$$

符号-d 候选极点集: **{0}**。

**d = 4**: A ≡ 0, 无候选极点, d∞ = 0。**拟设**: cᵢ(s1) = p_{i,0}。**自由参数: 2**。

**d = 6**: A = diag(1/s1, 0)。

| 奇点 | λ | 类型 | K_a | dim V_a |
|---|---|---|---|---|
| s1=0 | {1, 0} | spurious | 1 | 1 |

d∞ = 1。**拟设**:
cᵢ(s1) = c_{i,0,1}/s1 + p_{i,0} + p_{i,1} s1;
spurious 极点: c_{1,0,1} 自由, **c_{2,0,1}=0 受迫为零** (分量 2 的 λ=0)。
**自由参数: 5** (= 1 + 2·2)。

**Master 计数讨论 (重点)**:

- FIDev README 基准 "Tri = 5 masters" ({j[0,1,1], j[1,0,0], j[1,0,1], j[1,1,0], j[1,1,1]},
  Kira ground truth) 是**一般运动学** (符号 s2, s3, msq) 的结果。
- 在本报告运动学点 (msq=0, s2=8, s3=0): tadpole j[1,0,0] 与 (p1+p2)²=0 腿上的
  bubble j[0,1,1] 均为 scaleless → 维数正规化下恒为 0, 不是 master。
- 顶三角 j[1,1,1] 在该退化运动学点**可约到两个 bubble**: 一次性约化确认
  ([TestTriTriangleReduce.log](TestTriTriangleReduce.log), 残差 = 0):

  $$j[1,1,1] = \frac{1-2\varepsilon}{\varepsilon\,(s_1-8)}\,\bigl(j[1,1,0] - j[1,0,1]\bigr)$$

  (系数含 1/ε —— 退化点 IBP 关系被 (d−4) 压制的典型表现, 与文献中
  "特殊运动学下标量三角可约" 一致。) 故 **Blade 的 2 masters 是正确的**。
- 手装后端的 14–16 "masters" 是单点有限域秩低估的伪影 (§0.3 第 4 条)。

## 5. 跨族汇总

符号-d 候选奇点集 (CandidateSingularities on Blade A):

| 族 | N (Blade masters) | 符号-d 极点 | d=4 | d=6 |
|---|---|---|---|---|
| bub00 | 1 | {0} | A≡0, 无极点, d∞=0, free=1 | s=0 spur K=1, d∞=1, free=3 |
| bub1 | 2 | {0,1} | s=0 phys, s=1 spur K=1, d∞=0 | s=0 phys, s=1 spur K=3, d∞=1 |
| bub10 | 2 | {0,1} | 同 bub1 | 同 bub1 |
| bub11 | 2 | {0,4} | 两极点皆 phys (λ=∓1/2), d∞=0 | 两极点皆 phys (λ=−1/2, 3/2), d∞=1 |
| Tri | 2 (退化运动学) | {0} | A≡0, 无极点, d∞=0, free=2 | s1=0 spur K=1, d∞=1, free=5 |

观察:

- **极点位置**全由 IBP 行列式零点给出 (s∈{0, m², 4m²} 及 s1=0), 与手装后端一致;
  Blade (物理 d/ds) 改变的是**留数本征值** → spurious/physical 分类与逐分量界。
- 物理阈 (bub1/bub10 的 s=0, bub11 的 s=0,4) 半整数/负整数指数 → 无 D-模上界,
  自由参数形式上 ∞; bootstrap 约束只作用于 spurious 极点与 ∞ 处增长。
- spurious 极点逐分量界非平凡: 总是**第二分量受迫为零** (其 λ=0 ⇒ maxPole=0),
  第一分量自由到 K_a 阶 —— 即 D-模界自动实现 "tadpole 分量系数更正则"。
- d∞ = 0 (d=4) / 1 (d=6), 各族一致 (增长随 d 增大)。

## 6. Blade vs 手装后端对照

手装后端 = FIDev `DifferentiateIntegral` (形式导数) + 手配基 {j[1,1], j[1,2]} 或
FindMasters 基; 日志 `TestMoreFamilies-*.log`。

| 族 | 手装 A(s) | Blade A(s) | 关键差异 |
|---|---|---|---|
| bub00 | (d−3)/s | (d−4)/(2s) | 手装 d=4: s=0 spur λ={1} K=1, d∞ 未求值; Blade d=4: A≡0 **无极点**。d=6: 手装 λ={3} K=3 vs Blade λ={1} K=1 —— 分类同 (spur) 但界不同 |
| bub1/bub10 | [[0,−1],[a,(…)]], (s−1)² 双极点 | [[0,0],[…]], (s−1)s 单极点 | 手装在 s=1 **非 Fuchsian** (留数 Indeterminate), 分析失败、无约束, 且**漏掉 s=0 候选极点**; Blade Fuchsian, 恢复 s=0 (physical) + s=1 (spurious, K=1/3) 完整结构 |
| bub11 | 基 {j[1,1],j[1,2]}, 整数指数 | 基 {j[1,0],j[1,1]}, 半整数指数 | 手装 d=4: s=0 spur λ={1,0} K=1, s=4 phys λ={−1,0}; Blade d=4: **两极点皆 physical** λ={∓1/2,0}。手装把物理阈误判为 spurious 并给出错误的零约束 |
| Tri | FindMasters 16 假 masters, A 符号-d 候选极点 {}, 完全不可用 | 2 masters, A=diag((d−4)/(2s1),0) | 手装失败根因 = 有限域秩伪影 (§0.3.4); Blade 一次性通过 |

结论: 形式导数 DE 的**极点位置**大致与物理 DE 相同 (同为 IBP 行列式零点,
bub00 d=4 的 A≡0 退化除外), 但留数谱不同 → spurious 分类、K_a、受迫零分量
全部以 Blade 为准。手装结果只作历史对照, 不再使用。

## 7. 与旧文档 B4R-Example-bub10.md / B4R-MultiFamily.md 的关系

- [B4R-Example-bub10.md](B4R-Example-bub10.md) §2 的 Pfaffian 系统
  A = [[0,−1],[a(s,d),0]] (基 {j[1,1], j[1,2]}) 由形式导数推出, 其
  "s=0 仅 d=5 是极点"、s=1 处 (s−1)² 双极点等结构是**形式 DE 的人造品**;
  Blade 物理 DE (§2) 在 Fuchsian 基下 s=0, s=1 均为单极点。
  该文 §4 的 Landau/指数讨论 (如 s=1 阈 α=(d−3)/2 的 ν-无关性) 是积分本身的
  渐近分析, 与 DE 形式无关, 仍有效。
- [B4R-MultiFamily.md](B4R-MultiFamily.md) §2.2 的 bub0 "j[1,1]∝s^{d−3},
  A=(d−3)/s" 应更正为 j[1,1]∝s^{(d−4)/2}, A=(d−4)/(2s) (§0.4);
  j[1,2]=(d−3)/s·j[1,1] 本身是正确**约化恒等式** (Blade BLReduce 亦给出,
  `ProbeBladeBub00.log`), 错在把 −j[1,2] 当作 ∂_s j[1,1]。
- 本报告各族 A(s)、奇点表与拟设**取代**上述文档中所有基于形式导数的对应陈述。
