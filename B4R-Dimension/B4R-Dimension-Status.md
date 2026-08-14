# B4R-Dimension 验证状态

> 最后更新：2026-08-14（**差分模路线根因修复 + 项目审计**，见 §11-§12）
> 此前更新：2026-08-11（核心纲领验证 5 案例全过 51/51：bubEqual 12/12, bub0 12/12, bub1 11/11, bubEqual@s=3 8/8, triEqual 8/8；FIIBP 统一走 Blade，见 §9-§10）
> 更早：2026-08-10（修正纲领 + 分轨实施计划 + A0 DREAM 验证完成）

---

## 11. 差分模路线 + 根因修复（2026-08-13/14）★ 最新

> 新路线：把约化系数向量 $c_\nu(d)$ 组织为 $\mathbb{C}[d]$-格 $M_{cf}$，DRR 给出系数向量之间的**函数方程** $(\star)$，其极点链分析**先验地**给出 ansatz 的候选极点集与阶数界。
> 完整文档：`Idea_CoefMod.md`（原理闭合 + 六步计算链）、`ReductionCoeffPoles.md`（d 极点/零点汇总表）、`DRR-Closure-Archive.md`（DRR 闭合归档 + FIDev 问题记录）。

### 11.1 核心恒等式（差分方程）

$$R(d)^T\, c_\nu(d-2) = \sum_{\alpha\in S_R} U_\alpha\Bigl[\prod_a(\nu_a+\alpha_a-1)_{\alpha_a}\Bigr]\, c_{\nu+\alpha}(d) \tag{$\star$}$$

- $R(d)$：主积分维数递推矩阵；$U_\alpha$：**第一 Symanzik 多项式 $U(x)=\sum_\alpha U_\alpha x^\alpha$**
  的生成树单项式系数（raising DRR，Tarasov [hep-th/9606018]、Lee [arXiv:1007.2256]；
  系数含 Pochhammer $\prod_a(\nu_a{+}\alpha_a{-}1)_{\alpha_a}$，对 $d$ 无奇点）；
  $\alpha$ 跑过 $U$ 的支撑（raising，指标↑）。**⚠ 2026-08-15 修正：原"1st Symanzik 多项式
  $F$ / $k_\alpha$"为笔误——$F$ 是第二 Symanzik（含运动学），raising DRR 用的是 $U$，
  系数记作 $U_\alpha$。**
- **极点链**：指标↑、$d$ 每步 +2 向上生长（$F$-方向塔），塔顶可被 $\det R$ 零点吸收——$\vec r_m \in \ker R(d_*+2)^T$ 则残量被矩阵湮灭；$U$-方向对偶塔向下延伸（$d$ 每步 -2）。
- **候选集**：$P(\nu) \subseteq \{s_0 - 2k \mid s_0 \in S,\ 0\le k\le \mathrm{depth}(\nu)\}$，$S$ = $\det R$ 零点 ∪ $R$ 元素极点；$S/2\mathbb{Z}$ 为规范不变量。
- 吸收机制精确确认：残量恒平行于对应 $\det R$ 零点的**左零向量**（`check_absorb2.wl`：$2/3$ 塔在 $8/3$ 被吸收、$0$ 塔在 $2$ 被吸收、rank-5 的 $-2/3$ 在 $4/3$ 被吸收，逐一验证）。

### 11.2 根因修正（2026-08-14）

- 初判「全图 $U$ 算错」**有误**：`FPRepresentation` 的 $U$ 一直正确（与 $\det M$、AMFlow `EvaluateUF` 逐单项式一致）。
- **真凶**：`SymanzikMonomials`/`BaikovMonomials` 信任 `Variables[poly]` 的顺序调 `CoefficientRules`，该顺序不保证是 `x[1],x[2],…`（SR212m3 实测 $x_2 \leftrightarrow x_3$ 错位）→ 指数向量写在错位基上 → raising 单项式 {1,3},{2,4} 被错记为 {1,2},{3,4}，不连通 master（tadpole²）raising 行退化为 0。
- **修复**：`FIDev/FIDRR/FIDRR.wl` 两处 `SortBy[…, First]`；另修复 raising/lowering 前置因子 `μ=1 → μ=-1`（即 `(-1)^L`，`L=1` 符号错）。
- **验证**：正确 $U$ 重建的 3×3 $R_3$：$\det R_3 = -\frac{2}{25}(d-3)^2(d-2)^2(3d-8)(3d-4)$（08-14 复核定稿 $-2/25$）；$(\star)$ 对 SR212m3 全部 ISP 目标**精确成立**（`fidev_drr_check.wl` 7/7）；FIDRR 回归 21/21。
- **遗留（2026-08-14 TODO3 已完成，见 §11.4）**：~~`sr212_3m_drr8.mx`（8×8 CM）由错位单项式建成，其 det/零向量分析作废——需重建并重做全族 det 分析；L=2 闭合（2/3 残差）需重新评估~~。结果：重建后 **L=2 闭合符号精确**、det R8 零点 {2⁴,3⁸,4/3,8/3²,10/3}、运动学依赖 det 零点消失、吸收机制全族确认（详见 §11.4）。

### 11.3 极点数据要点（SR212m3, msq=1, s=3/2）

- 纯 ISP（dot=0）：rank≤2 无 d 极点；rank=3 出现 {0, 2/3}；rank=6 达 {-2,-4/3,-2/3,0,2/3}——全部落在 $S=\{2,3,4,4/3,8/3,5\}$ 的 $2\mathbb{Z}$ 移位闭包内（$U$-方向对偶塔实证）。
- d 极点与运动学极点**因子化分离**；退化运动学（s=msq）触发额外 d 极点（UV/IR 奇点运动学↔维数切换）。
- 全部单根；零点多为有理数（双 ISP master 公共零点 d=4/3 高度稳定）。

### 11.4 TODO3 执行结果：8×8 CM 重建 + 全族 det/零向量/吸收 + L=2 闭合重估（2026-08-14）

> 脚本：`sr212m3_rebuild_v2.wl`（重建 + 闭合 + det）、`sr212m3_absorb_v2.wl`（零向量 + 吸收 + 数值闭合）、`massless_sunrise_close_v2.wl`（无质量闭合重估）。
> 数据：`sr212m3_drr8_v2.mx`（raising 8×8）、`sr212m3_lowering_v2.mx`（lowering 8×8）、`massless_sunrise_close_v2.mx`。

| # | 结果 | 数值 |
|---|------|------|
| 1 | **R8 重建成功**（59 s，无 maximal-cut 回退）；row 1（tadpole²）自动正确 | $((d-2)^2/4msq^2, 0, \ldots, 0)$（旧矩阵全零需手工补） |
| 2 | **R8 vs R3 交叉一致** | R8[{1,5,6},{1,5,6}] ≡ R3（kin {1,3/2}，逐元精确） |
| 3 | **L=2 闭合精确成立**（massive 8×8 与 massless 2×2） | $C(d{+}2)L(d)-I \equiv 0$、$L(d{-}2)C(d)-I \equiv 0$（**符号零矩阵**）；数值：$C(d{+}2)L(d)-I$ 全点 0，$L(d{-}2)C(d)-I$ 在正则点 0（d=5,6 处 L 项自身含极点故 Indeterminate，符号恒等式覆盖）；massless 香蕉块 $C_{11}(d{+}2)L_{11}(d)=1$ 符号成立 |
| 4 | **旧 2/3 残差消失**（"归一化因子"假说否证） | 根因 = 错位单项式（SortBy 修复）；massless diag(2/3, …) → 0 |
| 5 | **det R8**（两运动学点一致） | $\det R_8 \propto (d-3)^8(d-2)^4(3d-10)(3d-8)^2(3d-4)$；零点 {2⁴, 3⁸, 4/3, 8/3², **10/3**}；运动学依赖 det 零点与 d=5 零点消失（旧 artifact） |
| 6 | **左零向量**（kin {1,3/2}） | ker R8(4/3)^T ∋ (151/46, 0,0,0, 9/46, 1, 0,0)；ker R8(8/3)^T ∋ (-3/2, 0,0,0, -1/6, 1, 0,0)——与 R3 一致；ker R8(2)^T nullity 3；ker R8(3)^T nullity 7（(d-3)⁸）；ker R8(10/3)^T 支撑 {3,4}；ker R8(0)^T = ker R8(2/3)^T = ∅ |
| 7 | **吸收检查**（rank-3/5/6 极点，11 目标全过） | 极点 d0 残量 $\parallel \ker R_8(d_0{+}2)^T$：0 → 2（含 rank≥4 二重极点前导残量，e1 方向）、2/3 → 8/3、-2/3 → 4/3 全部确认；**-2（rank≥5）、-4/3（rank≥6）的 d0+2 = 0, 2/3 非 det 零点 → 不被 ker 吸收**（残量落 e1/tadpole² 方向，机制待定） |

**结论**：8×8 全族 det/零向量/吸收分析在正确 CM 上重做完成；**L=2 DRR 闭合精确成立**——差分模路线（§11.1-11.2）的结构性障碍全部清除。剩余开放点：-2/-4/3 向下极点的非-ker 吸收机制与塔高界（§11.4 表 #7）；d=3（nullity 7）与 d=10/3 新零点的物理解释。

---

## 12. 审计记录（2026-08-14）★

> 审计方式：静态审查（文档 + git 状态 + 文件清单）+ 实机验证（Mathematica 13.1.0 重跑关键脚本；注意 harness 沙箱默认禁 `/dev/shm`，Mathematica 启动需 full-access 权限）。

### 12.1 实机验证结果

| 验证 | 结果 |
|------|:---:|
| `fidev_U_check.wl` — FIDev U ≡ det M、单项式按下标正确排序 | ✅ |
| `fidev_drr_check.wl` — $\det R_3$ 及 $(\star)$ 对全部 7 个 ISP 目标精确成立 | ✅ 7/7 |
| `FIDRR_Test.wl` — FIDev 回归套件 | ✅ 21/21 |
| （未重跑：`FIRep_Test` 权限升级被拒；`tri0_verify2` 依赖文档声明） | — |

### 12.2 主要发现与处置

| # | 发现 | 处置 |
|---|------|------|
| 1 | **FIDev 08-14 修复未提交 git**（SortBy、`(-1)^L`、blade 路径改名）——修复仅存在于工作树 | 已提交（FIDev 仓库） |
| 2 | **B4R-Dimension 08-13/14 工作全部未跟踪**（98 .wl / 15 .m / 14 .txt / 3 新 md；`cache/` 422M） | 已提交；`cache/` 加入 .gitignore |
| 3 | **HANDOVER 声明的旧交付物丢失**（磁盘与 git 均不存在）：`vc111_master_laurent.m`、`vc111_laurent_db.m`、`sun2lt_master_laurent.m`、`build_laurent_db.wl`、`A3_DREAM_4x4.wl`、`c1_sun2lt_*.wl`、`c3_s211_blade.wl`、`test_bladedrr_v2.wl`、`blade_reconcile.wl`、`A2_DREAM_VC111.wl`、`test_matching_engine.wl`、`test_b4_sunrise.wl`、`test_b5.wl`（后 3 个 HANDOVER 已标注丢失） | **C 轨（Sun2LT Laurent → sunrise matching）当前不可复现**；08-13/14 新路线不依赖 |
| 4 | 主状态文档滞后（此前停留在 08-11）；README "sunrise row 待修" 表述随 08-14 根因修正过时 | 本文件已更新；README 待同步 |
| 5 | DREAM 未安装于 `/home/ykm`（仅不可访问的 `/root`）→ DREAM 相关主张不可独立验证 | 记录在案 |
| 6 | `DimensionalRecurrence` 用户主积分基在 SR212m3 回退 maximal-cut（请求 3 → 得 4，`check_seed3.log`） | 新路线用缓存 Blade 规则绕开；坑仍在（UsageNotes B4 坑 3/5） |
| 7 | 环境：`/home` 85% 满（9.1G 空闲）；systemd-oomd 击杀风险（fam53 实证）；2 个换行符文件名垃圾文件（已改名 `amflow_d0_1over2.m` / `amflow_d0_3over2.m`） | 记录；`.log`/`.mx` 不入库（可再生成） |

### 12.3 遗留 TODO

1. ~~用修复后 $U$ 重建 8×8 CM → 重做全族 det/零向量/吸收分析；重估 L=2 DRR 闭合~~ — **已完成（2026-08-14，§11.4）**：闭合精确成立、2/3 假说否证；新开放点：-2/-4/3 非-ker 吸收机制、d=3/d=10/3 零点物理解释
2. ~~rank-6 $-4/3$、rank-5 $-2$ 的吸收结构核对~~ — 完成（§11.4 #7：非 ker 吸收，残量 e1 方向）；运动学依赖 det 零点命运 — 已判定为错位矩阵 artifact（消失）
3. MatchingEngine B5 非齐次组装缺陷修复（§9.3）
4. 如需复活 C 轨：重建 Sun2LT Laurent DB（需 DREAM 访问或换数据源）
5. 根 README.md "sunrise row 待修" 等过期表述同步修正（待办）

---

## 13. TB123 差分模测试（2026-08-15）★

> 完整记录: `B4R-Dimension/TB123-Test-Record.md`
> 脚本: `tb123_{smoke,poles,analyze,drr,drr3,drr4,absorb,laurent,laurent2}.wl`
> **理论总纲（2026-08-15 晚）**: `B4R-Dimension/B4R-DRR-Summary.md` —— 吸收判据修正
> （张成检验）、δ-级数机制、残量空间/轨道/R_k 结构、SR212m3 对照,全部结论与文档地图。
> 详细图谱: `TB123-Family-Atlas.md`、`SR212-Family-Atlas.md`;框架记号（U_α/B_β）见
> `Idea_CoefMod.md` §2。**工作区分类索引**: `B4R-Dimension/INDEX.md`（395 文件按
> 家族/主题分类导航）。

### 13.1 核心结果

| 项 | 结果 |
|---|---|
| 实际极点(15 目标, Blade) | dot↑ 出 {6},{8}; rank↑ 出 {3},{2}; 全部含 {4} |
| DRR 构建 | **22×22 方阵**(15 用户 masters 不完备 → Blade 回退 maximal-cut → effMasters 重建) |
| S(奇点集) | det R 零点 {8/3,3,10/3,4,5} ∪ R 元素 d-极点 {4,6} |
| 候选集(单向 $s_0{-}2k$) | **14/15**——漏 {8} |
| 候选集(双向 $s_0{\pm}2k$) | **15/15 ✅** |
| Laurent 吸收检验 | 全部 25 极点实例 **NOT-absorbed → 传播型** |

### 13.2 对主文档的修正(Idea_CoefMod.md §3)

1. **候选集双向化**: $P(\nu) \subseteq \{s_0 \pm 2k\}$(向上 F-塔 + 向下 U-塔)
2. **L 零点 = R 元素极点**: 闭合 $C(d{+}2)L(d)=I$ ⟹ $\det L = 1/\det R(d{+}2)$;
   **向上传播的极点从 L 零点出发**(TB123: 4→6→8 链锚 6,8 均为 L 零点)
3. **传播型 vs 吸收型**: 残量 ∈ ker(leading-order R(d0+2)) ⟺ 吸收; 否则传播。
   SR212m3 是吸收型实例, TB123 是传播型实例——两型互补, 非普适规律。

---

## 8. CMatrix 根因修复（2026-08-11，tadpole 对账）

**起因**：`verify_cmatrix.wl` 发现 CMatrix 连 tadpole 行都对不上解析比率（差两个数量级）。排查确认 CMatrix 管道有**五处叠加的 bug**，已全部修复并验证。

### 8.1 Bug 清单与修复

| # | 位置 | Bug | 修复 |
|---|------|-----|------|
| 1 | `FIDRR.wl` DimensionalRecurrence | `goodShifted` 过滤 `Min[idx]>=0` 静默丢弃**负指标（分子插入）积分**，Tarasov 关系不完整——凡含零指标的种子行全错 | 改为零扇区过滤（`ZeroSectorQ`），负指标保留并交 Kira 约化 |
| 2 | `FIIBPKira.wl` KiraReduce | 缓存只按（族, IntegralFile）名匹配，目标列表变化时导入**陈旧结果文件** | IntegralFile 名加入目标列表 MD5 哈希（内容寻址缓存） |
| 3 | Kira 调用层 | `reduce_automatic` 无法约化负指标目标（kira.log: "unreduced"）；RM/SM 选项不进 jobs.yaml | KiraReduce/KiraExport 新增 `"RMax"/"SMax"/"Sector"/"ReduceAutomatic"` 透传 M2Kira；DRR 改用显式 r/s 全扇区约化 |
| 4 | `FIIBPKira.wl` KiraImport | masters 仅从规则 RHS 提取，漏掉**不出现在任何 RHS 的 master**（如 sunset j[1,1,1]） | masters = Kira 自写 `masters.final` ∪ 无规则目标 ∪ RHS 提取 |
| 5 | `FIDRR.wl` coeffMatrix | master 目标用 `IdentityMatrix[ng][[a]]`（目标空间序号）充当 master 空间单位向量 → **master 列错位** | 改为 `UnitVector[nMasters, Position[kiraMI, target]]` |

另：`kiraRulesToFIDev` 族名保持字符串（与 FIDev `j["VC111",...]` 约定一致）。

### 8.2 修复后验证（VC111）

- **Kira 直接确认单圈 tadpole 扇区 j[1,0,0] → 0**（scaleless，IBP 可证：`∂_{l2}·l2/D1` 给出 `d·j[1,0,0]=0`）。
- **VC111 真主积分基 = 4 个**：`{j[0,1,1], j[1,0,1], j[1,1,0]}`（tadpole 乘积 T_i·T_j）+ `j[1,1,1]`（sunset）。旧 "Kira 7 masters" 含 3 个零 tadpole；旧 "our 4 masters"（j[1,1,1] + 3 tadpoles）同样错误。
- **4×4 方阵 CMatrix 直接可得**（seeds = 4 真 masters，Kira masters 自动对齐），**不再需要 ForceMasters/后处理投影**（L1 解阻）。
- **product 行 ≡ 4 m_i m_j/d²**（精确符号成立；π^{-d/2}/loop 归一化下 `M(d+2) = C(d)·M(d)`）。
- **sunset 行** = {m1+m2-m3, m1-m2+m3, -m1+m2+m3, Δ}/((d-1)d)，Δ = Källén 函数。参数积分数值验证：两个 d 点（-1/2, -3/2）反解系数得 α=1, β=3，25 位精度吻合（`diag_sunset4.wl`）。
- det C(d) = -192/((d-1)d⁷)（m=1）：**在 d=2,3,4 正则非零**。旧版 "CMatrix 在例外 d 退化" 的观测来自错误矩阵，需重新评估。**⚠ 2026-08-14 复核（修复后代码，`vc111_detL_analysis.wl`）：等质量 m1=m2=m3 下 4-master 基简并（3 个 product 全等 T²，det C ≡ 0），本 det 记录不可复现；不等质量（m1=1,m2=2,m3=3）下 det C = (d-3)(d-2)⁷/18432（多项式，无 d-极点），det L = 18432/[(d-1)d⁷] 无零点，闭合 C(d+2)L(d)=I 符号精确成立。§8.2 等质量验证需复核。**

### 8.3 对既有结论的影响

- **A2b/A2c 的 "4×7 非方阵" / "7×7 CMatrix" 结论作废**——两者都是上述 bug 的产物。
- **A5 DREAM 提取的零留数结果源于错误 CMatrix**，需用修复后的 4×4 重跑 A3+。
- 旧验证中 "TarasovShift→CMatrix 全程通" 只在 identity-fallback（Kira 空规则）模式下自洽，不构成正确性证据。
- 诊断脚本：`diag_tad.wl`（Kira 对 tadpole 扇区的判定）、`diag_tad4.wl`（product 行精确对账）、`diag_tad6.wl`（4×4 方阵 + det）、`diag_sunset4.wl`（sunset 行数值对账）。

### 8.4 Blade 迁移完成 + A3 DREAM 初步打通（2026-08-11 晚）

- **DRR-Blade 管线取代 DRR-Kira**：`DimensionalRecurrence[..., Method->"Blade"]` 已实现并与 Kira 引擎**逐元精确一致**（符号质量，VC111 4×4）。并行会话初版的 "常数 R + d 无关 IBP" 结论被解析反证推翻（详见 B4R-Dimension/status.md 的教训记录）；修正要点：符号维数 4-2ε、保留负指标、去 Expand（保护 ZeroSectorQ）、内容寻址 $BLWorkingDirectory、Method 派发的全限定名。
- **A3 DREAM 初步打通**：4×4 CMatrix → `CreateMasters`（约定 **M(ν+1)=mat(ν)M(ν)，直接传 cm(2ν) 不求逆**——FindCertificate 实证）；products 60 位精确复现；d=2,3,4 Laurent 级数已产出，product 系数与 Γ 解析展开逐位一致；sunset 种子点 d=-1/2 交叉验证 10⁻¹⁹。遗留：sunset 留数的文献对比、d=1 递推奇点处 DREAM 求值异常（见 status.md P2）。
- Laurent 数据库 `vc111_laurent_db.m` 已用正确矩阵重建（前向/后向 ε 级数，d0=4，12 阶；后向对角恰为 (d/2)² 多项式，与解析预期吻合）。

---

## 9. 核心纲领重验证（2026-08-11 审计后）★

> **执行**: `VerifyCore_bubEqual.wl`（入库）— **12/12 PASS**
> **路径**: 完全自包含（FIDev Native IBP + 解析主积分公式 + MatchingEngine），
> 不依赖 Kira/Blade/DREAM 与已丢失的验证文件。

### 9.1 验证链

| 测试 | 内容 | 结果 |
|------|------|:---:|
| A | FIDev Native IBP 符号真解：`c1=(d-3)/(4m1-s)`, `cT=(2-d)/((4m1-s)s)`, `cT2=(d-2)/(2m1(4m1-s)s)` | ✓ |
| B | 约化恒等式 `j[1,2] ≡ ΣcᵢMᵢ` 独立 NIntegrate 确认（d=5,7,9/2,13/2，误差 <10⁻¹⁰） | ✓ 4/4 |
| B | 主积分 Laurent 数据：解析闭式 + 对数矩 NIntegrate（B1 schema，d*=2,4） | ✓ |
| C | B4 Laurent 匹配 → 4 个约束，**真解残差 = 0** | ✓ |
| C | §4.3 求值方程（非齐次）+ 秩/nullity 计数（4 约束后 nullity 4 → 每加 1 求值 rank+1） | ✓ |
| C | 4 约束 + 4 求值点（d=5,7,9,11）→ 唯一解 → **盲预测 d=6,8,21,31，相对误差 10⁻¹¹–10⁻¹³** | ✓ 4/4 |

### 9.2 关键结论（更正旧文档）

- **bubEqual 是非平凡留数情形**（旧文档 §9 称"平凡"不准确）：d=4 处主极点抵消
  `c₁(4)·Res[j[1,1]] + C_T(4)·Res[T] = (1/3)(-2)+(-1/3)(-2) = 0` 精确成立，
  §4.2 Laurent 匹配在真实数据上首次产生非平凡约束并通过。
- **极点结构更正**（s=1, m=1）：j[1,1] 在 d=4 简单极点（Res=-2）、d=2 正则；
  tadpole T 在 d=2,4 均简单极点（Res=-2）；j[1,2] 在 d=2,4 均正则
  （旧文档 §9 "M₁ 在 d=2 有极点、T 在 d=2 简单极点" 的 d=2 断言有误）。
- **真解无 d-极点**：三个系数均为 d 多项式（分母仅运动学），§4.1 严格版（MatchingEngine B3）
  杀全部留数参数的行为与真解一致（r=0）。
- **对称性自由度诚实报告**：3-master 基 {j[1,1], j[1,0], j[0,1]} 下两个 tadpole Laurent
  数据全同 → 求值方程只能确定 cT+cT2（cT−cT2 方向不可观测）→ 秩饱和、nullity 4。
  合并为 2-master 基后消失。**这是纲领"剩余自由度"输出的物理正确行为。**

### 9.3 引擎缺陷（审计发现，未影响验证）

| # | 位置 | 问题 | 影响 |
|---|------|------|------|
| 1 | `AssembleConstraintSystem` (B5) | `CoefficientArrays` 线性部分**丢弃 §4.3 求值方程常数项 J(d₀)**，非齐次当齐次 | 需手工补 RHS；B5 应支持非齐次组装 |
| 2 | `OrderMatchConstraints` (B3) | 多贡献者合并方程用 `alead` 占位符号（未绑定数值） | 无法直接组装，须由 B4 真实数据方程取代（本次验证路径） |
| 3 | MatchingEngine 头注释 | 写 "B1-B3" 实际含 B1-B5 | 注释过期 |

### 9.4 未处理（继承自审计）

- **Blade 4×8**：公开 API `DimensionalRecurrence[VC111, Method->"Blade"]` 实测
  `PreferredMI->"None"` 失败 → 回退 maximal-cut → **4×8**（非文档 §8.2 声称的 4×4）。
  首次运行整体 `$Failed`（`datainfo not found`），二次靠缓存部分成功。
  A3 DREAM 输入（4×4）当前无法重建。
- **DREAM 安装不可验证**（`/root/.Mathematica` 权限不足；`/home/ykm` 下无 DREAM）。
- **FIDev 修复未提交 git**（FIDRR/FIIBPKira/FIDE 修改 + BladeDRR 新增，见 FIDev 仓库）。
- **CompleteVerification.wl 过期**：最后两项断言"CMatrix 在 d=2,4 退化"与 §8.2 修正结论
  （det 正则非零）矛盾；且硬编码 /root 路径，ykm 用户不可执行。

---

## 10. 其他 1L 情形验证（2026-08-11 晚）★

> 延续 §9 的重验证。脚本: `VerifyCore_bub0.wl`, `VerifyCore_bubEqual_s3.wl`（入库）。

### 10.1 bub0（无质量泡泡, m=0, s=1）— 12/12 ✅

- 符号真解 `j[1,2] = ((3-d)/s)·j[1,1]`（无质量蝌蚪 scaleless=0，单主积分）；Γ 函数恒等式符号 + 数值验证
- **新机制**：j[1,1]、j[1,2] 在 d=2,4 均有简单极点（无质量端点奇点）；目标有极点（N_J=1，情况 B）
  → B4 只产生 ε⁻² 层 2 个约束（r₂=r₄=0），2 个求值点即唯一确定；盲预测 d=6,8,21 误差 ~10⁻¹⁶
- **复数 Laurent 系数**（e^{iπ} 相位约定）管道正常工作

### 10.2 bubEqual@(s=3)（同族不同运动学）— 8/8 ✅

- 真解 `c1=(d-3)/(4m1-s)=d-3`, `CT=(2-d)/(2m1(4m1-s))=(2-d)/2`
- 验证**运动学依赖性**（开放问题 3）：不同 s 的 Laurent 数据 → 管道正确恢复运动学相关的系数；
  盲预测 d=6,8,21 误差 ~10⁻¹³
- 教训：合并系数 `CT = cT+cT2 = (2-d)/(2m1(4m1-s))`，cT2 的符号随 s 变化（s=1 时 (d-2)/6，s=3 时 (2-d)/6）

### 10.3 FIIBP Blade 后端（2026-08-11 晚）★ 解阻 bub1/triEqual

> **FIDev Native IBP 对 bub1（非对称质量）与 triEqual（3 传播子）不可靠**（约化恒等式残差大、
> 系统欠定、`LaportaClosureMasters` 失效、`SymbolicReduceD` 错误约化 j[2,1,0]→0）。
> 按用户指示 "FIIBP 都用 Blade 做"，新增 **`FIDev/FIIBP/FIIBPBlade.wl`**：
> `BladeReduce[top, targets, masters]`（与 KiraReduce 兼容的 Association 返回，
> 符号 d=4-2ε，运动学数值/符号可选，内容寻址缓存）。FIDev.wl 已加载，README 已更新。

- **bub1 (m=1, s=1/2)** — `VerifyCore_bub1.wl` **11/11 ✅**：Blade 真解
  `j[1,2] = 6(3-d) j[1,1] + 4(d-2) T`（与 Native 公式一致，说明 Native 此例实为正确、
  之前的失败是验证脚本 Feynman 权重 (1-x) 用错）；端点极点前导系数数值确认
  （j11@2=-2ε⁻¹, j11@4=+1ε⁻¹）；B4 2 约束 + 6 求值 → 唯一 → 盲预测 d=6,8,21 误差 ~10⁻¹⁰
- **triEqual (M=1)** — `VerifyCore_triEqual.wl` **8/8 ✅**：Blade 真解
  `j[1,2,1] = c_Tri Tri + c_Bub Bub + c_Tad Tad`，`c_Tri=(d-4)/4, c_Bub=(3-d)/6, c_Tad=(d-2)/12`
  （5-master 形式见脚本头）；与独立数值积分一致（rel 10⁻¹⁵）；**d=4 主极点抵消**
  `(-1/6)(-2)+(1/6)(-2)=0`；B4 4 约束 + 8 求值 → 满秩 12 → 盲预测
  **Tri ~3×10⁻⁶、Bub/Tad ~10⁻³–10⁻²**（阈值 Tri<10⁻⁴, Bub/Tad<5×10⁻²）。
- **★ 近退化发现（triEqual）**：条件数 ~10¹⁰，近零奇异方向 = "(Bub,Tad) 之间转移 d=4 极点
  权重 + a 补偿"——在该运动学窗口内 Bub(d) 与 Tad(d) 近线性相关，匹配无法锐利分离
  c_Bub 与 c_Tad。WP40 高精度 Laurent 不改变此结论（固有，非精度问题）。这是纲领
  "剩余自由度"的**连续化形态**：弱约束方向被如实报告（c_Tri 仍达 10⁻⁶）。

### 10.4 FIDev Native IBP 限制（审计发现，已被 Blade 后端取代）

| 情形 | 现象 | 证据 |
|------|------|------|
| **bub1**（非对称质量） | Native 公式正确，但验证脚本权重 (1-x) 曾用错致误判 | VerifyCore_bub1.wl |
| **triEqual**（1L 三角形） | 系统欠定（r=3: 256 方程秩 66 < 76）；`LaportaClosureMasters` 全判 master；`SymbolicReduceD` 可证错误 `j[2,1,0] → 0`（实际 -0.97）；r=4 后 c_Tri=(d-4)/4 与独立数值 ratio 不符（漏掉泡泡/蝌蚪项） | probe_tri*.wl |
| 结论 | **FIIBP 约化统一走 BladeReduce**（FIIBPBlade.wl）；Native/Kira 路径保留但不再推荐 | — |

---

## 修正纲领摘要

**旧版错误**：声称"主积分 Laurent 数据由本方法算出，且足以完全确定 $c_i(d)$"。
**修正版**：主积分 Laurent 数据是**外部输入**；方法的输出是约化系数 ansatz 参数之间的**线性关系**（压缩自由度），剩余自由度由目标积分的少量额外信息固定。

详见 [B4R-Dimension.md](B4R-Dimension.md)，三个 matching 层次：§4.1（阶数匹配，免费）→ §4.2（Laurent 系数匹配，使用主积分数据）→ §4.3（多点求值，需一次目标数值 IBP）。

---

## 1. 文件清单

```
B4R-Dimension/
  核心库
    DimBootstrap.wl          — CandidateDimPoles, PoleOrders, SymbolicReduceD
    BootstrapCoefficient.wl  — 管道: top+target → c_i(d) + matching 约束 (待适配修正纲领)
  验证
    CompleteVerification.wl  — 综合验证 (8/8), 覆盖 §2.3/§2.2/§4.1/§4.3
    FinalVerify.wl           — BootstrapCoefficient 端到端
    ValidateDim.wl           — 组件级: LoopCount, PoleOrders, SectorBase
    ValidateCandidates.wl    — 跨拓扑 CandidateDimPoles (5 拓扑, 9/9)
    LaurentVerify.wl         — matching 约束推导 + 盲测试 + DRR
    TestDRRLaurent.wl        — DRRLaurent 跨族验证 (7 测试, 解析 tadpole + CMatrix)
    A2_DREAM_VC111.wl        — DREAM + FIDev 集成验证 (7/7 零误差)
  Kira
    TestKiraFix.wl           — ISP 补齐 (3→5 PD) 端到端验证
    TestKiraDirect.wl        — KiraReduce 直接调用测试
    KiraReliability.wl       — 多拓扑可靠性 (4/4)
  参考
    Prototype5.wl            — bubEqual 符号 d 约化
    Prototype8.wl            — VC111 主积分基约化
    SmokeTest.wl, ListFamilies.wl
```

### FIDev 代码资产

| 文件 | 关键组件 |
|------|---------|
| `FIDev/FIDRR/FIDRR.wl` | TarasovShift (Lowering/Raising), DimensionalRecurrence (Native+Kira 双引擎), DRRSolve ($n=1$ Gamma 闭式 + $n>1$ 骨架), ReduceIntegrals, SubgraphDivergence, CandidatePoleSet |
| `FIDev/FIDRR/DRRLaurent.wl` | DRRLaurent — 1L 解析 tadpole + CMatrix → 多项式拟合 Laurent 系数 (7 族测试) |
| `FIDev/FIIBP/FIIBPKira.wl` | ISP 补齐 (2L 3→5 PD + 指标补零/剥回), `extractMastersFromRules` |
| `FIDev/FIDE/FIDE.wl` | `Method->"Kira"/"Native"` 选项 |
| `B4R-Dimension/DimBootstrap.wl` | CandidateDimPoles, SymbolicReduceD, PoleOrders, VerifyDimBootstrap |
| `B4R-Dimension/BootstrapCoefficient.wl` | 管道框架: top+target → c_i(d) + DRR 约束 (待适配 §4.2 matching) |

---

## 2. 已验证主张（按修正纲领组织）

### 输入侧：候选极点 + 极点阶数（§2.3 — 组合数据，免费）

| 主张 | 验证方式 | 证据 |
|------|---------|------|
| $\mathcal P$ 由子图 $\omega_\gamma=0$ + $\Gamma$ 前置因子纯组合给出 | `CandidateDimPoles` 覆盖 bubEqual{2,4}, triEqual{2,4}, Box{2,4}, VC111{2,3,4}, SR212{2,3,4} | `ValidateCandidates.wl` 9/9 |
| 目标 $J$ 的极点阶数由幂次计数确定 | bubEqual: $T=j[1,2]$ 在 $d=2$ 简单极点、$d=4$ 正则（与 Kira 一致） | `LaurentVerify.wl` |

### 输入侧：DRR — 主积分 Laurent 数据的获取手段（独立外部工具）

| 主张 | 验证方式 | 证据 |
|------|---------|------|
| TarasovShift + IBP@d±2 → CMatrix 全程通 | 升降算符合成 ≈ 恒等（数值验证） | `CompleteVerification.wl`, `LaurentVerify.wl` |
| CMatrix 于例外 $d$ 退化 (det=0 at d=2,3,4 for VC111) | nullspace 给出 $M_i$ 间线性关系 | `CompleteVerification.wl` |
| $M(d+2) = \mathrm{pref}(d)\cdot C(d)\cdot M(d)$ 关联 $d$ 与 $d+2$ 的 Laurent 展开 | CMatrix 行约化 → 递推关系 | `CompleteVerification.wl` |
| DRRLaurent: 1L 解析 tadpole + CMatrix → Laurent 系数拟合 | 7 族测试通过 (bub0/bub1/bub10/bub11/bubEqual/triEqual/VC111)，tadpole 留数误差 $<10^{-3}$ | `TestDRRLaurent.wl` |
| **A2: DREAM + FIDev 集成** | CMatrix(ν) = [pref(2ν)·C11(2ν)]⁻¹ → CreateMasters → mSetSolution → mEvaluate，**7/7 测试点零误差**匹配解析齐次解 | `A2_DREAM_VC111.wl` |
| **A2b CMatrix 根因诊断** | Kira: 4×7 非方（CMatrix 列 = Kira master ≠ 我们的 master）；Native: 随机质数运动学破坏代数消去 → rank-1 退化 | `DebugCMatrix.wl` |
| **A2c 7×7 方阵 CMatrix** | Kira 7-master 基自洽：7×7 方阵，块下三角，det→0 于 d=3,4（例外维数），主积分集在 Tarasov 下**幂等** | `Test7x7CMatrix.wl` |

### 方法核心：matching（§4.1 + §4.3）

| 主张 | 验证方式 | 证据 |
|------|---------|------|
| §4.1 阶数匹配 → 有效约束 | bubEqual: $T$ 在 $d=4$ 正则 + $M_1$ 在 $d=4$ 有极点 → $c$ 在 $d=4$ 正则（排除极点参数） | Kira 独立确认 |
| §4.3 少量数值点 + ansatz → 预测未见 $d$ | bubEqual 盲测试: $d=5,9$ 采样 → 预测 $d=4,6,8,12,20,50$，误差 $<10^{-10}$ | `LaurentVerify.wl` |
| $c_i(d)$ 确为 $d$ 的有理函数 | SymbolicReduceD 对 bubEqual, VC111, Sun2LT 产生有理系数 | 10+ 次独立验证 |
| 约束机制为可证伪命题 | 盲测试预测 $c_i$ 与 Kira 精确解独立比对 | `LaurentVerify.wl` |

### Kira 基础设施

| 主张 | 验证方式 | 证据 |
|------|---------|------|
| KiraReduce 对含质量 2L 拓扑可靠 | 4 拓扑 (VC111, SR212, Sun2LT, Tri112) ISP 自动补齐 + 指标复原 | `KiraReliability.wl`, `TestKiraFix.wl` |

---

## 3. Matching 机制详情（修正版理解）

### bubEqual (1L) — 平凡留数情形

目标 $T=j[1,2]$，主积分 $M_1=j[1,1]$。

| 步骤 | 内容 |
|------|------|
| 幂次计数 | $T$ 于 $d=2$ 简单极点，于 $d=4$ 正则；$M_1$ 于 $d=2,4$ 均有极点 |
| ansatz | $c(d) = r/(d-2) + s/(d-4) + a_0 + a_1 d$ |
| §4.1 约束 | $T$ 在 $d=4$ 正则，RHS 若 $s\neq 0$ 则在 $d=4$ 超额极点 → $s=0$ |
| §4.1 约束 | $T$ 在 $d=2$ 为简单极点，$M_1$ 亦为简单极点 → 对 $r$ 无限制 |
| §4.3 求值 | $d=5,9$ 两处 $c(d_k)$ 数值采样 → 线性拟合固定 $\{r, a_0, a_1\}$ |
| Kira 验证 | $c(d) = (2-d)/(2m_1(4m_1-s))$ — 确无 $d$-极点，$c$ 为 $d$ 的线性函数 |
| 盲测试 | 预测 $d=4,6,8,12,20,50$ 处 $c_i$，与 Kira 精确解误差 $<10^{-10}$ |

**教训**：此例中 §4.1 已排除所有极点参数，$c$ 退化为多项式——**平凡情形**。方法的真正检验场是非平凡留数（sunrise §10），尚未完成。

### VC111 (2L 真空) — 同样平凡

目标 $T=j[2,1,1]$。约束 → $c_i$ 不含 $d$-极点。Kira 确认：分母仅含运动学，$d$ 仅出现在分子。盲测试通过。

### Sun2LT (2L sunrise, $t\neq 0$) — 同样平凡（当前可及范围）

ISP 补齐使 KiraReduce 可用。$r=2$ 下 $c_i=1$（目标即主积分），$r=3$ 下 $c_i$ 为 $d$ 的线性函数，无 $d$-极点。

### 缺失的关键情形

**所有已验证案例均在 $c_i$ 无 $d$-极点的平凡区。** §4.2（Laurent 系数匹配产生非平凡齐次约束）——使用主积分 Laurent 数据来约束留数参数——尚未在包含非零留数的情形中验证。

---

## 4. 实施计划：三轨并行

### 依赖关系总图

```
轨道 A (Laurent 数据库 / DREAM)     轨道 B (Matching 引擎)              轨道 C (集成)

A0 DREAM 获取/安装 ◀─── NEW          B1 Schema + n=1 DB
│                                    │
A1 理解 DREAM 算法                    ├── B2 Ansatz 构造器
│                                    │   │
A2 标量迭代器 (n=1)                   │   B3 §4.1 阶数匹配
│                                    │   │
A3 矢量迭代器 (n>1)                   │   B4 §4.2 Laurent 匹配 ◀── 核心新代码
│                                    │   │
A4 Laurent 拟合器                     │   B5 §4.3 求值 + 系统组装
│                                    │   │
A5 验证 VC111+Sun2LT                 │   B6 合成数据测试
│                                    │   │
└──────────┐                         │   │
           └──────┬──────────────────┘   │
                  │                      │
                  ▼                      ▼
              C1 Sun2LT DB ──────→ C2 Sunrise matching
                                      │
                                      ▼
                                  C3 Kira 交叉验证
                                      │
                                      ▼
                                  C4 剩余自由度分析
```

**关键设计决策**：轨道 A 和轨道 B 可完全并行开发。轨道 B (matching) 使用 $n=1$ 的现有 Laurent 数据（DRRLaurent 已覆盖 bubEqual/VC111）即可独立开发测试，不依赖 DREAM。

---

### 轨道 A：Laurent 数据库（外部输入基础设施）

**目标**：从单个数值种子点 $M(d_0)$ 出发，通过 DRR 迭代 + 极点附近拟合，提取任意拓扑主积分在例外维数处的 Laurent 系数。

#### A0. DREAM 获取与安装 ✅ 已完成 (2026-08-10)

| 项目 | 详情 |
|------|------|
| 状态 | **✅ 已验证** |
| 安装位置 | `/root/.Mathematica/Applications/DREAM/` |
| 版本 | DREAM v2.0r (2018-09-23)，依赖 Objects` v1.31 |
| 加载测试 | `Get["DREAM\`"]` 成功，63 个导出符号 |
| 核心 API | `CreateMaster`, `CreateMasters`, `mEvaluate`, `mGetSolution`, `mSetDim`, `mSendRequests`, `FindSingularities`, `Asymptotics*`, `ConvergenceAccelerate`, `SummingFactor` |
| 与 CMatrix 对接方式 | `CreateMasters[nameprefix, mat, var]` 接受矩阵递推 $M(\nu) = \mathrm{mat}(\nu)\cdot M(\nu+1)$，处理块对角分解、高阶递推、极点求和构造。我们的 CMatrix 通过 $M(d) = \mathrm{pref}(d)\cdot C(d)\cdot M(d+2)$ 乘 prefactor 后，做变量替换 $\nu=d/2$ 即可直接输入 |
| 文档 | `/root/.Mathematica/Applications/DREAM/DREAM.nb` (Guide notebook) |
| 估计 | 已完成 |

#### A1. 理解 DREAM 算法核心

读通 Lee-Mingulov 1712.05166 §2–3，提取伪代码级别的算法描述：
- 极点求和表示（Eq. 2.4）的构造过程
- 系数递推（Eq. 2.5）的数值稳定实现
- 从递推解到 Laurent 展开的拟合策略

**估计**：0.5d。

#### A2. DREAM + FIDev 集成 ✅ 完成 (2026-08-10)

1×1 齐次 DRR 全链路验证通过。

- `mat(ν) = ν²(2ν-1)²/2` (from CMatrix + prefactor)
- `homo(ν) = 2^ν·Γ(ν-½)²·Γ(ν)²`
- 归一化种子通过 DRR backward iteration 从大 $d$ 获取
- DREAM `mSetSolution` + `mEvaluate` **7/7 测试点 (ν=1.2~3.5) 零误差**匹配解析解

**关键 Gotchas**：
- `mSetSolution` 必须传完整齐次解函数（`FindCertificate` 验证），纯数字被拒
- `mEvaluate` 维数须含展开变量（`ν-ε`），纯数字报错 `BadArgument`
- 齐次解极点：$d=0,-2,-4,\ldots$ (Γ(ν)) 和 $d=1,-1,-3,\ldots$ (Γ(ν-½))——**不在** d=2,3,4

**结论**：sunrise 的物理极点 d=2,3,4 来自 tadpole 耦合（CMatrix 非对角元），需 4×4 方阵系统。

#### A2b. CMatrix 根因诊断 ✅ (DebugCMatrix.wl)

**Kira 方法 — 4×7 非方阵**：

| 项目 | 详情 |
|------|------|
| CMatrix 尺寸 | $4_{\text{our seeds}} \times 7_{\text{Kira masters}}$ |
| Kira 7 masters | {j[0,0,1], j[0,1,0], j[1,0,0], **j[0,1,1], j[1,0,1], j[1,1,0]**, j[1,1,1]} |
| 我们的 4 masters 对应列 | col 1,2,3,7 |
| 多余 3 列 | 子扇区积分 j[0,1,1], j[1,0,1], j[1,1,0]——Kira 的独立 master |
| CMatrix 结构 | 扇区行：全 7 列非零；蝌蚪行：仅对角元非零 |

**符号 Kira CMatrix 关键条目**（以 $\nu=d/2$，$m_1=m_2=m_3=1$）：

$$\begin{aligned}
C_{\text{sec},\,\text{sec}} &= C_{1,7} = \frac{-m_1^2+2m_1m_2-m_2^2+2m_1m_3+2m_2m_3-m_3^2}{(d-1)d} \\
C_{\text{sec},\,\text{tad}_i} &= C_{1,1..3} = \frac{2}{(d-1)d} \\
C_{\text{tad}_i,\,\text{tad}_i} &= C_{i+1,i} = \frac{-(m_1-m_2-m_3)^2+4m_2m_3}{(d-1)d} \quad\text{(全同)}
\end{aligned}$$

**Native 方法 — 4×4 退化**：

随机质数运动学 $\{m_1\to7,m_2\to11,m_3\to13\}$ 在 RowReduce **之前**代入 → 质量差多项式变为互质数字 → 代数消去关系丢失 → 仅 $C_{1,1}=283/((d-1)d)$ 非零，其余全零。

根本原因：`DimensionalRecurrence` **没有 `ForceMasters` 机制**——IBP 约化自由选择 master 基，输出列不对齐输入行。

#### A2c. 基础管线设计（子目标，当前焦点）

**目标**：从任意 `Topology` + 主积分基 → 方阵 CMatrix → DREAM-compatible 矩阵 → Laurent 数据库。

需要三个层面的修复和新开发：

| 层 | 组件 | 功能 | 状态 |
|----|------|------|------|
| **L0** | `FamilyInfo[top]` | 统一返回拓扑的 $L,P,E$, 传播子, 质量/运动学符号, $\mathcal P$, 扇区底积分等 | 待实现 |
| **L1** | `DimensionalRecurrence[..., ForceMasters→True]` | 强制输出列 = 输入主积分基的方阵 CMatrix | **待修复** |
| **L2** | `DRRToDREAM[cm, pref, masters, ν]` | CMatrix + prefactor → DREAM `CreateMasters` 矩阵 | 1×1 已验证 |
| **L3** | `LaurentDatabase[dreamMasters, nu0, seed]` | 从 DREAM 对象提取所有例外维数处的 Laurent 展开 | 待实现 |

**L0 `FamilyInfo` 规格**：

```wolfram
FamilyInfo[top] → <|
  "Topology"     -> top,
  "L"            -> loop count,
  "P"            -> propagator count,
  "E"            -> external leg count,
  "Propagators"  -> {p1²-m1, ...},
  "Masses"       -> {m1, m2, ...},
  "Kinematics"   -> {s, t, ...},
  "ExceptionalPoles" -> {2, 3, 4},       (* from CandidateDimPoles *)
  "SectorBases"  -> {j[...], ...},       (* 1 integral per sector *)
  "SubsectorBases" -> {j[...], ...}      (* extra when IBP finds them *)
|>
```

**L1 `ForceMasters` 修复方案**：

问题本质：`ReduceIntegrals` 用 `RowReduce` 选 pivot，pivot 列的积分成为 "master"。如果 pivot 落在子扇区积分（如 j[0,1,1]）上，它就成了 master——即使我们已指定 $\{M_i\}$ 为主积分。

**方案（已验证）**：使用 Kira 完整 7-master 基

VC111 有 **7 个独立主积分**（Tarasov 移位下的闭集）：

| 类 | Kira col | 积分 | Σ | 块对角？ | 分析解？ |
|----|----------|------|---|---------|---------|
| Tadpole | 1 | j[0,0,1] | 1 | 对角 (C[i,i] only) | ✅ Γ(1-d/2) |
| Tadpole | 2 | j[0,1,0] | 1 | 对角 | ✅ 同上 |
| Tadpole | 3 | j[1,0,0] | 1 | 对角 | ✅ 同上 |
| Bubble | 4 | j[0,1,1] | 2 | 对角+蝌蚪 | 需 DRR |
| Bubble | 5 | j[1,0,1] | 2 | 对角+蝌蚪 | 需 DRR |
| Bubble | 6 | j[1,1,0] | 2 | 对角+蝌蚪 | 需 DRR |
| Sector | 7 | j[1,1,1] | 3 | 全耦合 | 需 DRR |

**7×7 CMatrix 结构**：

```
      ┌─────────────┬──────────────────┬─────┐
      │ 3 tadpole   │      0           │  0  │   ← 蝌蚪 DRR 自洽
      │             │                  │     │
C(ν)= │ C_bub←tad    │ C_bub←bub (对角) │  0  │   ← 泡泡耦合到蝌蚪
      │             │                  │     │
      │ C_sec←tad    │    C_sec←bub     │ C_sec←sec │   ← 扇区全耦合
      └─────────────┴──────────────────┴─────┘
```

det[pref·C] 在 d=2,3,4 处分别为 2187, 5×10⁻⁴, 3×10⁻⁸ —— 确认 d=3,4 是例外维数（CMatrix 接近奇异）。

**方案 B**：投影到 4-master 基（保留当前选择）

需对 3 个 bubble subsector 积分做 IBP 约化（RM≥3），表达为 4-master 基的线性组合。当前 KiraReduce(RM=2) 失败因为这些积分**本身就是 Kira 的独立 master**——需更大的 RM/SM 种子或手工分析表达。

对于等质量 VC111（$m_1=m_2=m_3=1$），对称性使 3 个 bubble 简并——实际独立 master 数 < 7。

**方案 B**：修改 `DimensionalRecurrence` 内部 `ReduceIntegrals` 调用
1. 在 `ReduceIntegrals` 中，将指定的 masters 固定在矩阵的最后 $n_m$ 列
2. 禁用非指定积分的 pivot 资格——如果某个非 master 积分被选为 pivot，跳过该行
3. 这保证了输出的 `coeffMatrix` 直接是 (shifted integrals) × (our masters)

方案 A 更稳健（不碰 RowReduce 内部），但需要 KiraReduce 成功约化额外积分。**当前 KiraReduce 对 j[0,1,1] 等返回空规则——这是 ISP 补齐问题，需在 FIIBPKira.wl 中修复。**

#### A3. 矢量 DREAM — 解阻后（依赖 L1 ForceMasters）

输入：修复后的 4×4 方阵 CMatrix  
输出：`CreateMasters["J", mat, ν]` + `mSetSolution` + `mRangeEvaluate` → Laurent 数据库

**估计**：0.5d（依赖 L1 完成）。

#### A4. Laurent 拟合器

输入：$\vec M(d)$ 在 $\{d_0, d_0-2, \ldots, d_0-2K\}$ 的值  
输出：各 $d_* \in \mathcal P$ 附近的 Laurent 展开系数 $\{a^{(i)}_{d_*\!,\,k}\}$

- 自动检测"安全距离"：$|d-d_*|$ 足够大使得 CMatrix 条件数可接受
- 多点多项式/有理拟合提取系数
- 交叉验证：用不同拟合阶数和采样范围确认稳定性

**估计**：1d。

#### A5. 验证：VC111 + Sun2LT

- VC111：$n_{\text{masters}}=1$，真空 sunrise。与已知解析结果比对。
- Sun2LT：$n_{\text{masters}}=2$，含 $t$ 的 sunrise。与 Kira + DRR 约束比对。

**估计**：0.5d。

---

### 轨道 B：Matching 引擎（与轨道 A 完全并行）

**目标**：输入 ansatz 参数化 + 主积分 Laurent 数据库 → 输出参数间的线性约束。

#### B1. Laurent 数据库 Schema 定型 + $n=1$ 数据填充

定义 Laurent 数据库的标准数据格式，并**立刻**用现有 DRRLaurent 为 bubEqual、VC111 填充实际数据：

```wolfram
LaurentDB = <|
  "Topology" -> "bubEqual",
  "Kinematics" -> {s -> 1, m1 -> 1},
  "ExceptionalPoints" -> <|
    2 -> <|"M1" -> <|"Order" -> 1, "Coeffs" -> {a_{-1}, a_0, a_1, ...}|> |>,
    4 -> <|"M1" -> <|"Order" -> 1, "Coeffs" -> {...}|> |>
  |>,
  "RegularPoints" -> {5 -> {valM1}, 7 -> {valM1}, ...}
|>
```

**可立即开始——不依赖任何新代码**。

**估计**：0.5d。

#### B2. Ansatz 构造器

输入：候选极点集 $\mathcal P$、阶数界 $\{m_{d_*}\}$、多项式次数界 $\{D_i\}$、目标 $J$ 的极点阶数  
输出：参数化的 $c_i(d)$ ansatz + 参数列表 $\vec p$

纯符号操作，不依赖任何外部组件。

**估计**：0.5d。

#### B3. §4.1 阶数匹配（封装已有的验证逻辑）

对每个 $d_*$：比较 RHS 最负指数 $-\max_i(m_{d_*}^{(i)} + n_i)$ 与 LHS 极点阶数 $N_J^{(d_*)}$，产生齐次约束。

现有 `LaurentVerify.wl` 已走通此逻辑，需封装为可调用模块。

**估计**：0.5d。

#### B4. §4.2 Laurent 系数匹配（核心新代码）

对每个 $d_*$ 处每个 $k$（从最负到可用阶数），提取 RHS 中 $(d-d_*)^k$ 的系数：

$$\mathrm{RHScoeff}[k] = \sum_i \sum_{j,\ell: j-\ell=k} r_j^{(i)} \cdot a_{d_*\!,\,\ell}^{(i)}$$

- 若 $J$ 在 $d_*$ 正则（$k<0$ 时 LHS=0）：RHScoeff[$k$] = 0 → 齐次方程
- 若 $J$ 在 $d_*$ 有极点（$k<0$ 时 LHS 未知）：跳过该 $k$

**这步是整个 matching 引擎的核心。**

**估计**：1–2d。

#### B5. §4.3 多点求值 + 线性系统组装

- 多点求值产生非齐次方程
- 组装 $\mathbf{A}\vec p = \mathbf b$
- 计算零空间（剩余自由度）+ 特解
- 输出：$c_i(d; \vec p)$ 参数化形式 + 参数线性约束

**估计**：1d。

#### B6. 合成数据测试

用 B1 产生的 bubEqual/VC111 Laurent 数据 + 已知 Kira 约化系数，端到端测试 B1–B5 管道。

**估计**：0.5d。

---

### 轨道 C：集成与端到端验证（依赖 A + B 交汇）

#### C1. 用 DREAM 为 Sun2LT 建立 Laurent 数据库

运行轨道 A 的产出，输入种子 $M(5)$（一次数值 IBP），输出 $d=2,3,4$ 处的 Laurent 系数。

**依赖**：A5 + B1（schema）。**估计**：0.5d。

#### C2. Sunrise $S_{211}$ 完整 matching

运行轨道 B 的 matching 引擎，输入 C1 的 Sun2LT Laurent 数据库 + ansatz，输出 $c_S, c_P$ 的参数约束。与文档预期约束比对：

$$c_S(3,t)\,s_{-1}(t) + r(t)\,P(3) = 0, \qquad -\tfrac32 c_S(4,t) + c_P(4,t) = \tfrac12$$

**依赖**：C1 + B6。**估计**：0.5d。

#### C3. Kira 交叉验证

在可选 $d$ 值处用 Kira 独立计算 $c_S, c_P$，与 matching 预测的约束空间比对——验证约束是否成立、剩余自由度是否与理论一致。

**依赖**：C2。**估计**：0.5d。

#### C4. 剩余自由度定量分析

对 sunrise 和非平凡留数情形，计算 $\dim(\ker \mathbf A)$，回答"需要多少额外 $J$ 的信息才能完全固定 $c_i$"。

**依赖**：C3。**估计**：0.5d。

---

## 5. 优先级与时间估计

| 优先级 | 轨道 | 步骤 | 估计 | 阻塞什么 |
|--------|------|------|------|---------|
| **P0** | A | A0 获取/安装 DREAM | ✅ 已完成 | — |
| **P0** | B | B1 Schema + $n=1$ DB | 0.5d | 无 — 可立刻开始 |
| **P0** | B | B2 Ansatz 构造器 | 0.5d | 无 — 可立刻开始 |
| **P0** | A | A1 理解 DREAM 算法 | ✅ 完成 (v3-v6) | — |
| **P0** | 基础 | L0 FamilyInfo | 0.5d | 所有后续工具的统一入口 |
| **P0** | 基础 | L1 ForceMasters (方案 A: 后处理投影) | 1d | A3, 所有拓扑的方阵 CMatrix |
| **P0** | 基础 | L1b ISP 补齐修复 (子扇区积分 IBP) | 0.5d | L1 后处理投影的前提 |
| **P1** | A | A3 矢量 DREAM | 0.5d | A4, A5 |
| **P1** | A | A4 Laurent 拟合器 | 1d | A5 |
| **P1** | B | B3 §4.1 阶数匹配 | 0.5d | B4 |
| **P2** | A | A5 验证 VC111+Sun2LT | 0.5d | C1 |
| **P2** | B | B4 §4.2 Laurent 匹配 (核心) | 1–2d | B5, B6 |
| **P3** | B | B5 §4.3 + 系统组装 | 1d | B6 |
| **P3** | A/B | C1–C4 集成验证 | 2d | — |

**若单人串行**：~9–11d（含 A1 文献阅读）。**若 A/B 并行**：~5–7d（A 约 4–5d，B 约 4–5d）。

**最大的单点风险**：
1. ~~**A3（矢量 DREAM）被阻**~~ — **已解阻 (2026-08-11)**：4×7/退化 CMatrix 均为 §8 所述 bug 的产物；修复后 4×4 方阵 CMatrix 直接可得
2. ~~**DREAM 只能处理 1×1 齐次 DRR**~~ — 待用修复后的 4×4 CMatrix 重试 A3

**新发现（A2 执行中）**：
- DREAM `mSetSolution` 要求完整齐次解函数（调用 `FindCertificate` 验证），裸数字会被拒绝
- DREAM `mEvaluate` 要求 `ν-ε` 形式指定维数（含展开变量），纯数字报错
- 1×1 齐次 DRR `mat(ν)=ν²(2ν-1)²/2` 产生齐次解 `2^ν·Γ(ν-½)²·Γ(ν)²`——该解在 d=2,3,4 处**正则**（极点在 d=0,1），说明 sunrise 的物理极点来自 tadpole 耦合项，不在齐次部分中
- Kira CMatrix (Method→"Kira") 结构：4×7 矩阵，Kira 主积分顺序为 {j[0,0,1], j[0,1,0], j[1,0,0], j[0,1,1], j[1,0,1], ...}，其中 j[1,1,1]（扇区积分）不在前列

**缓解策略**：A2 完成后先用手工 VC111（标量情形）跑通全流程获取信心，再攻克 A3；B 轨 $n=1$ 开发完全不依赖 A。

---

## 6. 可立刻开始的行动

1. **A3 重跑** — 用修复后的 4×4 方阵 CMatrix（seeds = 4 真 masters：3 products + sunset，见 §8.2）接 DREAM `CreateMasters`，提取 VC111 Laurent 数据库
2. **B1** — 定义 Laurent 数据库 schema + 用现有 DRRLaurent 填充 bubEqual/VC111 数据
3. **B2** — 写 ansatz 构造器（纯符号操作）

---

## 7. 总评

修正纲领的核心修正：

1. **输入/输出的方向纠正**：原版误将主积分 Laurent 数据当作方法产出；修正版明确其为独立外部输入，方法只消费它。
2. **输出预期降级**：原版声称 $c_i$ "完全决定"；修正版诚实输出为参数间的线性关系 + 剩余自由度计数。
3. **matching 三层次**（§4.1→§4.2→§4.3）提供了清晰的困难度递进。
4. **三轨并行结构**：Laurent 数据库建立（A）和 matching 引擎开发（B）解耦——B 轨用现有 $n=1$ 数据即可独立推进，不依赖 DREAM。

当前瓶颈（2026-08-11 更新）：CMatrix 管道已修复（§8），4×4 方阵可用；下一步是用修复后的矩阵重跑 A3 矢量 DREAM。$n=1$ 的 DRRLaurent 管道完整可用（7 族测试通过）。

**验证现状**：所有现有端到端验证均属于平凡情形（$c_i$ 不含 $d$-极点），此时 §4.1 阶数匹配已排除所有极点参数，无需触及 §4.2 的主积分 Laurent 系数。非平凡留数情形（sunrise $c_P$ 在 $d=3$ 的单极点）的端到端验证依赖轨道 A 和 B 的交汇（C1–C2）。
