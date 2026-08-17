# B4R-Dimension 验证状态

> 最后更新：2026-08-15（**文档精简**：§1–§10（matching 线验证 + 三轨计划）归档至
> [Status-Archive-2026-08.md](Status-Archive-2026-08.md)；本文只保留当前主线 §11 起）
> 此前更新：2026-08-14（**差分模路线根因修复 + 项目审计**，见 §11-§12）
> 更早：2026-08-11（核心纲领验证 5 案例全过 51/51，见归档 §9-§10）、2026-08-10（修正纲领 + 分轨实施计划，见归档）

---

## 11. 差分模路线 + 根因修复（2026-08-13/14）★ 最新

> 新路线：把约化系数向量 $c_\nu(d)$ 组织为 $\mathbb{C}[d]$-格 $M_{cf}$，DRR 给出系数向量之间的**函数方程** $(\star)$，其极点链分析**先验地**给出 ansatz 的候选极点集与阶数界。
> 完整文档：`B4R-Dimension.md`（原理闭合 + 六步计算链）、`ReductionCoeffPoles.md`（d 极点/零点汇总表）、`DRR-Closure-Archive.md`（DRR 闭合归档 + FIDev 问题记录）。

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
| 7 | **吸收检查**（rank-3/5/6 极点，11 目标全过） | 极点 d0 残量 $\parallel \ker R_8(d_0{+}2)^T$：0 → 2（含 rank≥4 二重极点前导残量，e1 方向）、2/3 → 8/3、-2/3 → 4/3 全部确认；**-2（rank≥5）、-4/3（rank≥6）的 d0+2 = 0, 2/3 非 det 零点 → 不被 ker 吸收**（2026-08-17 已判定为**传播机制**：邻格点 $\nu{+}\alpha$ 在 0、2/3 的吸收极点经 $R(d_0{+}2)^{-T}$ 传到 $(\nu,d_0)$，传播公式定量验证差 = 0，见 sunrise 存档 §8.3） |

**结论**：8×8 全族 det/零向量/吸收分析在正确 CM 上重做完成；**L=2 DRR 闭合精确成立**——差分模路线（§11.1-11.2）的结构性障碍全部清除。剩余开放点：-2/-4/3 向下极点的传播链是否无限开放（$0\to-2\to-4$、$2/3\to-4/3\to-10/3$，P8 预言待 rank 7-8 验证）与塔高界；d=3（nullity 7）与 d=10/3 新零点的物理解释。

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

1. ~~用修复后 $U$ 重建 8×8 CM → 重做全族 det/零向量/吸收分析；重估 L=2 DRR 闭合~~ — **已完成（2026-08-14，§11.4）**：闭合精确成立、2/3 假说否证；-2/-4/3 机制 → **2026-08-17 已解（传播机制，见 sunrise 存档 §8.3）**；剩余：d=3/d=10/3 零点物理解释
2. ~~rank-6 $-4/3$、rank-5 $-2$ 的吸收结构核对~~ — **已完成**（§11.4 #7 + 2026-08-17 传播验证：$d_0{+}2=0,\frac23$ 处 R 可逆，极点为邻格点 $0$、$2/3$ 吸收极点的传播，$R(d_0{+}2)^{-T}$ 作用，差 = 0 精确）；运动学依赖 det 零点命运 — 已判定为错位矩阵 artifact（消失）
3. MatchingEngine B5 非齐次组装缺陷修复（归档 §9.3，即 `Status-Archive-2026-08.md` §9.3）
4. 如需复活 C 轨：重建 Sun2LT Laurent DB（需 DREAM 访问或换数据源）
5. 根 README.md "sunrise row 待修" 等过期表述同步修正（待办）

---

## 13. TB123 差分模测试（2026-08-15）★

> 完整记录: `B4R-Dimension/TB123.md`（Part I 测试记录 / Part II 理论分析 / Part III 图谱）
> 脚本: `tb123_{smoke,poles,analyze,drr,drr3,drr4,absorb,laurent,laurent2}.wl`
> **理论总纲（2026-08-15 晚）**: `B4R-Dimension/B4R-DRR-Summary.md` —— 吸收判据修正
> （张成检验）、δ-级数机制、残量空间/轨道/R_k 结构、SR212m3 对照,全部结论与文档地图。
> 详细图谱: `TB123.md` Part III、`SR212m3.md`;框架记号（U_α/B_β）见
> `B4R-Dimension.md` §2。**工作区分类索引**: `B4R-Dimension/INDEX.md`（395 文件按
> 家族/主题分类导航）。
> **⚠ 2026-08-15 晚修正**: §13.1 吸收检验行与 §13.2 #3 的"传播型 vs 吸收型"表述已被
> `TB123.md` Part II 修正——判据应为张成检验 $R^T r=0$（非平行检验）；修正后 TB123
> 低 d 极点与锚点均吸收、仅高 d dot 链传播，"两型互补"降级为"同一机制的两种采样截面"。

### 13.1 核心结果

| 项 | 结果 |
|---|---|
| 实际极点(15 目标, Blade) | dot↑ 出 {6},{8}; rank↑ 出 {3},{2}; 全部含 {4} |
| DRR 构建 | **22×22 方阵**(15 用户 masters 不完备 → Blade 回退 maximal-cut → effMasters 重建) |
| S(奇点集) | det R 零点 {8/3,3,10/3,4,5} ∪ R 元素 d-极点 {4,6} |
| 候选集(单向 $s_0{-}2k$) | **14/15**——漏 {8} |
| 候选集(双向 $s_0{\pm}2k$) | **15/15 ✅** |
| Laurent 吸收检验 | ~~全部 25 极点实例 NOT-absorbed → 传播型~~ **已修正**：判据误用平行检验；张成检验下 18/30 实例吸收、仅高 d dot 链（6→8→10）传播（见 `TB123.md` Part II §II.2） |

### 13.2 对主文档的修正(B4R-Dimension.md §3)

1. **候选集双向化**: $P(\nu) \subseteq \{s_0 \pm 2k\}$(向上 F-塔 + 向下 U-塔)
2. **L 零点 = R 元素极点**: 闭合 $C(d{+}2)L(d)=I$ ⟹ $\det L = 1/\det R(d{+}2)$;
   **向上传播的极点从 L 零点出发**(TB123: 4→6→8 链锚 6,8 均为 L 零点)
3. **传播型 vs 吸收型**: 残量 ∈ ker(leading-order R(d0+2)) ⟺ 吸收; 否则传播。
   ~~SR212m3 是吸收型实例, TB123 是传播型实例——两型互补, 非普适规律。~~
   **修正（`TB123.md` Part II §II.9-§II.10）**：分类降级为逐实例判定——两族均同时含
   吸收与传播实例，是同一机制的两种采样截面，非家族类型。

---

## 14. SR212m0 无质量对照 + FamilyAtlas 通用引擎（2026-08-15）★ 最新

> 完整图谱: `SR212m0.md`;引擎: `Common/FamilyAtlas.wl`(12 检查项,清单见该文档附录);
> 数据: `SR212m3/sr212m0_{drr_raising,drr_lowering,rules,rankrules}.mx`。

- **基与结构**: Blade 判 2 masters(sunset + 双泡泡), corner 可约化;2×2 方阵 DRR
  **完全对角**——两条独立 1×1 递推,det R 的 (d-3)³ = sunset×双泡泡 因子分解。
- **det R/L**: det R = (64/27)(d-3)³(3d-10)(3d-8)/(d-4),闭合 det L·det R(d+2)=1 精确;
  零点集 {3,8/3,10/3} 是 SR212m3 的子集(质量退耦抹掉 {2,4/3})。
- **dot 塔**: {4,6,8,10,12} 锚于元素极点 4(= L 在 2 的零点);sp 全部可逆 ⟹ **全传播**,
  留数恒 ∥ e₁(sunset),与 d=4 处 ker Res^T = e₂ **正交**——首阶即不湮灭
  (区别于 TB123 的"首阶吸收+次领头传播"混合机制)。
- **rank 塔**: 分数极点 {2/3,1,4/3} = det 零点的 U-移位,**全部一阶**,sp 处
  全部被 det 零点核精确吸收(1 维核被占满)——U-向下塔终止机制第三族确认。
- **κ=1/d**: leading 矩阵可逆 ⟹ 多项式增长无约束。
- **Rₖ/Lₖ 核序列与主部对齐（引擎 [8b][8c]）**: 锚点 4 的首阶留数 ∈ ker L₀^T(2)
  （向上塔源于 L 零点的精确内容）;rank 2/3、4/3 的 r₁ 仅 ∈ ker R₀^T(sp)（leading
  吸收）;d0=1 的 r₁(e₂ 方向）∈ ker R₁^T(3) 与 ker R₃^T(3)(R(3) 为零矩阵,首非零阶 1);
  塔级 6/8/10/12 两侧无任何核对齐（自由传播）。
- **基础设施**: 四族图谱检查项固化为通用引擎 `Common/FamilyAtlas.wl`（14 项，
  已接入主文档 `B4R-Dimension.md` 第一部"剩余代码化任务"节）,
  配置数据路径后 `RunFamilyAtlas[cfg]` 一键全检;sr212m0 为首个验证用例。
- **一般规则综合**: 四族实验 → 任意 ν 的极点位置/轨道/主部子空间一般规则
  R0–R6 + 判定流程 + 未闭合问题,见 `B4R-DRR-Summary.md` §10
  （主文档 §3 已挂指针）。
- **候选集**: 全部实测极点 ⊆ {s₀±2k | s₀∈S},S={8/3,3,10/3,4} ✓。

