# B4R-Dimension 工作区分类索引(2026-08-15, 子目录化 + 清理)

> 本索引分类本目录全部 **385 个文件**(2026-08-15 起按家族/主题**物理分入子目录**,
> 与 §2 分类表一致;同日归档 45 个死脚本/孤儿数据至 `_archive/`, 见 §3.4;
> `HANDOVER.md` 归档、TB123 三文档合并为 `TB123.md`、Status §1–§10 归档至
> `Status-Archive-2026-08.md`、`Idea_CoefMod.md` 并入 `B4R-Dimension.md`(第一部)、
> 图谱统一家族命名(`Box.md`/`SR212m3.md`)、sr212m0 无质量对照(8 脚本 + `SR212m0.md`)
> 与通用图谱引擎 `Common/FamilyAtlas.wl` 亦于 2026-08-15 完成)。
> 命名约定: `家族_功能.扩展名`。
> **布局**: 根目录 = 文档(11 .md) + 12 个家族子目录 + `Common/` + `_archive/` + `cache/`。
> **运行约定**: 脚本在其所在子目录内运行; 同族数据文件用裸名 `Get`, 跨族数据用
> `../家族/文件名`(DRR/Tools 的跨族引用已在 2026-08-15 统一改写)。

## 1. 总览(385 = 372 子目录 + 11 根文档 + 2 通用模块)

| 子目录 | 文件数 | 内容 |
|---|---|---|
| `SR212m3/` | 124 | 2L sunrise 有质量 + sr212m0 无质量对照(08-15) |
| `TB123/` | 61 | 2L3P 无质量 Tri-Box(08-15 主战场) |
| `Box/` | 42 | 1L4P 盒 + 1L 泡泡(08-15 图谱) |
| `Tools/` | 23 | 调试/检查/工具(已清理 08-15) |
| `DRR/` | 35 | DRR 理论分析(与家族解耦的结构研究) |
| `NP222/` | 18 | 2L2P 非平面盒(调试链已归档) |
| `AMFlow/` | 24 | AMFlow 交叉验证(d 极点探测) |
| `Framework/` | 19 | 早期框架/验证(大写前缀) |
| `TRI/` | 8 | 1L 三角(旧探针已归档) |
| `BaikovLetter/` | 8 | BaikovLetter 包对照 |
| `massless_sunrise/` | 6 | 无质量 sunrise 闭合 |
| `VC111/` | 4 | 2L 真空 sunrise |
| `Common/` | 2 | **通用前导 + FamilyAtlas 通用图谱引擎**(见 §6) |
| `_archive/` | 46 | **归档**(40 死脚本 + 2 失败日志 + 3 孤儿数据 + 1 历史交接文档;gitignored,可从 git 历史恢复) |
| `cache/` | 1.7G | Blade/FIDev 约化缓存(内容寻址,勿动) |
| 根文档 | 11 | 见 §4 |

类型统计(不含 cache/_archive): 171 脚本(163 族脚本 + 7 族 Common + 1 B4RCommon) + 117 日志(不入库,见 §7) + 84 数据 + 11 文档 + 2 通用模块(B4RCommon + FamilyAtlas) = 385。

## 2. 家族要点

### TB123(61)—— 2L3P 无质量 Tri-Box,08-15 主线

| 类别 | 文件 | 说明 |
|---|---|---|
| **数据** | `tb123_poles2.mx` | 15 目标约化规则 + 实际 d 极点表(权威) |
| | `tb123_drr.mx` | 22×22 raising CM(重建后) |
| | `tb123_fracspan_rules.mx` / `tb123_frac_rules.mx` / `tb123_rank34_rules.mx` / `tb123_fracspan_new.mx` | rank5-8、dot+rank 扩展目标规则 |
| | `tb123_lowering.mx` | 22×22 lowering CM(det L 分析) |
| **脚本** | `tb123_verify.wl` | 独立复核(极点表/S/候选集/吸收) |
| | `tb123_theory{1..3}.wl`、`tb123_rk{1,2}.wl`、`tb123_orbits.wl`、`tb123_residues.wl`、`tb123_eig.wl` | 理论分析(吸收判据/残量空间/轨道/R_k/本征值) |
| | `tb123_atlas.wl`、`tb123_fractional.wl`、`tb123_frac_analyze.wl`、`tb123_fracspan{2}.wl`、`tb123_frac_final2.wl`、`tb123_growth.wl`、`tb123_predict.wl` | 家族图谱/分数零点/增长 |
| | `tb123_poles.wl`、`tb123_analyze.wl`、`tb123_drr{3,4}.wl`、`tb123_absorb.wl`、`tb123_laurent{2}.wl`、`tb123_smoke.wl`、`tb123_lowering.wl` | 原始管线(约化/极点/DRR/吸收/Laurent) |

### SR212m3(117)—— 2L sunrise 有质量,历史主战场

| 类别 | 文件 | 说明 |
|---|---|---|
| **数据** | `sr212m3_drr8_v2.mx` | 8×8 raising CM(修复后 U,权威) |
| | `sr212m3_lowering_v2.mx` | 8×8 lowering |
| | `sr212_3m_isp_rules_v{2,3,4}.mx`、`sr212_3m_highrank.mx`、`sr212_3m_highdotrank.mx`、`sr212_3m_extra_rules.mx`、`sr212_3m_red_8basis.mx` | 各代约化规则 |
| | `sr212_3m_highrank_poles.txt`、`sr212_3m_isp_poles_v{3,4}.txt`、`sr212_3m_isp_reduction_table.txt`、`sr212_3m_drr{8,}.txt`、`sr212_isp_reduction_table.txt` | 极点/约化表 |
| **脚本** | `sr212m3_rebuild_v2.wl`、`sr212m3_absorb_v2.wl` | 重建 + 吸收验证(TODO3) |
| | `sr212_atlas{2}.wl`、`sr212_orbits.wl` | 家族图谱、轨道共线性 |
| | `sr212_3m_isp_poles_v{1..4}.wl`、`sr212_3m_highrank.wl`、`sr212_scan_highdotrank.wl`、`sr212_highdotrank_analyze.wl` | ISP 极点/高 rank 扫描 |
| | `sr212_3m_drr{8,}_*.wl`、`sr212_raising_subgraph{2}.wl`、`sr212_lowering_*.wl`、`sr212_block_inverse.wl`、`sr212_inverse_check.wl`、`sr212_subdet.wl`、`sr212_polezero_corr.wl`、`sr212_fill_disconnected{2}.wl` | DRR 结构/闭合/零向量 |
| | `sr212_3m_allcorners.wl`、`sr212_distinct_coeff.wl`、`sr212_numeric_inverse.wl`、`sr212_isp_probe.wl`、`sr212_sunrise_isp_probe.wl`、`sr212_order_test.wl`、`sr212_final_regress.wl` | 辅助验证/回归 |

### 其他家族

| 家族 | 要点 |
|---|---|
| **NP222**(18) | `np222_drr_raising_v{1..5}.mx`(DRR 重建;**v5 = 修复后重建,2026-08-15 05:14,判定未归档/未复核**)、`np222_sector_analysis.wl`、`np222_verify_fix{2}.wl`、`np222_ordercheck.wl`、`np222_locaterow.wl`(调试链 badrows/dbg_run/order_test/recon2/row46 已归档) |
| **VC111**(4) | `vc111_drr_v2.mx`、`vc111_detL_analysis.wl`、`vc111_reduction_table.txt` |
| **TRI**(8) | `tri0_drr_v2.mx`、`tri0_drr7.mx`、`tri_drr_close.mx`、`tri0_verify2.wl`、`tri_detL_analysis.wl`、`tri_drr_close.wl`(旧探针 tri0drr/tri1num/tri2/tri0_verify 已归档) |
| **Box**(42) | `oneloop_Box_drr.mx`(15×15 CM)、`box_rules.mx`/`box_rules_drr.mx`/`box_kin2_drr.mx`(约化规则)、`box_atlas.wl`(图谱)、`box_verify.wl`、`box_kernels3.wl`、`box_infinity.wl`、`box_inf2.wl`(无日志,交互运行)、`box_kappa.wl`、`oneloop_{bub*,triEqual}_drr.mx`(1L DRR 验证,oneloop_detL_scan.wl 动态产出)、`oneloop_detL_scan.wl`、`oneloop_polezero.wl` |
| **AMFlow**(23) | `amflow_d0_{0,1,2,3,4,5,6,1over2,3over2,-1,-2}.m`(d 点数值,amflow_generic.wl 动态引用)、`amflow_tri0_d0_{2,3,4,6}.m`、`amflow_generic.wl`、`AMFlowPoleProbe{,_tri0}.wl` |
| **BaikovLetter**(8) | `baikovletter_{test,compare,compare2,numcmp}.wl` — ⚠ 依赖 `LandauTools/Baikovletter/` 下的 `BaikovLetter.wl`/`BaikovAll.wl`(需 $Path 或绝对路径,本目录内不存在) |
| **massless_sunrise**(6) | `massless_sunrise_close_v2.{wl,mx,log}`(L=2 闭合重估) |

### DRR(34)—— 与具体家族解耦的结构研究

| 主题 | 文件 |
|---|---|
| lowering 恒等式/平衡 | `lowering_{full_identity,balance_complete,balance_final,infinity_balance,leading_balance,kappa_homogeneous,identity_debug}.wl` |
| κ=1/d 无穷远 | `kappa0_analysis.wl`、`kappa_expansion_nullity.wl`、`poly_subspace_dim.wl` |
| det R / det L | `detL_analysis.wl`、`detR_factorize.wl`、`detR_minor.wl`、`detR_nullvec.wl`(跨族数据经 `../SR212m3/`、`../TRI/`、`../TB123/` 读取) |
| Laurent/其他 | `laurent6.wl`、`laurent_final.wl`、`diff_pattern.wl`、`doublepole.wl`、`solve_k.wl`、`tadpole_dir.wl`、`r0_span.wl` |

### Framework(19,大写前缀)

`BootstrapCoefficient.wl`、`DimBootstrap.wl`、`MatchingEngine.wl`、`CMatrixDatabase.wl`、
`ValidateCandidates.wl`、`ValidateDim.wl`、`CompleteVerification.wl`、`FinalVerify.wl`、
`KiraReliability.wl`、`BladeApartTable.wl`、`BladeDotPoles.wl`、`DiagDRRPoles.wl`、
`BoxPoleSuperset.wl`、`BoxReductionTable.wl`、`VerifyCore_{bub0,bub1,bubEqual,bubEqual_s3,triEqual}.wl`

### Tools(23)

`check_{U,absorb,absorb2,families,seed,seed2,seed3}.wl`、`test_{trueU}.wl`、`cmp_seed.wl`、
`crosscheck_{targets,v4}.wl`、`fidev_{U_check,drr_check}.wl`、`inspect_sr212_coeff.wl`、`j111check.wl`、
`build_tri_data.wl`、`verify_star_identity.wl`(调试一次性脚本 debug/j211/peek/test_*/variants 已归档)

## 3. 已知问题(2026-08-15 审计)

1. **语法不完整脚本(8,均为历史遗留,`-script` 容忍解析下曾运行,输出已在对应 .log)**:
   `NP222/{np222_sector_check2,np222_test,np222_verify_fix}.wl`、`SR212m3/sr212_orbits.wl`、
   `TB123/{tb123_drr4,tb123_eig,tb123_laurent,tb123_rk2}.wl`
   (含尾部括号失衡; 复跑前需先修语法。另有 3 个语法残缺且无产出的脚本已归档: tb123_eig2 /
   tb123_fracspan_final / np222_badrows)。
2. **BaikovLetter 族依赖外部包**(见 §2 该行)。
3. **临时产物**: `tb123_fracspan_new.mx` 等可考虑删除(0 字节 `sr212_3m_highdotrank_v2.mx` 已于 08-15 删除)。
4. **NP222 v5 判定未归档**: `np222_ordercheck.wl` 用修复后 BladeDRR 重建 v5(2026-08-15 05:14),
   输出未存盘,结论未知 —— 复跑该脚本的判定段即可得(约数分钟)。
5. **cache/ 1.7G**: 内容寻址,勿清理; 删除会触发 Blade 重算(数小时级)。
6. **归档记录(2026-08-15)**: 40 个死脚本(无日志、无文档证据引用、被后续版本取代/纯调试一次性,
   详见各家族行的"已归档"注)+ 2 个失败运行日志 + 3 个孤儿数据
   (`sr212m3_drr8_v3.mx`、`diagdrr_output.txt`、`tri0_reduction_table.txt`) 移入 `_archive/`;
   `sr212_3m_highdotrank_v2.mx`(0 字节)删除。均可在 git 历史恢复。

## 4. 文档导航(12,根目录)

| 文档 | 角色 |
|---|---|
| **`INDEX.md`** | **本索引**(分类导航,子目录布局) |
| `B4R-Dimension-TheoryReview.md` | **理论审查**(2026-08-16):主纲领数学思路整理 + 不足清单 D1–D11 + 补足方案 P1–P9(挠模表述/Casoratian 比/κ=0 首项递归/表观奇点 desingularization/Γ 输入极点类) |
| **`B4R-DRR-Summary.md`** | **总纲**:两族+BOX 对照、吸收判据修正、残量/轨道/R_k 结构、文档地图 |
| **`B4R-Dimension.md`** | **主纲领**(2026-08-15 合并):第一部 差分模框架(原 Idea_CoefMod,系数格/差分方程,U_α/B_β 记号) + 附录 A matching 纲领(定稿) |
| `B4R-Dimension-Status.md` | 当前状态/审计(§11 起差分模路线) |
| `Status-Archive-2026-08.md` | Status §1–§10 归档(matching 线验证 + 三轨计划,2026-08-15 拆出) |
| `Box.md` | BOX 完整图谱(仿射 R、饱和核、坐标子空间、κ 结构) |
| `TB123.md` | TB123 合并文档:Part I 测试记录+复核、Part II 理论分析、Part III 完整图谱(2026-08-15 三合一) |
| `SR212m3.md` | SR212m3 图谱 + 两族对照 |
| `SR212m0.md` | SR212m0 无质量图谱(解耦 1x1 递推、e1 共线塔、rank 分数极点吸收;通用引擎验证) |
| `ReductionCoeffPoles.md` | 约化系数极点经验表(跨家族) |
| `DRR-Closure-Archive.md` | DRR 闭合恒等式档案 |
| ~~`HANDOVER.md`~~ | 交接记录(2026-08-11,历史)——已归档至 `_archive/HANDOVER.md`(2026-08-15) |

## 6. 共同模块(2026-08-15 提取)

**布局**: `Common/B4RCommon.wl`(通用前导)+ 各族 `Common.wl`(族级定义)。
**加载链**: 脚本 `Get["Common.wl"]` → 族模块 `Get["../Common/B4RCommon.wl"]` → FIDev。

| 模块 | 内容 | 覆盖 |
|---|---|---|
| `Common/B4RCommon.wl` | `Off[shdw]` + `$FIDevRoot` + FIDev 加载 + 规范 `normD`(d 与 $d) | 143 个脚本共用前导 |
| `Common/FamilyAtlas.wl` | **通用图谱引擎**: 14 检查项(det 因子化/零点谱/R_k/系数极点/吸收检验/κ/留数方向/L 结构/解耦), `RunFamilyAtlas[cfg]` 一键运行(清单见 `SR212m0.md` 附录) | sr212m0 已验证 |
| `TB123/Common.wl` | `kinNum`(×22)、`fam`、`jT`、`depth`、`rulesF`、`coeffVec`、`numRoots`、`dPoles`、`lcoef`、`lc` | 30/30 脚本 |
| `SR212m3/Common.wl` | `fam`、`kinH`、`numericRules`、`cleanName`、`SetTopology`(多行)、`numRoots` | 44/48 |
| `Box/Common.wl` | `kin`、`coeffVec`(rulesA 版) | 13/13 |
| `NP222/Common.wl` | `kin`、`fam`、`sectorOf`、`corners`、`RegisterAllFamilies[]` | 15/15 |
| `DRR/Common.wl` | `fam`、`kinH` | 19/21 |
| `Tools/Common.wl` | `kin`、`SetTopology`(单行) | 22/34 |

- **提取原则**: 只删除与模块**逐字相同**的行;变体(如 SR212 系 `normD` 只含 `d`、`rulesF[allR]` 版)留在脚本内,加载后遮蔽模块定义,行为零改变。
- **未改写脚本(19,前导异质/历史遗留,保留内联副本)**: `SR212m3/{sr212_3m_amflow_cancel,sr212_3m_isp_reformat,sr212_3m_isp_relations,sr212_amflow_cancel2}.wl`、`DRR/{laurent6,laurent_final}.wl`、`Tools/{build_tri_data,check_families,fidev_drr_check,fidev_U_check,inspect_sr212_coeff,j111check,j211,j211b,j211c,j211d,peek2,peek3}.wl`。
- **回归验证(2026-08-15)**: `tb123_verify.wl` 与 `box_verify.wl` 重构后重跑,与重构前日志**内容逐行一致**(15/15、140 目标 0 失败、0/560/840/560/140 全同);全库解析检查零新增失败。
- 规则: 新增脚本一律 `Get["Common.wl"]`,新工具函数先考虑放入族模块。

## 7. 维护建议

1. **`.log` 不入库**(`.gitignore` 已加 `*.log`):全部可由同名 .wl 重新生成; 随族存放于各子目录。
2. **`.mx` 不入库**(`.gitignore` 已有 `*.mx`):内容寻址数据,可再生成。
3. **临时/中间文件**: `sr212_3m_drr8_clean.mx`、`tb123_fracspan_new.mx` 等可考虑删除
   (08-15 已归档 40 死脚本 + 删 0 字节 mx, 见 §3.6)。
4. **`.m` 文件**(17):AMFlow 数值点输出与 `sr212_*_isp_rules.m`(旧 Kira 规则),多为一次性产物。
5. **cache/**:内容寻址缓存,勿清理(删除会触发 Blade 重算,数小时级)。
6. **运行约定**: 脚本在子目录内运行(相对引用自洽); 跨族数据引用一律 `../家族/文件名`;
   新脚本一律 `Get["Common.wl"]`(见 §6)。
7. **命名规范**:新增文件用 `家族_功能.扩展名`,并按 §1 放入对应子目录。
8. **归档约定**: 死脚本/孤儿数据移入 `_archive/`(gitignored;git 历史仍可恢复),不要直接删除。
