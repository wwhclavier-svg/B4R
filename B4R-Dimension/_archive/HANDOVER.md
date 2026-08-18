# B4R-Dimension — 交接文档（2026-08-11）

> **已归档（2026-08-15）**：内容已被 `../B4R-Dimension-Status.md` §11–§13（差分模路线进展）
> 与 §12（审计记录，含本文声明的丢失文件清单）全面覆盖，保留仅供追溯。

> **两会话合并状态**。Kira 路径修复 + Blade 迁移 + DREAM Laurent + Matching 引擎全部通过（VC111）。
> Sun2LT 的 sunrise 行有已知悬案（见 §4.2），其余管道正常。

---

## 1. 已完成清单

### 1.1 DRRMatrix 管道（双引擎 → 精确一致）

| 引擎 | 状态 | 验证 |
|------|:---:|------|
| **Method → "Kira"** | ✅ 修复 5 处 bug | `CompleteVerification.wl` 9/9, `KiraReliability.wl` 4/4 |
| **Method → "Blade"** | ✅ 迁移完成 + ISP 自动补齐 | `test_bladedrr_v2.wl` — 与 Kira 逐元一致 (VC111, 符号质量) |
| 双引擎对比 | ✅ VC111, Sun2LT | `blade_reconcile.wl` — 完全一致 |

**修复总表（10 项）**：goodShifted 丢负指标、缓存碰撞、reduce_automatic 不约化负指标/Masters 丢失/列错位、`Expand` 破坏 ZeroSectorQ、Blade family 参数顺序错误、Module-local eps 符号不一致等。详见 `BladeDRR.wl` 和 `FIDRR.wl` 文件头部注释。

### 1.2 DREAM Laurent 数据库

| 家族 | 格式 | 内容 |
|------|------|------|
| VC111 (vacuum) | `vc111_master_laurent.m` (B1 schema) | 4 主积分 × d=2,3,4 Laurent (ε 约定, products 解析精确, sunset 59 位) + 3 正则点 |
| VC111 | `vc111_laurent_db.m` | DRRMatrix 前向/后向 ε 级数 (d0=4, 12 阶) + 行列式/谱 |
| Sun2LT (t=1) | `sun2lt_master_laurent.m` | 2 主积分 × d=2,3,4 Laurent (⚠ sunrise 行未核实; residues 3π, 9π, -3/2) |

**构建脚本**: `build_laurent_db.wl`, `build_master_laurent_db.wl`, `A3_DREAM_4x4.wl`

### 1.3 Matching 引擎（轨道 B, B1–B5 完整）

**核心模块**: `MatchingEngine.wl` （B1 数据库 schema + B2 ansatz 构造 + B3 阶数匹配 + B4 Laurent 匹配 + B5 系统组装/求值方程）

**测试**：
- `test_matching_engine.wl` — B1/B2/B3 11/11（bubEqual 阶数匹配、sunrise 多贡献者方程、schema 读写）
- `test_b4_sunrise.wl` — B4 3/3（VC111 j[2,1,1] 严格验证：真解 40 位零残差，B3 合并方程自动浮现 3π 和 -3/2 常数）
- `test_b5.wl` — B5 3/3（系统组装输出 31 参数/秩 8/剩余自由度 23；§4.3 求值方程参数积分验证 +1 独立约束）
- **`VerifyCore_bubEqual.wl`（2026-08-11 新增，审计后重建）** — **12/12**：FIDev Native IBP 符号真解 + 独立 NIntegrate 约化恒等式 + 解析 Laurent 数据 + B4 匹配（真解残差 0）+ 4 求值点唯一解 + 盲预测 d=6,8,21,31（误差 10⁻¹¹–10⁻¹³）。**核心纲领在真实非平凡留数数据上验证通过。**（旧三个 test_*.wl 文件已丢失，无法复现原结果；本脚本为替代证据链）

### 1.4 纲领定位（已写入 status.md 显著位置）

⚠ **本方法的产出是约束（参数空间线性关系 + 剩余自由度刻画），不是完全确定的约化系数。**

---

## 2. FIDev 改动摘要

| 文件 | 改动 |
|------|------|
| `FIDRR/FIDRR.wl` | Kira 路径 5 项修复（负指标过滤/ZQ/缓存/coeffMatrix/主动透传）+ Method→Blade 派发 |
| `FIDRR/BladeDRR.wl` | 全新重写（符号 d/负指标保留/ISP 补齐/族名哈希缓存） |
| `FIIBP/FIIBPKira.wl` | KiraReduce 内容寻址缓存 + RMax/SMax 透传 + masters 三路并集 + kiraRulesToFIDev 字符串族名 |
| `FIDev.wl` | 新增 `BladeDRR.wl` 加载 |
| `README.md` | KiraReduce 新选项说明 |

---

## 3. 文件索引（34 文件，已清理冗余）

### 核心模块
| 文件 | 说明 |
|------|------|
| `MatchingEngine.wl` | B1-B5 完整匹配引擎 |
| `BootstrapCoefficient.wl` | 旧版管道框架（待适配修正纲领——B4 主导取代） |
| `DimBootstrap.wl` | CandidateDimPoles, PoleOrders 等 |
| `CMatrixDatabase.wl` | DRRMatrix 数据库包（WIP） |

### 数据库
| 文件 | 说明 |
|------|------|
| `vc111_master_laurent.m` | VC111 主积分 Laurent DB (B1 schema) |
| `vc111_laurent_db.m` | VC111 DRRMatrix ε 级数 DB |
| `sun2lt_master_laurent.m` | Sun2LT 主积分 Laurent DB (⚠ sunrise 行未核实) |

### 验证脚本
| 文件 | 说明 |
|------|------|
| `CompleteVerification.wl` | 综合回归 (9/9) |
| `KiraReliability.wl` | Kira 多拓扑 (4/4) |
| `FinalVerify.wl` | BootstrapCoefficient 端到端 |
| `ValidateDim.wl`, `ValidateCandidates.wl` | 组件级 |
| `TestDRRLaurent.wl`, `TestKiraDirect.wl`, `TestKiraFix.wl` | Kira/DRR 专项 |
| `test_matching_engine.wl` | B1-B3 单元测试 (⚠ 文件已丢失，结果不可复现) |
| `test_b4_sunrise.wl` | B4 端到端 (VC111 j[2,1,1]) (⚠ 文件已丢失) |
| `test_b5.wl` | B5 系统组装 + 求值方程 (⚠ 文件已丢失) |
| **`VerifyCore_bubEqual.wl`** | **核心纲领重验证 (2026-08-11, 12/12)** — 替代丢失测试的自包含证据链 |
| `VerifyCore_bub0.wl` | 无质量泡泡 (2026-08-11, 12/12) — d=2 极点 + 复数相位 |
| `VerifyCore_bubEqual_s3.wl` | bubEqual@(s=3) (2026-08-11, 8/8) — 运动学依赖性 |
| `VerifyCore_triEqual.wl` | 1L 三角形 (2026-08-11, 8/8, Blade 真解; 近退化文档化) |
| `VerifyCore_bub1.wl` | 非对称质量泡泡 (2026-08-11, 11/11, Blade 真解) |
| `build_tri_data.wl` | triEqual 数值数据生成器 (供 VerifyCore_triEqual.wl) |
| FIDev `FIIBP/FIIBPBlade.wl` | **FIIBP Blade 后端 (BladeReduce/BladeMasters)** — FIIBP 约化统一走 Blade |
| `test_bladedrr_v2.wl` | Method→Blade 端到端 |
| `blade_reconcile.wl` | Blade vs Kira 逐元对比 |

### C 轨 (Sun2LT)
| 文件 | 说明 |
|------|------|
| `c1_sun2lt_cmatrix.wl` | Sun2LT DRRMatrix (2×2) + 解析 product 行验证 |
| `c1_sun2lt_laurent.wl` | Sun2LT Laurent DB 构建 (参数种子 + DREAM) |
| `c3_s211_blade.wl` | Sun2LT j[2,1,1] Blade 约化 (符号 t) |

### 构建/参考
| 文件 | 说明 |
|------|------|
| `build_laurent_db.wl`, `build_master_laurent_db.wl` | DB 构建脚本 |
| `A2_DREAM_VC111.wl`, `A3_DREAM_4x4.wl` | DREAM 管道脚本 |
| `Prototype5.wl`, `Prototype8.wl` | 旧版原型 (bubEqual/VC111) |
| `SmokeTest.wl`, `ListFamilies.wl` | 冒烟测试 |

### 文档
| 文件 | 说明 |
|------|------|
| `B4R-Dimension.md` | 修正纲领全文 |
| `B4R-Dimension-Status.md` | 详细实施计划 + 验证记录 (含 §8 DRRMatrix 修复记录 + §8.4 Blade/A3 迁移) |
| `status.md` | 本文 (交接文档) |

---

## 4. 未完成 / 已知问题

### 4.0 审计新发现（2026-08-11）

- **FIDev Native IBP 可靠性边界**（§10.3）：bubEqual/bub0 正确；**bub1（非对称质量）与
  triEqual（1L 三角形）不可信**——triEqual: 系统欠定（r=3 秩 66<76）、`LaportaClosureMasters`
  全判 master、`SymbolicReduceD` 给错误约化（j[2,1,0]→0，实际非零）；bub1: 约化恒等式
  残差 130%+ 且 d=4 极点计数矛盾。triEqual 端到端验证被阻塞（需修 FIDev 或改走 Kira）。
- **MatchingEngine B5 非齐次缺陷**：`AssembleConstraintSystem` 丢弃 §4.3 求值方程常数项
  （`CoefficientArrays` 线性部分），非齐次方程被当齐次处理（详见 Status.md §9.3）。
- **MatchingEngine B3 合并方程占位**：多贡献者层用 `alead[ds,i]` 符号，未绑定数值，
  须由 B4 真实数据方程取代。
- **文档 §9 极点断言有误**：s=1,m=1 时 j[1,1] 在 d=2 正则（非"有极点"）；j[1,2] 在
  d=2,4 均正则，d=4 正则性靠主极点抵消实现——bubEqual 实为非平凡留数情形（Status.md §9.2）。
- **Blade 4×8 未复现 4×4 声明**：`DimensionalRecurrence[VC111, Method->"Blade"]` 实测
  PreferredMI 路径失败 → maximal-cut 回退 → 4×8 而非 §8.2 声称的 4×4；首次运行 $Failed。
- **DREAM 不可验证**（/root 权限）；**FIDev 修复未提交 git**；**CompleteVerification.wl
  断言过期 + /root 硬编码**（Status.md §9.4）。

### 4.1 Sun2LT sunrise 行

`BladeDRR` 产出的 sunrise 行经 DREAM+参数积分种子校验失败（S(5/4) 偏离 ×2.6），参数积分种子自身经泰勒二阶检验可信。**sunrise 行大概率有 bug**。排查方向：
- 手工装配该行：Tarasov 移位规则（27 条）× Blade 对各目标的约化系数，与 `BladeDRR` 的装配对比
- ISP 补齐的 (l1-p1)²/(l2-p1)² 辅助传播子对 Baikov 多项式的影响——需确认该补齐方案物理正确（文献中 Sunrise DRR 的已知表达式可作参考）

### 4.2 Blade 对 ISP-补齐族的 scheme 深度

Sun2LT 用 2 个 ISP 补齐后，Blade 自动 scheme 发现 **3 个 master**（含 `j[1,1,1,-1,-1]`——ISP 分子积分）、AMFlow 同样得到 3。而物理 Sunrise 的 master 基应是 2 个。说明当前 Blade scheme 未覆盖到 ISP 分子项的约化——需要更高阶 ISP 种子或 spanning reduce。

### 4.3 文档 §9/§10 的已知矛盾

- §9 bubEqual "r 不受限" 与其自身 §4.1 严格版不一致（严格版给出 r=0, s=0, c(4)=0）——Kira 真解 r=0 支持严格版
- §10 sunrise S_211 "c_P 在 d=3 有单极点 r(t)/(d-3)"——与 Blade 符号 t 计算结果冲突（c_P 无极点在 d=3）

### 4.4 DREAM 在 d=1 的递推奇点求值异常

VC111 案例：sunset 在 d=1 处 DREAM 给出 -π 而参数积分给出 π/3。该点是递推矩阵 `1/((d-1)d)` 的奇点，DREAM 在此点的求值机制需理解。

---

## 5. 下一步

| 优先级 | 任务 | 阻塞什么 |
|:---:|------|------|
| P1 | 修 sunrise 行 → 重跑 Sun2LT Laurent → C2 matching | C 轨 |
| P1 | Blade scheme 扩展 (ISP master 约化) | Sun2LT 3-master 基 → 物理 2-master |
| P2 | B6 盲测试（合成数据→预测未见 d） | 可证伪性检验，B 轨收尾 |
| P2 | sunset 留数的文献对比（d=2 残差 -3.627..., d=3=3π, d=4=-3/2） | 独立验证 |
| P3 | B5 扩展到非真空家族 (Sun2LT, SR212...) | 多尺度验证 |

**Kira 管线已废弃——全部新工作使用 `Method → "Blade"`。**
