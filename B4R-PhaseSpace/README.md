# B4R-PhaseSpace — 相空间变量轨道的 Reduction Bootstrap

纲领见 [ReductionBootstrap-PhaseSpace.md](ReductionBootstrap-PhaseSpace.md)；
总体状态见 [../Status.md](../Status.md)。

## 目录结构

| 路径 | 内容 |
|------|------|
| [src/](src/) | 核心实现：`BootstrapPhaseSpace.wl`（cyclic vector → 局部指数 → 可允尾空间 → 拟设）、`TargetSingularity.wl`（目标积分奇点阶的解析提取） |
| [tests/](tests/) | 流水线测试驱动：`TestMoreFamilies.wl` / `TestBladeFamilies.wl`（+ 各自 `*Impl.wl` 实现文件，由包装 `Get`）、`TestJetConstraints.wl`（合成 jet 消去测试）、`TestTargetSingularity.wl`、`BootstrapValidation.wl` |
| [drivers/](drivers/) | 完整案例驱动：`PedagogTri.wl`、`PedagogBoxBlade.wl`、`SR212Bootstrap.wl`、`DB313DE.wl` |
| [probes/](probes/) | 一次性探测脚本（Blade/Kira masters 判定，开发期产物）：`ProbeBlade*.wl`、`ProbeKira*.wl` |
| [verify/](verify/) | 交叉验证脚本：`VerifyTriClosure.wl`、`VerifySR212Blade.wl` |
| `cache/` | Blade/FIDev 运行缓存（`.gitignore`，可再生） |

## 文档（本目录）

- [ReductionBootstrap-PhaseSpace.md](ReductionBootstrap-PhaseSpace.md) — 算法纲领
- [B4R-MultiFamily-Step3-Tests.md](B4R-MultiFamily-Step3-Tests.md) — 多族 Step-3 测试报告（Blade 后端，2026-08-11）
- [pedagogue-example.md](pedagogue-example.md) — 教学示例集
- [IBP-Solution-Plan.md](IBP-Solution-Plan.md) — IBP 求解完善方案笔记
- [FiniteFlow-Notes.md](FiniteFlow-Notes.md) — FiniteFlow 有限域重构学习笔记
- `computation-record.json` — Step-3 测试的机器可读记录

## 运行方式

```bash
wolframscript -file tests/TestBladeFamilies.wl             # 全部族
wolframscript -file tests/TestBladeFamilies.wl -- bub00 Tri
```

`tests/` 内包装脚本按 `$InputFileName` 自定位（`tests/../../..` = `Projects/`），
加载 `FIDev`、`src/BootstrapPhaseSpace.wl` 与 Blade。
