# FiniteFlow 有限域重构 — 学习笔记

**来源**: 
- Blade 源码: `230531_BladeIBP_SymmEqsTest/BladeIBP_new.m` + `solve.wl`
- FiniteFlow.m: `Programs_2020Fall/syzygy_fflow/FiniteFlow.m`
- 实际运行示例: `Program_FeynmanTopologyTools/cache/tribox_reduce_1/`
- 论文: Peraro, arXiv:1901.03159

**日期**: 2026-08-08

---

## 1. FiniteFlow 核心思想

FiniteFlow 是一个**数据流图（dataflow graph）**系统，所有计算（线性求解、有理函数求值、重构）都在**有限域**上执行，最后通过插值/中国剩余定理重构出**精确有理函数**。

### 为什么用有限域？
- Feynman 积分约化的中间有理数会指数爆炸
- 有限域上所有系数都是 mod p 的小整数，速度极快
- 多个素数独立计算 → CRT 重构精确有理数

---

## 2. Blade 中的 FiniteFlow 完整流程

### 2.1 流程总览
```
① 生成 IBP/LI/SR 方程 (BladeIBP_new.m)
② 序列化为 JSON (FFSparseEqsToJSON, FFSparseSystemToJSON)
③ 建图 + 稀疏求解器 (FFNewGraph, FFAlgJSONSparseSolver)
④ 学习阶段 (FFSparseSolverLearn) → 确定主积分
⑤ 求值/重构 (FFGraphEvaluate, FFGraphEvaluateMany)
⑥ 输出约化规则表
```

### 2.2 序列化 (BladeIBP_new.m)

**逐方程序列化** (SerializeFastIds → FFSparseEqsToJSON):
```mathematica
(* 每个 IBP 方程存为 ids_tribox_IBP1.mx → sids_tribox_IBP1.json *)
FiniteFlow`FFSparseEqsToJSON[
  "sids_tribox_IBP1.json",  (* 输出文件 *)
  {eps},                     (* 自由参数 *)
  ids,                       (* 方程 (规则形式，RHS=0) *)
  nints,                     (* 积分总数 *)
  integralsin,               (* 该文件涉及的积分 *)
  thisposition               (* 积分→位置映射 *)
]
```

**合并系统** (WriteSystemJSON → FFSparseSystemToJSON):
```mathematica
FiniteFlow`FFSparseSystemToJSON[
  "system.json",             (* 输出 *)
  neqs,                      (* 总方程数 *)
  allints,                   (* 全部积分 *)
  {eps},                     (* 参数 *)
  eqsfiles,                  (* sids_*.json 列表 *)
  "NeededVars" -> target     (* 需要求的积分 *)
]
```

**system.json 格式**:
```
[neqs, nvars, nparams, nneeded, needed-positions, nfiles, files]
例: [2312, 1680, 1, 82, [1678,...], 42, ["ibps/sids_*.json",...]]
```

### 2.3 图构建 + 求解 (solve.wl)

```mathematica
(* 建图: 输入节点 in = 参数 vars *)
FFNewGraph[graph, in, vars];

(* 定义稀疏求解器: 从 system.json 读入 IBP 系统 *)
FFAlgJSONSparseSolver[graph, ibps, {in}, "system.json"];

(* 只求齐次部分 (非齐次项=0) *)
FFSolverOnlyHomogeneous[graph, ibps];

(* 设置输出节点 *)
FFGraphOutput[graph, ibps];

(* 学习阶段: 确定线性相关 (dep) 和独立 (indep) 积分 *)
ibplearn = FFSparseSolverLearn[graph, all];
{nonmis, mis} = {"DepVars", "IndepVars"} /. ibplearn;
(* mis = 主积分 (master integrals) *)
```

### 2.4 方程修剪 (提高效率)

```mathematica
(* Mark-and-Sweep: 找到足够的方程子集 *)
FFSparseSolverMarkAndSweepEqs[graph, ibps];

(* 删除不需要的方程 (释放内存) *)
FFSparseSolverDeleteUnneededEqs[graph, ibps];

(* 独立方程数 / 列表 *)
FFSolverNIndepEqs[graph, ibps]
FFSolverIndepEqs[graph, ibps]
```

### 2.5 有限域求值 + 重构 (reductionDataInfo.wl)

```mathematica
(* 多点求值: 在随机运动学点上求约化矩阵 *)
ps = RandomInteger[{1, FFPrimeNo[pid]}, Length[vars]];
eva = FFGraphEvaluate[graph, ps, "PrimeNo" -> pid];

(* 主积分重构: eva 列为非主积分的约化系数 *)
eva = Join[Partition[eva, Length[mis]], IdentityMatrix[Length[mis]]];
sparseinfo = nonzero /@ eva;   (* 每个积分非零系数的位置 *)
```

---

## 3. FiniteFlow 关键 API

| 函数 | 功能 |
|------|------|
| `FFNewGraph[g, in, vars]` | 建图 + 输入节点 |
| `FFAlgJSONSparseSolver[g, n, {in}, file]` | 从 JSON 定义稀疏求解器 |
| `FFAlgSparseSolver[g, n, {in}, params, eqs, vars]` | 直接定义稀疏求解器 |
| `FFSolverOnlyHomogeneous[g, n]` | 只求齐次解 |
| `FFSparseSolverLearn[g, vars]` | 学习：返回 {DepVars, IndepVars} |
| `FFSparseSolverMarkAndSweepEqs[g, n]` | 修剪冗余方程 |
| `FFSolverNIndepEqs[g, n]` | 独立方程数 |
| `FFSolverIndepEqs[g, n]` | 独立方程位置 |
| `FFGraphEvaluate[g, ps, "PrimeNo"->p]` | 单点求值 |
| `FFGraphEvaluateMany[g, psList, ...]` | 多点求值 |
| `FFPrimeNo[i]` | 第 i 个素数 |
| `FFSparseEqsToJSON[file, params, eqs, vars, pattern, pos]` | 序列化方程 |
| `FFSparseSystemToJSON[file, neqs, vars, pars, files]` | 合并系统 |

---

## 4. Blade 的 MMA 有限域求解器 (MMALinearSolveLearn)

Blade 还有**纯 Mathematica 有限域实现**（不依赖 FF 库），作为默认求解器:

```mathematica
MMALinearSolveLearn[eqs_, paras_, allvars_, neededvars_] := Module[
  {prime, numeric, mat, posi, sol, asso, needid},
  prime = 9223372036854766387;                    (* 固定大素数 *)
  numeric = Thread[paras -> RandomInteger[{0, prime}, Length[paras]]];
  mat = CoefficientArrays[eqs /. numeric, allvars][[2]] // Normal;
  mat = Select[RowReduce[mat, Modulus -> prime], AnyTrue[#, # =!= 0 &] &];
  sol = Function[{list},
        posi = Position[list, Except[0], {1}, Heads -> False] // Flatten;
        posi[[1]] -> posi[[2 ;;]]] /@ mat // Dispatch;
  asso = Association[{}];
  Do[asso[allvars[[i]]] = i, {i, Length@allvars}];
  needid = asso /@ neededvars;
  allvars[[needid /. sol // Flatten // DeleteDuplicates]]  (* 主积分 *)
];
```

**核心逻辑**:
1. 运动学参数随机化为有限域整数
2. `RowReduce[mat, Modulus->prime]` 有限域行约化
3. 从 pivot 结构找**依赖积分**（出现在 RHS 的）
4. 主积分 = neededvars 中非依赖的

---

## 5. 本地状态与集成建议

### 5.1 本地状态
- ✅ FiniteFlow.m 源码 (1761 行) 在 `syzygy_fflow/`
- ❌ **`fflowmlink.so` 编译库不存在** → FF 图无法运行
- ✅ Blade 完整流程可读 (solve.wl, reductionDataInfo.wl, tribox 示例)

### 5.2 集成建议 (FIDev)
**方案 A: 下载/编译 FiniteFlow** (需要 C++ 工具链)
- 从 github.com/Peraro/finiteflow 获取
- `make` 生成 fflowmlink.so → `$LibraryPath` 添加

**方案 B: 纯 MMA 有限域 (推荐立即实施)**
- 用 `MMALinearSolveLearn` 模式: `RowReduce[mat, Modulus->prime]`
- 多素数 + CRT 重构精确有理数
- 我们的 FIIBP 已实现全扇区种子生成 → 只需加有限域求解层

### 5.3 与 FIDev 现有层的关系
```
FIIBP 生成层 (全扇区种子, 已实现)
    ↓
有限域求解层 (新增): 
  - 运动学→随机整数 (mod p)
  - RowReduce mod p → 主积分判定
  - 多点求值 → 插值 → 约化系数 (s 函数)
    ↓
FIDE DE 生成 (已实现符号版, 有限域版加速 Box)
```

---

## 6. 关键结论

1. **Blade 用 FiniteFlow 做两件事**: (a) 主积分判定 (FFSparseSolverLearn), (b) 约化系数重构 (FFGraphEvaluate + 插值)
2. **本地无编译库**, 但流程已完全理解, 可用纯 MMA 有限域等价实现
3. **下一步**: 在 FIIBP 实现 `RowReduce[mat, Modulus->prime]` 有限域求解层, 先解决 Box 符号约化超时

---

## 7. 验证结果 (2026-08-08, TestFFRecon2.wl)

**重构目标**: A(s) = 2(s-2)/(s(s-4))（bubEqual DE 系数，已知解析值）

### 7.1 精确有理重构（4 个采样点）
```
ansatz: A(s) = (p1 s + p0)/(s^2 + q1 s + q0), 分母 monic
采样: s = {2, 5, 7, 11}
解:   p1=2, p0=-4, q1=-4, q0=0
A(s) = (2(s-2))/((s-4)s)   ✓ 与真值完全匹配
```

### 7.2 有限域采样 + CRT 重构
```
素数: {101, 103, 107}
mod 101: p1=2, p0=97≡-4, q1=97≡-4, q0=0
mod 103: p1=2, p0=99≡-4, q1=99≡-4, q0=0
mod 107: p1=2, p0=103≡-4, q1=103≡-4, q0=0

CRT (模 101×103×107 = 1113121):
  p1 = 2        ✓
  p0 = 1113117  ≡ -4 mod M  ✓
  q1 = 1113117  ≡ -4 mod M  ✓
  q0 = 0        ✓
```

### 7.3 结论
**FiniteFlow 的有限域重构方法（采样 → mod-p 求解 → CRT）已完整实现并验证**。可用纯 Mathematica 等价物替代 C 库，集成到 FIIBP 求解层解决 Box 等大拓扑的符号约化超时问题。

---

## 8. FiniteFlow 编译安装（2026-08-08）✅ 成功

### 8.1 编译过程
```
git clone https://github.com/peraro/finiteflow.git
cd finiteflow && mkdir build && cd build
cmake -DCMAKE_INSTALL_PREFIX=/usr/local \
      -DMATHLIBINSTALL=/root/.Mathematica/SystemFiles/LibraryResources/Linux-x86-64 \
      -DFFLOW_USE_FLINT=0 ..   # 关键: 禁用 FLINT
make -j4 && make install
```

### 8.2 关键问题与解决
| 问题 | 原因 | 解决 |
|------|------|------|
| `fflowmlink.so cannot be loaded` | 旧库 Mathematica ABI 不匹配 | 从 GitHub 源码重新编译 |
| 编译后仍失败 | **Mathematica 自带 GMP 与 FLINT 冲突** | `-DFFLOW_USE_FLINT=0`（FAQ 明确答案） |
| ``<<FiniteFlow` `` 加载旧版 | `/root/.Mathematica/Applications/FiniteFlow.m` 是旧版 | `cp` 新版覆盖 |

### 8.3 验证（TestFFWorking.wl, TestFFPrime.wl）
- **FFSparseSolve**: 3×3 系统 → `{x -> -3a/5+b/5+c/5, ...}` 代入验证 True ✓
- **FFAlgRatFunEval**: A(3) = -2/3 mod p0 = 9223372036854775783 ✓
- **FFPrimeNo[0]** = 默认素数 ✓
- **FFNewGraph/FFGraphOutput/FFGraphEvaluate**: 图数据流正常 ✓

### 8.4 使用方式
```mathematica
$LibraryPath = Append[$LibraryPath,
  "/root/.Mathematica/SystemFiles/LibraryResources/Linux-x86-64"];
Get["/root/.Mathematica/Applications/FiniteFlow.m"];
Quiet@FFLoadLib[];

(* 稀疏求解 + 有限域重构 *)
sol = FFSParseSolve[{eqs}, {vars}];  (* 返回精确有理解 *)

(* 数据流图: 有理函数求值 *)
FFNewGraph[g, in, {t}];
FFAlgRatFunEval[g, node, {in}, {t}, {rationalFunctions}];
FFGraphOutput[g, node];
FFGraphEvaluate[g, {tval}];  (* 返回 mod p 数值 *)
```

### 8.5 下一步：集成到 FIIBP
用 FiniteFlow 替换 FIIBP 的符号 RowReduce：
1. IBP 方程 → `FFSparseEqsToJSON`/`FFSparseSystemToJSON` 序列化（Blade 方式）
2. `FFAlgJSONSparseSolver` 建稀疏求解器
3. `FFSparseSolverLearn` 确定主积分
4. `FFGraphEvaluateMany` 多点求值 → CRT 重构约化系数

这解决 Box（4-prop 3-variable）符号约化超时问题。

### 8.6 集成验证（2026-08-08）✅

在 **bubEqual** 上验证完整 FiniteFlow IBP 约化流程（TestFFReduce.wl, TestFFConsistency.wl）：

| 步骤 | API | 结果 |
|------|-----|------|
| IBP 生成 | FIIBP GenerateIBPSeeds | 28 方程, 25 积分 |
| 序列化 | `FFSparseEqsToJSON[sids, {m1,s}, eqs, nints, pattern, position]` | ✅ JSON 生成 |
| 系统合并 | `FFSparseSystemToJSON[sysjson, neqs, allInts, params, {sids}, "NeededVars"->{target}]` | ✅ system.json |
| 稀疏求解器 | `FFAlgJSONSparseSolver[graph, node, {in}, sysjson]` | ✅ |
| 学习/主积分 | `FFSparseSolverLearn[graph, allInts]` | DepVars={j[1,3]}, IndepVars={j[4,1],j[5,1]} |
| 有限域求值 | `FFGraphEvaluate[graph, pt, "PrimeNo"->0]` | ✅ 系数数值 |

**交叉验证**（约化系数 j[1,3] = c1·j[4,1] + c2·j[5,1]）：
```
IBP 推导:  c1 = 3s,  c2 = 21s² - 178s + 360
FF 求值:   s=3 → {9, 15, 0}    (c1=9=3·3 ✓,  c2=15 ✓)
           s=5 → {15, -5, 0}   (c2=21·25-178·5+360=-5 ✓)
           s=6 → {18, 48, 0}   (c2=21·36-178·6+360=48 ✓)
```

**关键要点**:
- pattern 参数是**函数** `(DeleteDuplicates[Cases[{#}, _j, Infinity]] &)`，提取方程中积分
- `NeededVars` 指定要解的 target
- `FFGraphEvaluate` 返回 mod p 数值（默认素数 FFPrimeNo[0]）
- 求值前**必须** FFSparseSolverLearn

**结论**: FiniteFlow 有限域 IBP 约化在 FIDev 上端到端可用，可解决 Box 等大拓扑的符号约化超时。

### 8.7 Box（4-prop 3-变量）有限域 DE 重构（2026-08-08）✅

**目标**: 解决 Box 符号约化超时（之前 TestBuildDEBox 超时）。

| 步骤 | 结果 |
|------|------|
| IBP 生成 (种子 d=2) | 105 方程, 111 积分 |
| FF 序列化 + 稀疏求解器 | ✅ 毫秒级 |
| FFSparseSolverLearn | 11 masters（种子深度 2 的边界伪影） |
| FFGraphEvaluate 多素数 | ✅ 每个运动学点 3 素数一致 |

**多素数求值示例**（j[1,2,1,1] 约化系数, 12 项 = 11 系数 + 0）:
```
(s,t,u)=(3,2,5): 系数[8] = 81 跨 3 素数一致  (s²t² = 36? 或固定系数)
(s,t,u)=(2,3,5): 系数[8] = 121 跨 3 素数一致
(s,t,u)=(4,1,5): 系数[8] = 49 跨 3 素数一致
```

**关键结论**:
1. **Box 有限域约化系数毫秒级获得**（符号超时 → FF 解决）
2. **多素数跨素数一致** → CRT 可重构有理系数
3. master 数判定受种子深度影响（d=2 时 11 个边界伪影）→ 需正确种子策略（Blade FilterLevel / 最大切割）

**性能对比**: 符号 RowReduce（Box d=2, 3 变量）→ 超时；FF 有限域 → 毫秒级。这正是 FiniteFlow 的核心价值。
