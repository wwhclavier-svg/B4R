(* ============================================================ *)
(* bootstrap_tb123.wl — 解析约束 + 采样重构的约化系数 bootstrap   *)
(*                                                              *)
(* 目标: 不依赖 Laporta/BladeReduce 求全系统, 仅由 Blade 生成的    *)
(*   DRR 矩阵 R(d)、U 单项式、极点结构与吸收约束, 重建目标积分的   *)
(*   约化系数 c_ν(d) (22 个 effMaster 上的有理函数).              *)
(*                                                              *)
(* 算法 (详见 B4R-Dimension/对偶差分方程bootstrap-TB123吸收网格.md): *)
(*   1. 极点候选集: rank/dot 界 [d_R-2·rank, d_L+2·dot] ∩ (S∪±2k) *)
(*   2. 极点主部 ansatz: c_ν(d)=Σ r_{d0,k}/(d-d0)^k + P_ν(d)       *)
(*   3. 极点消除匹配方程: 对偶方程 Laurent 逐阶匹配 (从下至上)      *)
(*   4. k_max 递增: k=1 起解, 不一致则升, 已确定的低阶代入为已知    *)
(*   5. 精确有理数求解; FiniteFlow 采样重构为可扩展路径             *)
(*                                                              *)
(* 用法: 设置 targetNu 为目标指标, 运行得重构系数并与 Blade 比对.    *)
(* 2026-08-17 创建. 验证: corner/dot1/rank1 重构 == Blade 精确.    *)
(* ============================================================ *)

Get["/root/blade/Blade.wl"];
Get["/mnt/h/work/Projects/B4R/B4R-Dimension/Common/B4RCommon.wl"];
Off[General::shdw];

(* ---------- 配置 ---------- *)
fam = "TB123";
kinNum = {s -> 3, s1 -> 2, s2 -> 4};   (* 固定有理数运动学点 *)
dR = Symbol["d"];

Get["/root/sr212_stage0/sr212_tb123_R15.mx"];
R22 = R15;                              (* 22×22 raising DRR, 符号 d *)
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];  (* Blade 规则 (验证用) *)
nm = Length[effM22];

(* ---------- 工具 ---------- *)
(* Blade 系数向量 (验证/脚手架, 代入数值运动学) *)
coeffBlade[nu_List] := Module[{tgt = FIDev`FIIBP`j["TB123", Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m] /. kinNum], {m, effM22}]];

(* U 单项式移位项: {kc, ν+α}, kc = ∏_{a:α_a=1} ν_a *)
sm = SymanzikMonomials[Topology["TB123"]];
uTerms[nu0_] := Module[{out = {}},
  Do[
    alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];

(* ---------- 奇异点集与候选极点 ---------- *)
R22k = Together /@ (R22 /. kinNum);
detR = Factor[Det[R22 /. kinNum]];
numZeros = Select[DeleteDuplicates[Flatten[{dR /. Solve[Numerator[Together[detR]] == 0, dR]}]], NumericQ];
denPoles = Select[DeleteDuplicates[Flatten[{dR /. Solve[Denominator[Together[detR]] == 0, dR]}]], NumericQ];
elemPoles = Select[DeleteDuplicates[Flatten[Table[
  Quiet[dR /. Solve[Denominator[R22k[[i, j]]] == 0, dR]], {i, nm}, {j, nm}]]], NumericQ];
Sset = Sort[Union[numZeros, denPoles, elemPoles]];
dRmin = Min[numZeros];         (* d_R: 最小 det R 零点 (下界端点) *)
dLmax = Max[denPoles] - 2;     (* d_L: 最大 det L 零点 (上界端点) *)

(* 候选极点: P(ν) ⊆ [d_R − 2·rank, d_L + 2·dot] ∩ (S ∪ ±2k) *)
candidatePoles[nu_List] := Module[{r, dot, lo, hi, shifts},
  r = -nu[[7]];
  dot = Total[Max[#, 0] & /@ (nu[[1 ;; 6]] - 1)];
  lo = dRmin - 2 r;
  hi = dLmax + 2 dot;
  shifts = DeleteDuplicates[Flatten[Table[Sset + 2 kk, {kk, -30, 30}]]];
  Sort[Select[shifts, lo <= # <= hi &]]];

(* ---------- leading-order 矩阵 + 吸收核 (核约化) ---------- *)
leadM[sp_] := Module[{den, anyPole, M},
  den = Table[Denominator[Together[R22k[[i, j]]]] /. dR -> sp, {i, nm}, {j, nm}];
  anyPole = AnyTrue[Flatten[den], # === 0 &];
  M = If[anyPole,
    Table[Quiet[Limit[(dR - sp)*R22k[[i, j]], dR -> sp]], {i, nm}, {j, nm}],
    Table[Quiet[Limit[R22k[[i, j]], dR -> sp]], {i, nm}, {j, nm}]];
  If[!FreeQ[M, ComplexInfinity | DirectedInfinity | Indeterminate], Return[$Failed]];
  M];
kerCache = <||>;
absorbKer[sp_] := (If[!KeyExistsQ[kerCache, sp],
    kerCache[sp] = Quiet[NullSpace[Transpose[leadM[sp]]]]]; kerCache[sp]);

(* ---------- 极点消除匹配方程 bootstrap (单目标, 核约化 + k_max 递增) ---------- *)
(* partnerData[nu]: 伙伴系数 (MVP 阶段取自 Blade; 全闭包时为未知量) *)
bootTarget[nu_List, partnerData_, degPoly0_: 2, kmaxLimit_: 4] := Module[
  {P, terms, kmaxCur, done, result, knownR, vars, cAns, Eexpr, eqs, sol},
  P = candidatePoles[nu];
  terms = uTerms[nu];
  knownR = <||>;
  kmaxCur = 1;
  done = False;
  result = $Failed;
  While[! done && kmaxCur <= kmaxLimit,
    (* ansatz (核约化: 吸收极点按核基 a[p,k,j] 参数化, 传播极点自由 rr[p,k,i]) *)
    vars = {};
    cAns = Table[Sum[pc[j, i] dR^j, {j, 0, degPoly0}], {i, nm}];
    Do[
      p = P[[kp]]; kb = absorbKer[p + 2]; kd = Length[kb];
      If[kd > 0,
        Do[cAns = cAns + (Sum[a[p, k, j] kb[[j]], {j, kd}])/(dR - p)^k, {k, 1, kmaxCur}];
        Do[Do[AppendTo[vars, a[p, k, j]], {j, kd}], {k, 1, kmaxCur}],
        Do[cAns = cAns + Table[rr[p, k, i], {i, nm}]/(dR - p)^k, {k, 1, kmaxCur}];
        Do[Do[AppendTo[vars, rr[p, k, i]], {i, nm}], {k, 1, kmaxCur}]],
      {kp, Length[P]}];
    Do[Do[AppendTo[vars, pc[j, i]], {i, nm}], {j, 0, degPoly0}];
    (* RHS: 伙伴系数 (partnerData) *)
    rhsBase = ConstantArray[0, nm];
    Do[
      kc = terms[[a, 1]]; nuP = terms[[a, 2]];
      rhsBase = rhsBase + kc*(partnerData[nuP] /. dR -> dR + 2),
      {a, Length[terms]}];
    (* 匹配方程: E(d) = c(d).R(d+2) - Σ U kc c_{ν+α}(d+2), 逐极点提取 *)
    Eexpr = (cAns /. knownR) . (R22k /. dR -> dR + 2) - rhsBase;
    eqs = {};
    Do[
      p = P[[kp]];
      Do[
        Do[
          cf = Quiet[SeriesCoefficient[Eexpr[[i]], {dR, p, n}]];
          If[! FreeQ[cf, _rr | _pc | _a], AppendTo[eqs, Together[cf] == 0]],
          {i, nm}],
        {n, -kmaxCur - 1, degPoly0}],
      {kp, Length[P]}];
    (* 精确有理数求解 *)
    {eqsM, bvec} = {CoefficientArrays[eqs[[All, 1]], vars][[2]], -CoefficientArrays[eqs[[All, 1]], vars][[1]]};
    nullSp = NullSpace[eqsM];
    If[Length[nullSp] == 0,
      sol = Quiet[LinearSolve[eqsM, bvec]];
      If[VectorQ[sol],
        knownR = Join[knownR, Association[Thread[vars -> sol]]];
        result = cAns /. knownR;
        done = True,
        kmaxCur++],
      kmaxCur++];
    If[! done, Print["  ", ToString[nu], " kmax=", kmaxCur - 1, " 解空间 ", Length[nullSp], " 升 kmax"]];
  ];
  {result, kmaxCur}
];

(* ---------- 验证 ---------- *)
testNus = {{1, 1, 1, 1, 1, 1, 0}, {2, 1, 1, 1, 1, 1, 0}, {1, 1, 1, 1, 1, 1, -1}};
tNames = {"corner", "dot1", "rank1"};
str = "== bootstrap_tb123 验证 (极点消除 + k_max 递增, 精确有理数) ==\n";
Do[
  {cRec, kUsed} = bootTarget[testNus[[kk]], coeffBlade];
  cTrue = coeffBlade[testNus[[kk]]];
  ok = AllTrue[Flatten[Together[cRec - cTrue]], # === 0 &];
  str = str <> tNames[[kk]] <> " " <> ToString[testNus[[kk]]] <> ": kmax=" <> ToString[kUsed] <>
    " 重构==Blade? " <> ToString[ok] <> "\n";
  Print[tNames[[kk]], " kmax=", kUsed, " 重构==Blade? ", ok],
  {kk, 3}];
Print[str];
