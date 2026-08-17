(* ============================================================ *)
(* bootstrap_clean_tb123.wl — 干净自举 (直接用 FIDev 的 DRR)       *)
(*                                                              *)
(* 输入: 主积分集 {J_νi} (effM22) + 目标指标集;                   *)
(*   R(d) / L(d) 由 FIDev DimensionalRecurrence 内联生成;        *)
(*   边界 c_{νi,i}(d) = e_i 内置; 极点结构/吸收核从 R(d) 推导.    *)
(*   伙伴数值来自 numBackend (方案 (a): 固定 d 数值约化, 可替换).  *)
(*                                                              *)
(* 2026-08-17 创建. 基于 bootstrap_numeric_tb123.wl 的成功验证    *)
(*   (corner/dot1/rank1 重构 == Blade 精确), R/L 生成内联化.      *)
(* ============================================================ *)
Get["/root/blade/Blade.wl"];
Get["/mnt/h/work/Projects/B4R/B4R-Dimension/Common/B4RCommon.wl"];
Off[General::shdw];

(* ---------- 配置 ---------- *)
fam = "TB123";
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
dR = Symbol["d"];

(* ---------- 1. 主积分集合 (输入) ---------- *)
effCache = "/root/sr212_stage0/sr212_tb123_effM22.mx";
If[FileExistsQ[effCache],
  Get[effCache],
  Print["ERROR: 缺少主积分集 ", effCache, " (输入要求)"];
  Quit[]];
nm = Length[effM22];
masters = effM22;
seeds = Rest /@ (List @@ # & /@ masters);
Print["主积分集: ", nm, " 个 (effM22)"];

(* ---------- 2. R(d): FIDev DimensionalRecurrence (Raising) ---------- *)
(* 缓存优先; 无缓存则内联生成 (Blade DRR, 数分钟) *)
RCache = "/root/sr212_stage0/sr212_tb123_R22_fidev.mx";
If[FileExistsQ[RCache],
  Get[RCache],  (* 副作用恢复 R22 *)
  Print["生成 raising DRR (FIDev)..."];
  t0 = AbsoluteTime[];
  drR = TimeConstrained[DimensionalRecurrence[Topology[fam], fam, masters, seeds,
    Direction -> "Raising", Method -> "Blade"], 5400, $Aborted];
  If[drR === $Aborted || !AssociationQ[drR] || !KeyExistsQ[drR, "CMatrix"],
    Print["RAISING FAILED"]; Quit[]];
  R22 = drR["CMatrix"] /. {FIDev`FIDRR`Private`d :> dR, d :> dR};
  Print["  R(d) ", Dimensions[R22], " (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
  DumpSave[RCache, R22]];

(* ---------- 3. L(d): FIDev DimensionalRecurrence (Lowering) ---------- *)
LCache = "/root/sr212_stage0/sr212_tb123_L22_fidev.mx";
If[FileExistsQ[LCache],
  Get[LCache],  (* 副作用恢复 L22 *)
  Print["生成 lowering DRR (FIDev)..."];
  t0 = AbsoluteTime[];
  drL = TimeConstrained[DimensionalRecurrence[Topology[fam], fam, masters, seeds,
    Direction -> "Lowering", Method -> "Blade"], 5400, $Aborted];
  If[drL === $Aborted || !AssociationQ[drL] || !KeyExistsQ[drL, "CMatrix"],
    Print["LOWERING FAILED"]; Quit[]];
  L22 = drL["CMatrix"] /. {FIDev`FIDRR`Private`d :> dR, d :> dR};
  Print["  L(d) ", Dimensions[L22], " (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
  DumpSave[LCache, L22]];

(* ---------- 4. 对偶方程结构 ---------- *)
sm = SymanzikMonomials[Topology[fam]];
uTerms[nu0_] := Module[{out = {}},
  Do[
    alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];
R22k = Together /@ (R22 /. kinNum);

(* ---------- 5. 数值后端 numBackend[nu, d0] (方案 (a): 固定 d 数值, 可替换) ---------- *)
(* MVP: 由 blade 规则 22x 固定 d 求值. 可替换为固定 d 的数值 IBP/BladeReduce. *)
rulesCache = "/root/sr212_stage0/sr212_tb123_rules22x.mx";
If[!FileExistsQ[rulesCache],
  Print["WARNING: 缺 ", rulesCache, " — numBackend 将无法提供伙伴数值 (半自举受限)"],
  Get[rulesCache]];
rulesSym[nu_List] := Module[{tgt = FIDev`FIIBP`j[fam, Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m]], {m, effM22}]];
numBackend[nu_List, d0_] := Module[{c = rulesSym[nu]},
  If[!VectorQ[c] || MemberQ[c, $Missing], Return[$Missing[nu]]];
  c /. kinNum /. dR -> d0];
coeffTrue[nu_List] := Module[{tgt = FIDev`FIIBP`j[fam, Sequence @@ nu]},
  Table[Together[Coefficient[rulesB[tgt], m] /. kinNum], {m, effM22}]];

(* ---------- 6. 奇异点集与候选极点 (从 R(d) 推导) ---------- *)
detR = Factor[Det[R22 /. kinNum]];
numZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Numerator[Together[detR]] == 0, dR]}]], NumericQ];
denZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Denominator[Together[detR]] == 0, dR]}]], NumericQ];
elemP = Select[DeleteDuplicates[Flatten[Table[
  Quiet[dR /. Solve[Denominator[R22k[[i, j]]] == 0, dR]], {i, nm}, {j, nm}]]], NumericQ];
Sset = Sort[Union[numZ, denZ, elemP]];
dRmin = Min[numZ]; dLmax = Max[denZ] - 2;
Print["奇异点 S = ", Sset];
candPoles[nu_] := Module[{r, dot, lo, hi, sh},
  r = -nu[[7]]; dot = Total[Max[#, 0] & /@ (nu[[1 ;; 6]] - 1)];
  lo = dRmin - 2 r; hi = dLmax + 2 dot;
  sh = DeleteDuplicates[Flatten[Table[Sset + 2 kk, {kk, -25, 25}]]];
  Sort[Select[sh, lo <= # <= hi &]]];

(* ---------- 7. 吸收核 (极点主部约束, 从 R(d) 推导) ---------- *)
leadM[sp_] := Module[{den, anyPole, M},
  den = Table[Denominator[Together[R22k[[i, j]]]] /. dR -> sp, {i, nm}, {j, nm}];
  anyPole = AnyTrue[Flatten[den], # === 0 &];
  M = If[anyPole, Table[Quiet[Limit[(dR - sp)*R22k[[i, j]], dR -> sp]], {i, nm}, {j, nm}],
    Table[Quiet[Limit[R22k[[i, j]], dR -> sp]], {i, nm}, {j, nm}]];
  If[!FreeQ[M, ComplexInfinity | DirectedInfinity | Indeterminate], Return[$Failed]];
  M];
kerCache = <||>;
absorbKer[sp_] := (If[!KeyExistsQ[kerCache, sp],
  kerCache[sp] = Quiet[NullSpace[Transpose[leadM[sp]]]]]; kerCache[sp]);

(* ---------- 8. 采样重构 (极点 ansatz + 固定 d 数值伙伴) ---------- *)
bootNumeric[nu_, degPoly0_: 2, kmax0_: 2, nSamp0_: 60] := Module[
  {P, terms, vars, cAns, sampPts, eqs, sol, kb, nv, nullSp, cRec, ok},
  P = candPoles[nu];
  terms = uTerms[nu];
  vars = {};
  cAns = Table[Sum[pc[j, i] dR^j, {j, 0, degPoly0}], {i, nm}];
  Do[
    p = P[[kp]]; kb = absorbKer[p + 2]; kd = Length[kb];
    If[kd > 0,
      Do[cAns = cAns + (Sum[a[p, k, j] kb[[j]], {j, kd}])/(dR - p)^k, {k, 1, kmax0}];
      Do[Do[AppendTo[vars, a[p, k, j]], {j, kd}], {k, 1, kmax0}],
      Do[cAns = cAns + Table[rr[p, k, i], {i, nm}]/(dR - p)^k, {k, 1, kmax0}];
      Do[Do[AppendTo[vars, rr[p, k, i]], {i, nm}], {k, 1, kmax0}]],
    {kp, Length[P]}];
  Do[Do[AppendTo[vars, pc[j, i]], {i, nm}], {j, 0, degPoly0}];
  nv = Length[vars];
  (* 采样点: 避开极点与移位极点, 以及伙伴积分的候选极点 (见 README 踩坑记录) *)
  allP = DeleteDuplicates[Join[P, P - 2, P + 2,
    Union @@ (candPoles /@ (terms[[All, 2]])), {2, 4}]];
  sampPts = {};
  cand = 11/3;
  While[Length[sampPts] < nSamp0, cand += 2/3;
    If[FreeQ[allP, cand], AppendTo[sampPts, cand]]; If[cand > 80, Break[]]];
  (* 对偶方程: c_ν(d-2)·R(d) = Σ U_α kc c_{ν+α}(d), 采样 *)
  eqs = {};
  Do[
    sd = sampPts[[si]];
    lhs = (cAns /. dR -> sd - 2) . (R22k /. dR -> sd);
    rhs = ConstantArray[0, nm];
    Do[
      kc = terms[[a, 1]]; nuP = terms[[a, 2]];
      cb = numBackend[nuP, sd];
      If[!MemberQ[cb, $Missing] && VectorQ[cb] &&
        FreeQ[cb, ComplexInfinity | DirectedInfinity | Indeterminate],
        rhs = rhs + kc*cb],
      {a, Length[terms]}];
    lv = lhs; rv = rhs;
    Do[AppendTo[eqs, Together[lv[[i]] - rv[[i]]] == 0], {i, nm}],
    {si, Length[sampPts]}];
  {eqsM, bvec} = {CoefficientArrays[eqs[[All, 1]], vars][[2]], -CoefficientArrays[eqs[[All, 1]], vars][[1]]};
  nullSp = NullSpace[eqsM];
  Print["  ", ToString[nu], " 未知量 ", nv, " 方程 ", Length[eqs], " 解空间 ", Length[nullSp]];
  If[Length[nullSp] == 0,
    sol = Quiet[LinearSolve[eqsM, bvec]];
    If[VectorQ[sol],
      cRec = cAns /. Association[Thread[vars -> sol]];
      ok = AllTrue[Flatten[Together[cRec - coeffTrue[nu]]], # === 0 &];
      Print["  重构 == Blade ? ", ok],
      Print["  LinearSolve 无解 (不一致)"]],
    Print["  欠定 (需要更多采样点或更高 kmax)"]];
  nv];

(* ---------- 9. 验证 ---------- *)
testNus = {{1, 1, 1, 1, 1, 1, 0}, {2, 1, 1, 1, 1, 1, 0}, {1, 1, 1, 1, 1, 1, -1}};
tNames = {"corner", "dot1", "rank1"};
Do[Print["=== ", tNames[[kk]]]; bootNumeric[testNus[[kk]]], {kk, 3}];
Print["done"];
