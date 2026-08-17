(* bootstrap_numeric_tb123.wl - 干净数值版 bootstrap *)
(* 输入: masters + R(d) + L(d) + 目标; 边界 c=e_i 内置; 伙伴数据来自 numBackend (可替换) *)
(* 关键: 重构只认"固定 d 的数值", 不认 Blade 符号表达式 *)
Get["/root/blade/Blade.wl"];
Get["/mnt/h/work/Projects/B4R/B4R-Dimension/Common/B4RCommon.wl"];
Off[General::shdw];
fam = "TB123";
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
dR = Symbol["d"];
Get["/root/sr212_stage0/sr212_tb123_R15.mx"];
R22 = R15;
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];  (* 仅作可替换数值后端 + 验证 *)
nm = Length[effM22];

(* ===== 可替换数值后端 ===== *)
(* numBackend[nu, d0]: 目标 ν 在固定 d=d0 的约化系数数值向量.
   MVP 实现: 由 rules22x 数值化代入. 可替换为固定 d 的数值 IBP/DRR 递推. *)
rulesSym[nu_List] := Module[{tgt = FIDev`FIIBP`j["TB123", Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m]], {m, effM22}]];
numBackend[nu_List, d0_] := Module[{c = rulesSym[nu]},
  If[!VectorQ[c] || MemberQ[c, $Missing], Return[$Missing[nu]]];
  c /. kinNum /. dR -> d0];
(* 验证用真值 (符号) *)
coeffTrue[nu_List] := Table[Together[Coefficient[rulesB[FIDev`FIIBP`j["TB123", Sequence @@ nu]], m] /. kinNum], {m, effM22}];

sm = SymanzikMonomials[Topology["TB123"]];
uTerms[nu0_] := Module[{out = {}},
  Do[alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];
R22k = Together /@ (R22 /. kinNum);

(* 奇异点集 + 候选极点 (rank/dot 界) *)
detR = Factor[Det[R22 /. kinNum]];
numZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Numerator[Together[detR]] == 0, dR]}]], NumericQ];
denZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Denominator[Together[detR]] == 0, dR]}]], NumericQ];
elemP = Select[DeleteDuplicates[Flatten[Table[
  Quiet[dR /. Solve[Denominator[R22k[[i, j]]] == 0, dR]], {i, nm}, {j, nm}]]], NumericQ];
Sset = Sort[Union[numZ, denZ, elemP]];
dRmin = Min[numZ]; dLmax = Max[denZ] - 2;
candPoles[nu_] := Module[{r, dot, lo, hi, sh},
  r = -nu[[7]]; dot = Total[Max[#, 0] & /@ (nu[[1 ;; 6]] - 1)];
  lo = dRmin - 2 r; hi = dLmax + 2 dot;
  sh = DeleteDuplicates[Flatten[Table[Sset + 2 kk, {kk, -25, 25}]]];
  Sort[Select[sh, lo <= # <= hi &]]];

(* leading-order 矩阵 + 吸收核 *)
leadM[sp_] := Module[{den, anyPole, M},
  den = Table[Denominator[Together[R22k[[i, j]]]] /. dR -> sp, {i, nm}, {j, nm}];
  anyPole = AnyTrue[Flatten[den], # === 0 &];
  M = If[anyPole, Table[Quiet[Limit[(dR - sp)*R22k[[i, j]], dR -> sp]], {i, nm}, {j, nm}],
    Table[Quiet[Limit[R22k[[i, j]], dR -> sp]], {i, nm}, {j, nm}]];
  If[!FreeQ[M, ComplexInfinity | DirectedInfinity | Indeterminate], Return[$Failed]];
  M];
kerCache = <||>;
absorbKer[sp_] := (If[!KeyExistsQ[kerCache, sp], kerCache[sp] = Quiet[NullSpace[Transpose[leadM[sp]]]]]; kerCache[sp]);

(* 数值 bootstrap: 极点 ansatz + 核约化 + generic d 采样 (伙伴用 numBackend 数值) *)
bootNumeric[nu_, degPoly0_: 2, kmax0_: 2] := Module[
  {P, terms, vars, cAns, sampPts, eqs, sol, kb},
  P = candPoles[nu];
  terms = uTerms[nu];
  (* ansatz (核约化) *)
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
  (* 采样点: 避开 R 极点 Sset、cAns 极点 P、cAns 移位极点 P+2,
    以及所有伙伴积分的候选极点 partPoles (rhs 逐项数值化必须有限!) *)
  partPoles = DeleteDuplicates[Flatten[candPoles[#] & /@ terms[[All, 2]]]];
  allP = DeleteDuplicates[Join[Sset, P, P - 2, P + 2, partPoles, partPoles - 2, partPoles + 2, {2, 4}]];
  sampPts = {};
  cand = 11/3;
  While[Length[sampPts] < 60, cand += 2/3;
    If[FreeQ[allP, cand], AppendTo[sampPts, cand]]; If[cand > 80, Break[]]];
  (* 方程: c_ν(d-2)·R(d) = Σ U_α kc c_{ν+α}(d), 采样 *)
  (* 注意: 采样循环迭代变量禁止用 s (与运动学符号 s 冲突, 会篡改 kinNum 规则!) *)
  eqs = {};
  nSkip = 0;
  Do[
    sd = sampPts[[si]];
    lhs = (cAns /. dR -> sd - 2) . (R22k /. dR -> sd);
    (* 数值后端逐项求值; 任一伙伴奇异则跳过该采样点 (极点未避开时的最后防线) *)
    cbAll = Table[numBackend[terms[[a, 2]], sd], {a, Length[terms]}];
    If[! AllTrue[cbAll, VectorQ[#] && ! MemberQ[#, $Missing] && FreeQ[#, ComplexInfinity | DirectedInfinity | Indeterminate] &],
      nSkip++; Continue[]];
    rhs = ConstantArray[0, nm];
    Do[rhs = rhs + terms[[a, 1]]*cbAll[[a]], {a, Length[terms]}];
    lv = lhs; rv = rhs;
    Do[AppendTo[eqs, Together[lv[[i]] - rv[[i]]] == 0], {i, nm}],
    {si, Length[sampPts]}];
  If[nSkip > 0, Print["  跳过奇异采样点 ", nSkip, " 个"]];
  (* 精确有理求解 *)
  {eqsM, bvec} = {CoefficientArrays[eqs[[All, 1]], vars][[2]], -CoefficientArrays[eqs[[All, 1]], vars][[1]]};
  nullSp = NullSpace[eqsM];
  Print["  ", ToString[nu], " 未知量 ", nv, " 方程 ", Length[eqs], " 解空间 ", Length[nullSp]];
  If[Length[nullSp] == 0,
    sol = Quiet[LinearSolve[eqsM, bvec]];
    If[VectorQ[sol],
      cRec = cAns /. Association[Thread[vars -> sol]];
      ok = AllTrue[Flatten[Together[cRec - coeffTrue[nu]]], # === 0 &];
      Print["  重构 == Blade ? ", ok],
      Print["  LinearSolve 无解 (不一致)"]]];
  nv];

testNus = {{1, 1, 1, 1, 1, 1, 0}, {2, 1, 1, 1, 1, 1, 0}, {1, 1, 1, 1, 1, 1, -1}};
tNames = {"corner", "dot1", "rank1"};
Do[Print["=== ", tNames[[kk]]]; bootNumeric[testNus[[kk]]], {kk, 3}];
