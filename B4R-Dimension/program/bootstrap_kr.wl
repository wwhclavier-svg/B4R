(* bootstrap_kr.wl - 核约化版 bootstrap: 残量按吸收核 ker[leadM(sp)]^T 基参数化 *)
Get["/root/blade/Blade.wl"];
Get["/mnt/h/work/Projects/B4R/B4R-Dimension/Common/B4RCommon.wl"];
Off[General::shdw];
fam = "TB123";
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
dR = Symbol["d"];
Get["/root/sr212_stage0/sr212_tb123_R15.mx"];
R22 = R15;
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];
nm = Length[effM22];

coeffB[nu_List] := Module[{tgt = FIDev`FIIBP`j["TB123", Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m] /. kinNum], {m, effM22}]];
sm = SymanzikMonomials[Topology["TB123"]];
uTerms[nu0_] := Module[{out = {}},
  Do[alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];
R22k = Together /@ (R22 /. kinNum);

(* 奇异点集 + 候选极点 *)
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

(* leading-order 矩阵 + 吸收核 ker[leadM(sp)]^T *)
leadM[sp_] := Module[{den, anyPole, M},
  den = Table[Denominator[Together[R22k[[i, j]]]] /. dR -> sp, {i, nm}, {j, nm}];
  anyPole = AnyTrue[Flatten[den], # === 0 &];
  M = If[anyPole,
    Table[Quiet[Limit[(dR - sp)*R22k[[i, j]], dR -> sp]], {i, nm}, {j, nm}],
    Table[Quiet[Limit[R22k[[i, j]], dR -> sp]], {i, nm}, {j, nm}]];
  If[!FreeQ[M, ComplexInfinity | DirectedInfinity | Indeterminate], Return[$Failed]];
  M];
kerOf = <||>;   (* sp -> ker[leadM]^T 基 *)
getKer[sp_] := (If[!KeyExistsQ[kerOf, sp],
    kerOf[sp] = Quiet[NullSpace[Transpose[leadM[sp]]]]]; kerOf[sp]);

(* 核约化 bootstrap: 残量按核基参数化 *)
bootTargetKR[nu_, degPoly0_: 2] := Module[{P, terms, rhsBase, vars, cAns, Eexpr, eqs, sol, kbCache},
  P = candPoles[nu];
  terms = uTerms[nu];
  rhsBase = ConstantArray[0, nm];
  Do[kc = terms[[a, 1]]; nuP = terms[[a, 2]];
    rhsBase = rhsBase + kc*(coeffB[nuP] /. dR -> dR + 2), {a, Length[terms]}];
  (* 未知量: 吸收极点 → 核系数 a[p,k,j]; 传播极点 → 自由 22 维 r[p,k,i]; 多项式 pc *)
  vars = {};
  cAns = Table[Sum[pc[j, i] dR^j, {j, 0, degPoly0}], {i, nm}];
  poleKerDim = {};
  Do[
    p = P[[kp]];
    sp = p + 2;
    kb = getKer[sp];   (* ker[leadM(sp)]^T *)
    kd = Length[kb];
    AppendTo[poleKerDim, {p, kd}];
    If[kd > 0,
      (* 吸收极点: 核系数参数化 *)
      Do[
        cAns = cAns + (Sum[a[p, k, j] kb[[j]], {j, kd}])/(dR - p)^k,
        {k, 1, 2}];
      Do[Do[AppendTo[vars, a[p, k, j]], {j, kd}], {k, 1, 2}],
      (* 传播极点: 自由 22 维 *)
      Do[
        cAns = cAns + Table[r[p, k, i], {i, nm}]/(dR - p)^k,
        {k, 1, 2}];
      Do[Do[AppendTo[vars, r[p, k, i]], {i, nm}], {k, 1, 2}]],
    {kp, Length[P]}];
  Do[Do[AppendTo[vars, pc[j, i]], {i, nm}], {j, 0, degPoly0}];
  nv = Length[vars];
  nvFull = 2*Length[P]*nm + (degPoly0 + 1)*nm;
  Print["=== ", ToString[nu], " 候选极点: ", P];
  Print["  核约化: 未知量 ", nv, "  (未约化 ", nvFull, ", 减 ", Round[100 (1 - nv/nvFull)], "%)"];
  Print["  各极点核维: ", poleKerDim];
  (* 匹配方程 *)
  Eexpr = cAns . (R22k /. dR -> dR + 2) - rhsBase;
  eqs = {};
  Do[
    p = P[[kp]];
    Do[
      Do[
        cf = Quiet[SeriesCoefficient[Eexpr[[i]], {dR, p, n}]];
        If[!FreeQ[cf, _a | _r | _pc], AppendTo[eqs, Together[cf] == 0]],
        {i, nm}],
      {n, -3, degPoly0}],
    {kp, Length[P]}];
  {eqsM, bvec} = {CoefficientArrays[eqs[[All, 1]], vars][[2]], -CoefficientArrays[eqs[[All, 1]], vars][[1]]};
  nullSp = NullSpace[eqsM];
  Print["  方程 ", Length[eqs], "  解空间 ", Length[nullSp]];
  If[Length[nullSp] == 0,
    sol = Quiet[LinearSolve[eqsM, bvec]];
    If[VectorQ[sol],
      cTrue = coeffB[nu];
      cRec = cAns /. Association[Thread[vars -> sol]];
      ok = AllTrue[Flatten[Together[cRec - cTrue]], # === 0 &];
      Print["  重构 == Blade ? ", ok]]];
  nv];

testNus = {{1, 1, 1, 1, 1, 1, 0}, {1, 1, 1, 1, 1, 1, -1}};
Do[bootTargetKR[testNus[[kk]]], {kk, 2}];
