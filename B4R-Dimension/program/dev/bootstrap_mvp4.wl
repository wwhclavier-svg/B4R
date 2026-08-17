(* bootstrap_mvp4.wl - MVP: 逐极点 SeriesCoefficient 提取 + k_max 递增 (corner/dot1/rank1) *)
(* E(d) = c_nu(d).R(d+2) - Σ U_α kc c_{partner}(d+2) ≡ 0; 在每候选极点逐阶提取 Laurent 系数 *)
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
  Do[
    alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];

R22k = Together /@ (R22 /. kinNum);
detR = Factor[Det[R22 /. kinNum]];
numZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Numerator[Together[detR]] == 0, dR]}]], NumericQ];
denZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Denominator[Together[detR]] == 0, dR]}]], NumericQ];
elemPoles = Select[DeleteDuplicates[Flatten[Table[
  Quiet[dR /. Solve[Denominator[R22k[[i, j]]] == 0, dR]], {i, nm}, {j, nm}]]], NumericQ];
Sset = Sort[Union[numZ, denZ, elemPoles]];
dRmin = Min[numZ]; dLmax = Max[denZ] - 2;
candPoles[nu_] := Module[{r, dot, lo, hi, shifts},
  r = -nu[[7]]; dot = Total[Max[#, 0] & /@ (nu[[1 ;; 6]] - 1)];
  lo = dRmin - 2 r; hi = dLmax + 2 dot;
  shifts = DeleteDuplicates[Flatten[Table[Sset + 2 kk, {kk, -25, 25}]]];
  Sort[Select[shifts, lo <= # <= hi &]]];

(* 单目标 bootstrap: k_max 递增 *)
bootTarget[nu_, name_] := Module[{P, terms, rhs, miss, kmaxCur, degPoly, sol, done},
  P = candPoles[nu];
  Print["=== ", name, " ", ToString[nu], " 候选极点: ", P];
  terms = uTerms[nu];
  rhsBase = ConstantArray[0, nm]; miss = 0;
  Do[
    kc = terms[[a, 1]]; nuP = terms[[a, 2]];
    cb = coeffB[nuP];
    If[MemberQ[cb, $Missing], miss++; Continue[]];
    rhsBase = rhsBase + kc*(cb /. dR -> dR + 2),
    {a, Length[terms]}];
  If[miss > 0, Print["⚠ 伙伴缺失 ", miss]];
  degPoly = 2;
  knownR = <||>;   (* 已确定残量 *)
  kmaxCur = 1;
  done = False;
  While[!done && kmaxCur <= 4,
    vars = {};
    cAns = Table[Sum[pc[j, i] dR^j, {j, 0, degPoly}], {i, nm}];
    Do[p = P[[kp]]; Do[cAns = cAns + Table[rr[p, k, i], {i, nm}]/(dR - p)^k, {k, 1, kmaxCur}], {kp, Length[P]}];
    Do[Do[Do[AppendTo[vars, rr[P[[kp]], k, i]], {i, nm}], {k, 1, kmaxCur}], {kp, Length[P]}];
    Do[Do[AppendTo[vars, pc[j, i]], {i, nm}], {j, 0, degPoly}];
    nv = Length[vars];
    (* 代入已知低阶残量 *)
    cAnsK = cAns /. knownR;
    Eexpr = cAnsK . (R22k /. dR -> dR + 2) - rhsBase;
    (* 逐极点提取 *)
    eqs = {};
    Do[
      p = P[[kp]];
      Do[
        Do[
          cf = Quiet[SeriesCoefficient[Eexpr[[i]], {dR, p, n}]];
          If[!FreeQ[cf, _rr | _pc], AppendTo[eqs, Together[cf] == 0]],
          {i, nm}],
        {n, -kmaxCur - 1, degPoly}],
      {kp, Length[P]}];
    {eqsM, bvec} = {CoefficientArrays[eqs[[All, 1]], vars][[2]], -CoefficientArrays[eqs[[All, 1]], vars][[1]]};
    nullSp = NullSpace[eqsM];
    Print["  kmax=", kmaxCur, " 未知量 ", nv, " 方程 ", Length[eqs], " 解空间 ", Length[nullSp]];
    If[Length[nullSp] == 0,
      sol = Quiet[LinearSolve[eqsM, bvec]];
      If[VectorQ[sol],
        cBlade = coeffB[nu];
        cRecon = cAns /. Association[Thread[vars -> sol]] /. knownR;
        ok = AllTrue[Flatten[Together[cRecon - cBlade]], # === 0 &];
        Print["  唯一解, 重构 == Blade ? ", ok];
        If[ok, done = True,
          knownR = Join[knownR, Association[Thread[vars -> sol]]]; Print["  不匹配, 累积残量, 升 kmax"]],
        Print["  无解, 升 kmax"]],
      Print["  解空间非零维, 升 kmax"]];
    kmaxCur++];
  ];

testNus = {{1, 1, 1, 1, 1, 1, 0}, {2, 1, 1, 1, 1, 1, 0}, {1, 1, 1, 1, 1, 1, -1}};
tNames = {"corner", "dot1", "rank1"};
Do[bootTarget[testNus[[kk]], tNames[[kk]]], {kk, 3}];
