(* bootstrap_diag.wl - 全闭包诊断: corner 1步闭包, 伙伴未知, 测解空间维数 *)
Get["/root/blade/Blade.wl"];
Get["/mnt/h/work/Projects/B4R/B4R-Dimension/Common/B4RCommon.wl"];
Off[General::shdw];
fam = "TB123";
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
dR = Symbol["d"];
Get["/root/sr212_stage0/sr212_tb123_R15.mx"];
R22 = R15;
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
nm = Length[effM22];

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

(* corner 1 步闭包 *)
rootNus = {{1, 1, 1, 1, 1, 1, 0}};
allNu = rootNus;
Do[newP = Flatten[uTerms[#][[All, 2]] & /@ allNu, 1]; allNu = DeleteDuplicates[Join[allNu, newP]], {1}];
allNu = DeleteDuplicates[allNu];
nT = Length[allNu];
Print["闭包目标数: ", nT];
poleOf = Association[# -> candPoles[#] & /@ allNu];

kmax = 2; degPoly = 1;
vars = {}; cAnsOf = <||>;
Do[
  nu = allNu[[t]]; P = poleOf[nu];
  cA = Table[Sum[pc[t, j, i] dR^j, {j, 0, degPoly}], {i, nm}];
  Do[p = P[[kp]]; Do[cA = cA + Table[rr[t, p, k, i], {i, nm}]/(dR - p)^k, {k, 1, kmax}], {kp, Length[P]}];
  cAnsOf[t] = cA;
  Do[Do[Do[AppendTo[vars, rr[t, P[[kp]], k, i]], {i, nm}], {k, 1, kmax}], {kp, Length[P]}];
  Do[Do[AppendTo[vars, pc[t, j, i]], {i, nm}], {j, 0, degPoly}],
  {t, nT}];
nv = Length[vars];
Print["未知量数: ", nv];

Print["构建匹配方程..."];
t0 = AbsoluteTime[];
eqs = {};
Do[
  nu = allNu[[t]];
  Eexpr = cAnsOf[t] . (R22k /. dR -> dR + 2);
  terms = uTerms[nu];
  Do[
    kc = terms[[a, 1]]; nuP = terms[[a, 2]];
    tp = FirstPosition[allNu, nuP, {0}];
    If[tp =!= {0}, Eexpr = Eexpr - kc*(cAnsOf[tp[[1]]] /. dR -> dR + 2)],
    {a, Length[terms]}];
  Do[
    p = poleOf[nu][[kp]];
    Do[
      Do[
        cf = Quiet[SeriesCoefficient[Eexpr[[i]], {dR, p, n}]];
        If[!FreeQ[cf, _rr | _pc], AppendTo[eqs, Together[cf] == 0]],
        {i, nm}],
      {n, -kmax - 1, degPoly}],
    {kp, Length[poleOf[nu]]}],
  {t, nT}];
Print["匹配方程数: ", Length[eqs], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];

(* generic d 采样 *)
nSample = 4;
Do[
  dSample = 7 + 3*si;
  If[MemberQ[Sset, dSample], Continue[]];
  Do[
    nu = allNu[[t]];
    Eexpr = cAnsOf[t] . (R22k /. dR -> dR + 2);
    terms = uTerms[nu];
    Do[
      kc = terms[[a, 1]]; nuP = terms[[a, 2]];
      tp = FirstPosition[allNu, nuP, {0}];
      If[tp =!= {0}, Eexpr = Eexpr - kc*(cAnsOf[tp[[1]]] /. dR -> dR + 2)],
      {a, Length[terms]}];
    ev = Together[Eexpr /. dR -> dSample];
    Do[If[!FreeQ[ev[[i]], _rr | _pc], AppendTo[eqs, ev[[i]] == 0]], {i, nm}],
    {t, nT}],
  {si, nSample}];
Print["含采样方程数: ", Length[eqs]];

Print["求解 (精确, 测解空间)..."];
t0 = AbsoluteTime[];
{eqsM, bvec} = {CoefficientArrays[eqs[[All, 1]], vars][[2]], -CoefficientArrays[eqs[[All, 1]], vars][[1]]};
Print["矩阵维数: ", Dimensions[eqsM]];
nullSp = NullSpace[eqsM];
Print["解空间维数: ", Length[nullSp], " / 未知量 ", nv];
Print["elapsed ", Round[AbsoluteTime[] - t0], " s"];
Export["/root/sr212_stage0/tb123run/bootstrap_diag.txt",
  "闭包 " <> ToString[nT] <> " 未知量 " <> ToString[nv] <> " 方程 " <> ToString[Length[eqs]] <>
  " 解空间 " <> ToString[Length[nullSp]], "Text"];
