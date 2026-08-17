(* bootstrap_full.wl - TB123 全自举 (文档§2算法): 极点+渐近界+对偶方程, 跨目标联合求解 *)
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
R22k = Together /@ (R22 /. kinNum);

sm = SymanzikMonomials[Topology["TB123"]];
uTerms[nu0_] := Module[{out = {}},
  Do[alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];
coeffV[nu_List] := Module[{tgt = FIDev`FIIBP`"j"["TB123", Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m]], {m, effM22}]];

(* 候选极点 (rank/dot 界) *)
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

(* 闭包: corner + 2 步 U 移位 *)
testNus = {{1, 1, 1, 1, 1, 1, 0}};
allNu = testNus;
Do[newP = Flatten[uTerms[#][[All, 2]] & /@ allNu, 1]; allNu = DeleteDuplicates[Join[allNu, newP]], {2}];
allNu = DeleteDuplicates[allNu];
nT = Length[allNu];
Print["闭包目标数: ", nT];

(* 每目标: 候选极点 + 渐近次数界 D_i = |ν| - |ν_i| (按分量) *)
poleOf = Association[# -> candPoles[#] & /@ allNu];
degOf[nu_, i_] := Total[Select[nu, # > 0 &]] - Total[Select[Rest[List @@ effM22[[i]]], # > 0 &]];

(* 未知量: 残量 r[ν,p,k,i] (k_max=1 先试) + 多项式 pc[ν,j,i] (j<=D_i) *)
kmax = 1;
vars = {};
Do[
  nu = allNu[[t]];
  Do[p = poleOf[nu][[kk]];
    Do[Do[AppendTo[vars, r[nu, p, k, i]], {i, nm}], {k, 1, kmax}],
    {kk, Length[poleOf[nu]]}];
  Do[Do[If[degOf[nu, i] >= j, AppendTo[vars, pc[nu, j, i]]], {i, nm}], {j, 0, 6}],
  {t, nT}];
nv = Length[vars];
Print["未知量数: ", nv];

cAns[nu_] := Module[{out},
  out = Table[Sum[If[degOf[nu, i] >= j, pc[nu, j, i], 0] dR^j, {j, 0, 6}], {i, nm}];
  Do[p = poleOf[nu][[kk]];
    Do[out = out + Table[r[nu, p, k, i], {i, nm}]/(dR - p)^k, {k, 1, kmax}],
    {kk, Length[poleOf[nu]]}];
  out];

(* 采样点 *)
allP = DeleteDuplicates[Join[Values[poleOf] // Flatten, {2, 4}]];
badD = DeleteDuplicates[Join[allP, allP - 2, allP + 2]];
samp0 = Table[17/5 + k*3/5, {k, 0, 30}] // Rationalize;
samp = Select[samp0, !MemberQ[badD, #] && !MemberQ[badD, # - 2] &];
Print["采样点数: ", Length[samp]];

(* 方程: raising 对偶方程采样 *)
Print["构建方程..."];
t0 = AbsoluteTime[];
eqs = {};
Do[
  nu = allNu[[t]];
  lhs = (cAns[nu] /. dR -> dR - 2) . R22k;
  terms = uTerms[nu];
  rhs = ConstantArray[0, nm];
  Do[kc = terms[[a, 1]]; nuP = terms[[a, 2]];
    tp = FirstPosition[allNu, nuP, {0}];
    If[tp =!= {0}, rhs = rhs + kc*cAns[allNu[[tp[[1]]]]]],  (* 伙伴也在闭包, 未知量 *)
    {a, Length[terms]}];
  Do[sd = samp[[s]];
    lv = lhs /. dR -> sd; rv = rhs /. dR -> sd;
    Do[AppendTo[eqs, lv[[i]] == rv[[i]]], {i, nm}],
    {s, Length[samp]}],
  {t, nT}];
Print["方程数: ", Length[eqs], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];

(* 解空间维数 (模素数) *)
prime = 9223372036854775783;
eqsMat = CoefficientArrays[eqs[[All, 1]] - eqs[[All, 2]], vars];
Amat = Normal[eqsMat[[2]]];
Print["矩阵维数: ", Dimensions[Amat]];
rk = MatrixRank[Amat, Modulus -> prime];
Print["秩: ", rk, "  解空间维数 = ", nv - rk];
Export["/root/sr212_stage0/tb123run/bootstrap_full.txt",
  "闭包 " <> ToString[nT] <> " 未知量 " <> ToString[nv] <> " 方程 " <> ToString[Length[eqs]] <>
  " 解空间 " <> ToString[nv - rk], "Text"];
