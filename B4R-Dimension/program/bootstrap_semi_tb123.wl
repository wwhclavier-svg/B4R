(* bootstrap_semi_tb123.wl - TB123 半自举: 解析约束 + 采样重构 (伙伴用 Blade 真值) *)
(* 适配自 sr212_bootstrap_trackA.wl; 目标 corner/dot1/rank1; 方程 c_nu(d-2).R(d)=Σ U_α kc c_{ν+α}(d) *)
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
coeffV[nu_List] := Module[{tgt = FIDev`FIIBP`j["TB123", Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m]], {m, effM22}]];

(* 目标实际极点+阶数 (从 rules22x) *)
actualPoles[nu_] := Module[{cv = coeffV[nu], poles, out = {}},
  If[!VectorQ[cv], Return[{}]];
  poles = DeleteDuplicates[Flatten[Table[
    Quiet[dR /. Solve[Denominator[Together[cv[[i]] /. kinNum]] == 0, dR]], {i, nm}]]];
  poles = Select[poles, NumericQ];
  Do[p = poles[[kk]];
    nminVals = Table[With[{s = Quiet[Series[cv[[i]] /. kinNum, {dR, p, 4}]]},
      If[Head[s] === SeriesData, s[[4]], 0]], {i, nm}];
    AppendTo[out, {p, -Min[nminVals]}],
    {kk, Length[poles]}];
  out];

(* 目标: corner, dot1, rank1 *)
targets = {{1, 1, 1, 1, 1, 1, 0}, {2, 1, 1, 1, 1, 1, 0}, {1, 1, 1, 1, 1, 1, -1}};
poleOf = Association[# -> actualPoles[#] & /@ targets];
Print["各目标极点: ", poleOf];

(* 未知量: 每目标 残量 r[ν,p,k,i] + 多项式 pc[ν,j,i]; degPoly 按实测分子次数 *)
degPolyOf = Association[
  {1, 1, 1, 1, 1, 1, 0} -> 2, {2, 1, 1, 1, 1, 1, 0} -> 4, {1, 1, 1, 1, 1, 1, -1} -> 3];
vars = {};
Do[
  nu = targets[[t]];
  Do[{p, ord} = poleOf[nu][[kk]];
    Do[Do[AppendTo[vars, r[nu, p, k, i]], {i, nm}], {k, 1, ord}],
    {kk, Length[poleOf[nu]]}];
  Do[Do[AppendTo[vars, pc[nu, j, i]], {i, nm}], {j, 0, degPolyOf[nu]}],
  {t, Length[targets]}];
nv = Length[vars];
Print["未知量数: ", nv];

cAns[nu_] := Module[{out},
  out = Table[Sum[pc[nu, j, i] dR^j, {j, 0, degPolyOf[nu]}], {i, nm}];
  Do[{p, ord} = poleOf[nu][[kk]];
    Do[out = out + Table[r[nu, p, k, i], {i, nm}]/(dR - p)^k, {k, 1, ord}],
    {kk, Length[poleOf[nu]]}];
  out];

(* 采样点: 避开目标极点与 R 移位极点 *)
allP = DeleteDuplicates[Join[Flatten[Values[poleOf][[All, All, 1]]], {2, 4}]];
badD = DeleteDuplicates[Join[allP, allP - 2, allP + 2]];
samp0 = Table[17/5 + k*3/5, {k, 0, 20}] // Rationalize;
samp = Select[samp0, !MemberQ[badD, #] && !MemberQ[badD, # - 2] &];
Print["采样点数: ", Length[samp]];

(* 方程: c_nu(d-2).R(d) = Σ U_α kc c_{ν+α}(d), 采样 *)
Print["构建方程..."];
t0 = AbsoluteTime[];
eqs = {};
Do[
  nu = targets[[t]];
  lhs = (cAns[nu] /. dR -> dR - 2) . R22k;
  terms = uTerms[nu];
  rhs = ConstantArray[0, nm];
  Do[kc = terms[[a, 1]]; nuP = terms[[a, 2]];
    If[KeyExistsQ[rulesB, FIDev`FIIBP`j["TB123", Sequence @@ nuP]],
      rhs = rhs + kc*(coeffV[nuP] /. kinNum)],
    {a, Length[terms]}];
  Do[
    sd = samp[[s]];
    lv = lhs /. dR -> sd;
    rv = rhs /. dR -> sd;
    Do[AppendTo[eqs, lv[[i]] == rv[[i]]], {i, nm}],
    {s, Length[samp]}],
  {t, Length[targets]}];
Print["方程数: ", Length[eqs], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];

(* 求解: 精确 LinearSolve (正规方程) *)
Print["求解..."];
t0 = AbsoluteTime[];
eqsMat = CoefficientArrays[eqs[[All, 1]] - eqs[[All, 2]], vars];
b = -Normal[eqsMat[[1]]];
Amat = Normal[eqsMat[[2]]];
Print["矩阵维数: ", Dimensions[Amat], "  秩(mod p): ",
  MatrixRank[Amat, Modulus -> 9223372036854765837]];
sol = Quiet[LinearSolve[Transpose[Amat] . Amat, Transpose[Amat] . b]];
If[Head[sol] =!= List, Print["正规方程奇异, 用 LeastSquares"]; sol = LeastSquares[N[Amat, 60], N[b, 60]]];
Print["残差 ||Ax-b||: ", Norm[Amat . sol - b], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];

(* 重构 + 验证 *)
valMap = Association[Thread[vars -> sol]];
Do[
  nu = targets[[t]];
  cHat = Together[cAns[nu] /. valMap];
  cTrue = coeffV[nu] /. kinNum;
  diff = Together[cHat - cTrue];
  ok = AllTrue[diff, # === 0 &];
  err = Max[Abs[N[diff, 30]]];
  Print[nu, ": 与 Blade 精确一致? ", ok, "  最大误差 ", N[err, 4]],
  {t, Length[targets]}];
Export["/root/sr212_stage0/tb123run/bootstrap_semi.txt",
  "未知量 " <> ToString[nv] <> " 方程 " <> ToString[Length[eqs]], "Text"];
