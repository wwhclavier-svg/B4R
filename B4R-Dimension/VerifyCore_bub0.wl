(* VerifyCore_bub0.wl — 核心纲领验证: 无质量 1L 泡泡 (bub0, m1=m2=0, s=1) *)
(* 新机制 vs bubEqual: (1) 主积分在 d=2,4 均有简单极点 (无质量端点奇点);
   (2) 无质量蝌蚪 scaleless=0 -> 单主积分 {j[1,1]}; (3) 目标 j[1,2] 在 d=2,4 均有极点
   (情况 B: 目标极点阶数 N_J>0)。全解析闭式 (Γ 函数)。 *)
Off[General::shdw];
$FIDevRoot = AbsoluteFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "FIDev"}]];
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "DimBootstrap.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "MatchingEngine.wl"}]];

pass = 0; fail = 0;
ck[t_, c_] := If[TrueQ[c], pass++; Print["  PASS: ", t], fail++; Print["  FAIL: ", t]];

Print["==== A: 符号真解 (FIDev Native IBP) ===="];
top = Topology["bub0"];
Print["  PD: ", PDList[top], "  kinematics: ", SPRule[top]];
seeds = IBPSeeds[{1, 1}, 2, 0];
ibp = GenerateIBPSeeds[top, seeds];
ibp = ZeroSectorFilter[ibp, PDList[top], SPRule[top], LoopMom[top], ExtMom[top]];
ibp = TadpoleReduction[ibp, PDList[top], LoopMom[top], ExtMom[top]];
red = Global`SymbolicReduceD[ibp, {j["bub0", 1, 2]}, {j["bub0", 1, 1], j["bub0", 1, 0], j["bub0", 0, 1]}];
Print["  reduction: ", red];
cB = If[Length[red] > 0, Together[Coefficient[red[[1, 2]], j["bub0", 1, 1]]], $Failed];
Print["  c(d) = ", cB];

(* 解析闭式 (归一化 1/(i pi^{d/2})) *)
ClearAll[j11, j12];
j11[d_] := Gamma[2 - d/2] Gamma[d/2 - 1]^2 / Gamma[d - 2] * Exp[I Pi (d/2 - 2)];
j12[d_] := -Gamma[3 - d/2] Gamma[d/2 - 1] Gamma[d/2 - 2] / Gamma[d - 3] * Exp[I Pi (d/2 - 3)];

Print["==== B: 约化恒等式 (符号 + 数值) ===="];
(* 符号验证: c(d)*j11(d) == j12(d), c(d) = (3-d)/s *)
symOK = FullSimplify[j12[d] - ((3 - d)/1) j11[d]] === 0;
ck["symbolic identity c(d)*j11(d) == j12(d) (c=(3-d)/s)", symOK];
Do[
  lhs = j12[dd]; rhs = ((3 - dd)/1) j11[dd];
  ck["numeric identity at d=" <> ToString[dd], Abs[(lhs - rhs)/lhs] < 10^-10],
  {dd, {5, 7, 9, 11}}];

Print["==== C: Laurent 数据 (解析 Series) ===="];
(* d*=4: eps = (4-d)/2; j11(4-2eps), j12(4-2eps) *)
s114 = Series[j11[4 - 2 e], {e, 0, 3}];
s124 = Series[j12[4 - 2 e], {e, 0, 3}];
Print["  j11@4 = ", s114];
Print["  j12@4 = ", s124];
(* d*=2 *)
s112 = Series[j11[2 - 2 e], {e, 0, 3}];
s122 = Series[j12[2 - 2 e], {e, 0, 3}];
Print["  j11@2 = ", s112];
Print["  j12@2 = ", s122];
(* 极点阶数 (B1: order 为 e^{-order} 起始) *)
o114 = -(s114[[4]]/s114[[6]]);
o124 = -(s124[[4]]/s124[[6]]);
o112 = -(s112[[4]]/s112[[6]]);
o122 = -(s122[[4]]/s122[[6]]);
Print["  orders: j11@4=", o114, " j12@4=", o124, " j11@2=", o112, " j12@2=", o122];
ck["j11 simple pole at d=2,4 (order 1)", {o112, o114} == {1, 1}];
ck["j12 simple pole at d=2,4 (order 1)", {o122, o124} == {1, 1}];

(* 构造 Laurent DB (B1 schema) *)
coefs[series_, ord_] := Table[N[Coefficient[series, e, k]], {k, -ord, 0}];
db = B4R`MatchingEngine`NewLaurentDB["bub0", {s -> 1}, {j["bub0", 1, 1]}];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 4, j["bub0", 1, 1], 1, coefs[s114, 1]];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 2, j["bub0", 1, 1], 1, coefs[s112, 1]];
Do[db = B4R`MatchingEngine`LaurentDBAddPoint[db, d0, {N[j11[d0]]}], {d0, {5, 7, 9}}];
Print["  Laurent DB built (d*=2,4 + points 5,7,9)"];

Print["==== D: MatchingEngine pipeline ===="];
(* 目标 j[1,2] 在 d=2,4 极点阶数 1 (情况 B: 用 B4 时 targetPoleOrder=1) *)
ans = B4R`MatchingEngine`BootstrapAnsatzD[{2, 4}, <|2 -> 1, 4 -> 1|>, 1];
vars = ans["Params"];
Print["  ansatz params: ", vars];
eqs = Join[
    B4R`MatchingEngine`LaurentMatchConstraints[ans, db, 4, 1],
    B4R`MatchingEngine`LaurentMatchConstraints[ans, db, 2, 1]];
Print["  B4 constraints (targetPoleOrder=1): ", Length[eqs]];
Do[Print["    ", e], {e, eqs}];

(* 真解: c(d) = (3-d)/s = 3 - d (s=1): 无极点, a0=3, a1=-1 *)
pctx = "B4R`MatchingEngine`Private`";
mapRules = {r[i_, ds_, k_] :> Symbol[pctx <> "r"][i, ds, k], a[i_, j_] :> Symbol[pctx <> "a"][i, j]};
trueRules = {r[1, 2, 1] -> 0, r[1, 4, 1] -> 0, a[1, 0] -> 3, a[1, 1] -> -1} /. mapRules;
resB4 = Max[Abs /@ ((eqs /. Equal -> Subtract) /. trueRules)];
ck["true solution satisfies B4 constraints (residual " <> ToString[resB4] <> ")", resB4 < 10^-8];

(* 求值方程 (d=5,7) + 盲测试 *)
ee5 = B4R`MatchingEngine`EvaluationEquation[ans, db, 5, N[j12[5]]];
ee7 = B4R`MatchingEngine`EvaluationEquation[ans, db, 7, N[j12[7]]];
ee9 = B4R`MatchingEngine`EvaluationEquation[ans, db, 9, N[j12[9]]];
Do[
  evs = Take[{ee5, ee7, ee9}, k];
  subLhs = Join[eqs /. Equal -> Subtract, evs /. Equal -> Subtract];
  {c0, m0} = CoefficientArrays[subLhs, vars];
  rk = MatrixRank[Normal[m0], Tolerance -> 10^-15];
  Print["  evals=", k, ": rank=", rk, ", nullity=", Length[vars] - rk],
  {k, 0, 3}];

subLhs = Join[eqs /. Equal -> Subtract, {ee5, ee7, ee9} /. Equal -> Subtract];
{consts, matA} = CoefficientArrays[subLhs, vars];
matA = Normal[matA]; rhsB = -Normal[consts];
rk = MatrixRank[matA, Tolerance -> 10^-15];
ck["full system (2 B4 + 3 evals) unique", rk == Length[vars]];
pSol = Quiet[LinearSolve[matA, rhsB]];
predRules = Thread[vars -> pSol];
Do[
  cPred = ans["Ansatz"] /. predRules /. ans["DimSymbol"] -> dd;
  cTrue = 3 - dd;
  relErr = Max[Abs[(cPred - cTrue)/cTrue]];
  ck["blind prediction at d=" <> ToString[dd], relErr < 10^-6];
  Print["    d=", dd, ": pred=", N[First[cPred], 10], "  true=", cTrue, "  rel=", N[relErr, 2]],
  {dd, {6, 8, 21}}];

Print["=============================================="];
Print["  ", pass, " PASS / ", pass + fail, " total"];
If[fail == 0, Print["  bub0 CORE PROGRAM VERIFIED ✓"], Print["  FAILURES: ", fail]];
Quit[If[fail == 0, 0, 1]];
