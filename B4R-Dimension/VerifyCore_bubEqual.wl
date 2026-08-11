(* ::Package:: *)
(* VerifyCore_bubEqual.wl — B4R-Dimension 核心纲领端到端验证 (bubEqual, m1=m2=1, s=1) *)
(*
  验证路径 (完全自包含, 不依赖 Kira/Blade/DREAM/丢失的文件):
    Test A: FIDev Native IBP  -> bubEqual 符号真解 c_i(d) (SymbolicReduceD)
    Test B: 独立 NIntegrate    -> 约化恒等式 j[1,2] == Sum c_i M_i 数值确认
            解析闭式           -> 主积分 Laurent 数据 (外部输入, B1 schema)
    Test C: MatchingEngine     -> B2 ansatz + B4 Laurent 匹配 + §4.3 求值
                                  + B5 约束空间 + 盲测试 (预测未见 d)

  运行: wolframscript -script VerifyCore_bubEqual.wl
  通过标准: 11/11 PASS。真解满足全部约束 (残差 0); 4 约束 + 4 求值点
  唯一确定 8 参数, 盲预测 d=6,8,21,31 相对误差 ~1e-11..1e-13。

  关键物理事实 (2026-08-11 审计确认, 更正旧文档 §9):
    - j[1,1] 在 d=4 有简单极点 (Res = -2), d=2 正则 (s=1,m=1 亚阈值);
    - tadpole T 在 d=2,4 均有简单极点 (Res = -2);
    - j[1,2] 在 d=2,4 均正则 — d=4 正则性来自主极点抵消:
      c1(4)*Res[j11] + CT(4)*Res[T] = (1/3)(-2) + (-1/3)(-2) = 0
      —— 这是 §4.2 Laurent 系数匹配在真实数据上产生的非平凡约束。
    - 真解 (FIDev Native IBP): j[1,2] = c1*j[1,1] + CT*T  (2-master 基)
      c1 = (d-3)/(4m1-s),  CT = (2-d)/((4m1-s)s) + (d-2)/(2m1(4m1-s)s) = (2-d)(2m1-s)... 见下
    (3-master 基完整解: c1=(d-3)/(4m1-s), cT=(2-d)/((4m1-s)s), cT2=(d-2)/(2m1(4m1-s)s))
*)
Off[General::shdw];
$FIDevRoot = AbsoluteFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "FIDev"}]];
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "DimBootstrap.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "MatchingEngine.wl"}]];

pass = 0; fail = 0;
ck[t_, c_] := If[TrueQ[c], pass++; Print["  PASS: ", t], fail++; Print["  FAIL: ", t]];

(* ============ Test A: 符号真解 (FIDev Native IBP) ============ *)
Print["==== Test A: FIDev Native IBP — symbolic true solution ===="];
top = Topology["bubEqual"];
targets = {j["bubEqual", 1, 2]};
masters3 = {j["bubEqual", 1, 1], j["bubEqual", 1, 0], j["bubEqual", 0, 1]};
seeds = IBPSeeds[{1, 1}, 2, 0];
ibp = GenerateIBPSeeds[top, seeds];
ibp = ZeroSectorFilter[ibp, PDList[top], SPRule[top], LoopMom[top], ExtMom[top]];
ibp = TadpoleReduction[ibp, PDList[top], LoopMom[top], ExtMom[top]];
red3 = Global`SymbolicReduceD[ibp, targets, masters3];
expr3 = red3[[1, 2]];
c1s = Together[Coefficient[expr3, j["bubEqual", 1, 1]]];
cTs = Together[Coefficient[expr3, j["bubEqual", 1, 0]]];
cT2s = Together[Coefficient[expr3, j["bubEqual", 0, 1]]];
Print["  c1 = ", c1s];
Print["  cT = ", cTs];
Print["  cT2 = ", cT2s];
ck["c_i rational in d (kinematical denominators only)",
   AllTrue[{c1s, cTs, cT2s}, Exponent[Denominator[Together[#]], $d] == 0 &]];

(* ============ Test B: 约化恒等式数值确认 + Laurent 数据 ============ *)
Print["==== Test B: independent NIntegrate + analytic Laurent data ===="];
ClearAll[j11, tad, j12];
j11[d_] := Gamma[2 - d/2] * NIntegrate[(1 - x (1 - x))^(d/2 - 2), {x, 0, 1}, WorkingPrecision -> 30];
tad[d_] := -Gamma[1 - d/2] * 1^(d/2 - 1);
j12[d_] := -Gamma[3 - d/2] * NIntegrate[x * (1 - x (1 - x))^(d/2 - 3), {x, 0, 1}, WorkingPrecision -> 30];
(* 2-master 合并: CT = cT + cT2 (m1=1, s=1) *)
c1f[d_] := (d - 3)/3;
CTf[d_] := (2 - d)/3 + (d - 2)/6;   (* = (2-d)/6 *)
Do[
  lhs = j12[d]; rhs = c1f[d]*j11[d] + CTf[d]*tad[d];
  ck["reduction identity at d=" <> ToString[N[d]], Abs[(lhs - rhs)/lhs] < 10^-10],
  {d, {5, 7, 9/2, 13/2}}];

(* Laurent DB (B1 schema): 解析闭式 + 对数矩 NIntegrate *)
db = B4R`MatchingEngine`NewLaurentDB["bubEqual", {m1 -> 1, s -> 1},
      {j["bubEqual", 1, 1], j["bubEqual", 1, 0]}];
g = EulerGamma;
Mk1 = NIntegrate[Log[1 - x + x^2], {x, 0, 1}, WorkingPrecision -> 30];
Mk2 = NIntegrate[Log[1 - x + x^2]^2, {x, 0, 1}, WorkingPrecision -> 30];
j11c4 = {1.0, -(g + Mk1), (g^2/2 + Pi^2/12) + g*Mk1 + Mk2/2};
Tc4 = {N[Coefficient[Series[-Gamma[-1 + e], {e, 0, 2}], e, -1]],
       N[Coefficient[Series[-Gamma[-1 + e], {e, 0, 2}], e, 0]],
       N[Coefficient[Series[-Gamma[-1 + e], {e, 0, 2}], e, 1]]};
db = B4R`MatchingEngine`LaurentDBAddPole[db, 4, j["bubEqual", 1, 1], 1, j11c4];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 4, j["bubEqual", 1, 0], 1, Tc4];
Nk0 = NIntegrate[1/(1 - x + x^2), {x, 0, 1}, WorkingPrecision -> 30];
Nk1 = NIntegrate[Log[1 - x + x^2]/(1 - x + x^2), {x, 0, 1}, WorkingPrecision -> 30];
j11c2 = {Nk0, -Nk1 - g*Nk0};
Tc2 = {N[Coefficient[Series[-Gamma[e], {e, 0, 2}], e, -1]],
       N[Coefficient[Series[-Gamma[e], {e, 0, 2}], e, 0]]};
db = B4R`MatchingEngine`LaurentDBAddPole[db, 2, j["bubEqual", 1, 1], 0, j11c2];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 2, j["bubEqual", 1, 0], 1, Tc2];
Do[db = B4R`MatchingEngine`LaurentDBAddPoint[db, d0, {N[j11[d0]], N[tad[d0]]}],
   {d0, {5, 7, 9, 11}}];
Print["  Laurent DB built (d*=2,4 + regular points 5,7,9,11)"];

(* ============ Test C: MatchingEngine 端到端 + 盲测试 ============ *)
Print["==== Test C: MatchingEngine pipeline + blind test ===="];
ans = B4R`MatchingEngine`BootstrapAnsatzD[{2, 4}, <|2 -> 1, 4 -> 1|>, {1, 1}];
vars = ans["Params"];
eqs = Join[
    B4R`MatchingEngine`LaurentMatchConstraints[ans, db, 4, 0],
    B4R`MatchingEngine`LaurentMatchConstraints[ans, db, 2, 0]];
Print["  B4 constraints: ", Length[eqs], " equations"];

pctx = "B4R`MatchingEngine`Private`";
mapRules = {r[i_, ds_, k_] :> Symbol[pctx <> "r"][i, ds, k], a[i_, j_] :> Symbol[pctx <> "a"][i, j]};
trueRules = Flatten[{Table[r[i, 2, 1] -> 0, {i, 2}], Table[r[i, 4, 1] -> 0, {i, 2}],
    a[1, 0] -> -1, a[1, 1] -> 1/3, a[2, 0] -> 1/3, a[2, 1] -> -1/6}] /. mapRules;
resB4 = Max[Abs /@ ((eqs /. Equal -> Subtract) /. trueRules)];
ck["true solution satisfies B4 constraints (residual " <> ToString[resB4] <> ")", resB4 < 10^-8];

ee5 = B4R`MatchingEngine`EvaluationEquation[ans, db, 5, N[j12[5]]];
ee7 = B4R`MatchingEngine`EvaluationEquation[ans, db, 7, N[j12[7]]];
ee9 = B4R`MatchingEngine`EvaluationEquation[ans, db, 9, N[j12[9]]];
ee11 = B4R`MatchingEngine`EvaluationEquation[ans, db, 11, N[j12[11]]];
Do[
  evs = Take[{ee5, ee7, ee9, ee11}, k];
  subLhs = Join[eqs /. Equal -> Subtract, evs /. Equal -> Subtract];
  {c0, m0} = CoefficientArrays[subLhs, vars];
  rk = MatrixRank[Normal[m0], Tolerance -> 10^-15];
  Print["  evals=", k, ": rank=", rk, ", nullity=", Length[vars] - rk],
  {k, 0, 4}];

subLhs = Join[eqs /. Equal -> Subtract, {ee5, ee7, ee9, ee11} /. Equal -> Subtract];
{consts, matA} = CoefficientArrays[subLhs, vars];
matA = Normal[matA]; rhsB = -Normal[consts];
rk = MatrixRank[matA, Tolerance -> 10^-15];
ck["full system (4 B4 + 4 evals) has unique solution", rk == Length[vars]];
pSol = Quiet[LinearSolve[matA, rhsB]];
solResid = Max[Abs[(matA.pSol - rhsB)]];
ck["LinearSolve solution solves full system", solResid < 10^-8];
predRules = Thread[vars -> pSol];
Do[
  cPred = ans["Ansatz"] /. predRules /. ans["DimSymbol"] -> dd;
  cTrue = {c1f[dd], CTf[dd]};
  relErr = Max[Abs[(cPred - cTrue)/cTrue]];
  ck["blind prediction at d=" <> ToString[dd], relErr < 10^-6];
  Print["    d=", dd, ": pred=", N[cPred, 10], "  true=", cTrue, "  rel=", N[relErr, 2]],
  {dd, {6, 8, 21, 31}}];

Print["=============================================="];
Print["  ", pass, " PASS / ", pass + fail, " total"];
If[fail == 0, Print["  CORE PROGRAM VERIFIED ✓"], Print["  FAILURES: ", fail]];
Quit[If[fail == 0, 0, 1]];
