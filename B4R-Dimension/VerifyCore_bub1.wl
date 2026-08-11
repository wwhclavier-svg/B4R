(* VerifyCore_bub1.wl — 核心纲领验证: 非对称质量泡泡 (bub1, m1=m=1, m2=0, s=1/2) *)
(* 真解 (FIIBP BladeReduce, 2026-08-11): j[1,2] = 6(3-d) j[1,1] + 4(d-2) T
   (Blade 约定: 蝌蚪权重全在 j[1,0]; j[1,0]=j[0,1]=T 等质量)
   新机制: 非对称质量 (Feynman 参数 Δ 非对称 -> 权重必须放对);
   目标 j[1,2] 在 d=2,4 均有端点简单极点 (N_J=1, 情况 B)。
   积分 (1/(i pi^{d/2}), m=1, s=1/2, 亚阈值):
     j11(d) = Γ(2-d/2) ∫₀¹ [x(1+x)/2]^{d/2-2} dx
     j12(d) = -Γ(3-d/2) ∫₀¹ (1-x) [x(1+x)/2]^{d/2-3} dx   (权重 (1-x): D2 平方!)
     T(d)   = -Γ(1-d/2) *)
Off[General::shdw];
$FIDevRoot = AbsoluteFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "FIDev"}]];
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "MatchingEngine.wl"}]];

pass = 0; fail = 0;
ck[t_, c_] := If[TrueQ[c], pass++; Print["  PASS: ", t], fail++; Print["  FAIL: ", t]];

ClearAll[j11, j12, T1];
j11[d_] := Gamma[2 - d/2] * NIntegrate[(x (1 + x)/2)^(d/2 - 2), {x, 0, 1}, WorkingPrecision -> 25];
j12[d_] := -Gamma[3 - d/2] * NIntegrate[(1 - x) * (x (1 + x)/2)^(d/2 - 3), {x, 0, 1}, WorkingPrecision -> 25];
T1[d_] := -Gamma[1 - d/2];
c1f[d_] := 6 (3 - d);
CTf[d_] := 4 (d - 2);

Print["==== 0. 约化恒等式 (Blade 真解 vs 独立数值积分) ===="];
Do[
  lhs = j12[d]; rhs = c1f[d] j11[d] + CTf[d] T1[d];
  ck["identity at d=" <> ToString[d], Abs[(lhs - rhs)/lhs] < 10^-8],
  {d, {5, 7, 9, 11}}];

Print["==== 1. 前导 Laurent 系数 (端点极点分析 + 数值拟合确认) ===="];
(* j11@d*=2: 从上方采样拟合 (d>2 收敛): j11(d)(d-2) ≈ 4 + ... -> ε 前导 -2 *)
fitLead[f_, dstar_] := Module[{pts, samples, poly, yd},
  pts = {0.2, 0.1, 0.05, 0.02, 0.01, 0.005};
  samples = Table[{yd, f[dstar + yd]*yd}, {yd, pts}];
  (* 在 delta = d-dstar 变量上拟合, 常数项 = d-留数 *)
  poly = Fit[samples, {1, yd, yd^2, yd^3}, yd];
  (* eps = (dstar-d)/2: (d-dstar) = -2 eps; leading eps coeff = c_{-1,d}/(-2) *)
  Coefficient[poly, yd, 0]/(-2)
];
leadJ112 = fitLead[j11, 2];
leadJ114 = fitLead[j11, 4];
ck["j11 leading ε-coeff @d*=2 = -2 (端点极点)", Abs[leadJ112 + 2] < 10^-3];
ck["j11 leading ε-coeff @d*=4 = +1 (Γ 极点)", Abs[leadJ114 - 1] < 10^-3];
Print["  j11@2 lead = ", N[leadJ112, 8], "   j11@4 lead = ", N[leadJ114, 8]];

Print["==== 2. Laurent DB ===="];
db = B4R`MatchingEngine`NewLaurentDB["bub1", {m -> 1, s -> 1/2},
      {j["bub1", 1, 1], j["bub1", 1, 0]}];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 4, j["bub1", 1, 1], 1, {1.0}];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 4, j["bub1", 1, 0], 1, {1.0}];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 2, j["bub1", 1, 1], 1, {leadJ112}];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 2, j["bub1", 1, 0], 1, {-1.0}];
Do[db = B4R`MatchingEngine`LaurentDBAddPoint[db, d0, {N[j11[d0]], N[T1[d0]]}], {d0, {5, 7, 9, 11, 13, 15}}];
Print["  DB built (d*=2,4 leading coeffs + points 5,7,9,11)"];

Print["==== 3. Ansatz + B4 (目标 N_J=1, 情况 B) ===="];
ans = B4R`MatchingEngine`BootstrapAnsatzD[{2, 4}, <|2 -> 1, 4 -> 1|>, {1, 1}];
vars = ans["Params"];
eqs = Join[
    B4R`MatchingEngine`LaurentMatchConstraints[ans, db, 4, 1],
    B4R`MatchingEngine`LaurentMatchConstraints[ans, db, 2, 1]];
Print["  B4 constraints: ", Length[eqs]];
Do[Print["    ", e], {e, eqs}];

(* 真解: c1 = 6(3-d) = 18 - 6d; CT = 4(d-2) = -8 + 4d; 无极点 *)
pctx = "B4R`MatchingEngine`Private`";
mapRules = {r[i_, ds_, k_] :> Symbol[pctx <> "r"][i, ds, k], a[i_, j_] :> Symbol[pctx <> "a"][i, j]};
trueRules = Flatten[{Table[r[i, 2, 1] -> 0, {i, 2}], Table[r[i, 4, 1] -> 0, {i, 2}],
    a[1, 0] -> 18, a[1, 1] -> -6, a[2, 0] -> -8, a[2, 1] -> 4}] /. mapRules;
resB4 = Max[Abs /@ ((eqs /. Equal -> Subtract) /. trueRules)];
ck["true solution satisfies B4 constraints (residual " <> ToString[resB4] <> ")", resB4 < 10^-7];

Print["==== 4. 求值 + 盲测试 ===="];
ee5 = B4R`MatchingEngine`EvaluationEquation[ans, db, 5, N[j12[5]]];
ee7 = B4R`MatchingEngine`EvaluationEquation[ans, db, 7, N[j12[7]]];
ee9 = B4R`MatchingEngine`EvaluationEquation[ans, db, 9, N[j12[9]]];
ee11 = B4R`MatchingEngine`EvaluationEquation[ans, db, 11, N[j12[11]]];
ee13 = B4R`MatchingEngine`EvaluationEquation[ans, db, 13, N[j12[13]]];
ee15 = B4R`MatchingEngine`EvaluationEquation[ans, db, 15, N[j12[15]]];
Do[
  evs = Take[{ee5, ee7, ee9, ee11, ee13, ee15}, k];
  subLhs = Join[eqs /. Equal -> Subtract, evs /. Equal -> Subtract];
  {c0, m0} = CoefficientArrays[subLhs, vars];
  rk = MatrixRank[Normal[m0], Tolerance -> 10^-15];
  Print["  evals=", k, ": rank=", rk, ", nullity=", Length[vars] - rk],
  {k, 0, 4}];

subLhs = Join[eqs /. Equal -> Subtract, {ee5, ee7, ee9, ee11, ee13, ee15} /. Equal -> Subtract];
{consts, matA} = CoefficientArrays[subLhs, vars];
matA = Normal[matA]; rhsB = -Normal[consts];
rk = MatrixRank[matA, Tolerance -> 10^-15];
ck["full system unique", rk == Length[vars]];
If[rk == Length[vars],
    pSol = Quiet[LinearSolve[matA, rhsB]];
    predRules = Thread[vars -> pSol];
    Do[
      cPred = ans["Ansatz"] /. predRules /. ans["DimSymbol"] -> dd;
      cTrue = {6 (3 - dd), 4 (dd - 2)};
      relErr = Max[Abs[(cPred - cTrue)/cTrue]];
      ck["blind prediction at d=" <> ToString[dd], relErr < 10^-6];
      Print["    d=", dd, ": pred=", N[cPred, 8], "  true=", cTrue, "  rel=", N[relErr, 2]],
      {dd, {6, 8, 21}}]];

Print["=============================================="];
Print["  ", pass, " PASS / ", pass + fail, " total"];
If[fail == 0, Print["  bub1 CORE PROGRAM VERIFIED ✓"], Print["  FAILURES: ", fail]];
Quit[If[fail == 0, 0, 1]];
