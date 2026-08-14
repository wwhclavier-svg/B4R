(* VerifyCore_bubEqual_s3.wl — bubEqual at s=3 (m1=1): 运动学依赖性验证 *)
(* 真解 (FIDev IBP, bubEqual 已验证可靠): j[1,2] = c1*j[1,1] + cT*T + cT2*T'
   c1=(d-3)/(4m1-s), cT=(2-d)/((4m1-s)s), cT2=(-4m1+2s+2m1 d-s d)/(2m1(4m1-s)s)
   s=3,m1=1: c1=d-3, cT=(2-d)/3, cT2=(2-d)/6 -> CT = cT+cT2 = (2-d)/2 *)
Off[General::shdw];
$FIDevRoot = AbsoluteFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "FIDev"}]];
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "MatchingEngine.wl"}]];

pass = 0; fail = 0;
ck[t_, c_] := If[TrueQ[c], pass++; Print["  PASS: ", t], fail++; Print["  FAIL: ", t]];

ClearAll[j11, tad, j12];
j11[d_] := Gamma[2 - d/2] * NIntegrate[(1 - 3 x (1 - x))^(d/2 - 2), {x, 0, 1}, WorkingPrecision -> 25];
tad[d_] := -Gamma[1 - d/2];
j12[d_] := -Gamma[3 - d/2] * NIntegrate[x * (1 - 3 x (1 - x))^(d/2 - 3), {x, 0, 1}, WorkingPrecision -> 25];
c1f[d_] := (d - 3);
CTf[d_] := (2 - d)/2;   (* = cT+cT2 = (2-d)/(2 m1 (4 m1 - s)) at m1=1,s=3 *)

Print["==== 0. 约化恒等式 (s=3, m=1) ===="];
Do[
  lhs = j12[d]; rhs = c1f[d] j11[d] + CTf[d] tad[d];
  ck["identity at d=" <> ToString[d], Abs[(lhs - rhs)/lhs] < 10^-8],
  {d, {5, 7, 9}}];

Print["==== 1. Laurent DB (d*=2,4, s=3) ===="];
g = EulerGamma;
Lk[k_] := NIntegrate[Log[1 - 3 x (1 - x)]^k, {x, 0, 1}, WorkingPrecision -> 25];
Lk1[k_] := NIntegrate[Log[1 - 3 x (1 - x)]^k/(1 - 3 x (1 - x)), {x, 0, 1}, WorkingPrecision -> 25];
(* j11 at d*=4: Gamma(eps)*Int[1-3x(1-x)]^(-eps) — 对数矩 *)
M0 = Lk[0]; M1 = Lk[1]; M2 = Lk[2];
j11c4 = {1.0, -(g + M1), (g^2/2 + Pi^2/12) + g M1 + M2/2};
(* tad at d*=4: -Gamma(-1+eps) *)
tad4c = {N[Coefficient[Series[-Gamma[-1 + e], {e, 0, 2}], e, -1]],
         N[Coefficient[Series[-Gamma[-1 + e], {e, 0, 2}], e, 0]]};
(* j11 at d*=2: Gamma(1+eps)*Int[1-3x(1-x)]^(-1-eps) *)
N0 = Lk1[0]; N1 = Lk1[1];
j11c2 = {N0, -N1 - g N0};
tad2c = {N[Coefficient[Series[-Gamma[e], {e, 0, 2}], e, -1]],
         N[Coefficient[Series[-Gamma[e], {e, 0, 2}], e, 0]]};
Print["  j11@4: ", j11c4, "  j11@2: ", j11c2];

db = B4R`MatchingEngine`NewLaurentDB["bubEqual", {m1 -> 1, s -> 3},
      {j["bubEqual", 1, 1], j["bubEqual", 1, 0]}];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 4, j["bubEqual", 1, 1], 1, j11c4];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 4, j["bubEqual", 1, 0], 1, tad4c];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 2, j["bubEqual", 1, 1], 0, j11c2];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 2, j["bubEqual", 1, 0], 1, tad2c];
Do[db = B4R`MatchingEngine`LaurentDBAddPoint[db, d0, {N[j11[d0]], N[tad[d0]]}], {d0, {5, 7, 9, 11}}];

Print["==== 2. Ansatz + B4 ===="];
ans = B4R`MatchingEngine`BootstrapAnsatzD[{2, 4}, <|2 -> 1, 4 -> 1|>, {1, 1}];
vars = ans["Params"];
eqs = Join[
    B4R`MatchingEngine`LaurentMatchConstraints[ans, db, 4, 0],
    B4R`MatchingEngine`LaurentMatchConstraints[ans, db, 2, 0]];
Print["  B4 constraints: ", Length[eqs]];

pctx = "B4R`MatchingEngine`Private`";
mapRules = {r[i_, ds_, k_] :> Symbol[pctx <> "r"][i, ds, k], a[i_, j_] :> Symbol[pctx <> "a"][i, j]};
(* 真解: c1 = d-3 = -3 + d; CT = (2-d)/18 = 1/9 - d/18 *)
trueRules = Flatten[{Table[r[i, 2, 1] -> 0, {i, 2}], Table[r[i, 4, 1] -> 0, {i, 2}],
    a[1, 0] -> -3, a[1, 1] -> 1, a[2, 0] -> 1, a[2, 1] -> -1/2}] /. mapRules;
resB4 = Max[Abs /@ ((eqs /. Equal -> Subtract) /. trueRules)];
ck["true solution satisfies B4 constraints (residual " <> ToString[resB4] <> ")", resB4 < 10^-8];

Print["==== 3. 求值 + 盲测试 ===="];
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
ck["full system unique", rk == Length[vars]];
If[rk == Length[vars],
    pSol = Quiet[LinearSolve[matA, rhsB]];
    predRules = Thread[vars -> pSol];
    Do[
      cPred = ans["Ansatz"] /. predRules /. ans["DimSymbol"] -> dd;
      cTrue = {dd - 3, (2 - dd)/2};
      relErr = Max[Abs[(cPred - cTrue)/cTrue]];
      ck["blind prediction at d=" <> ToString[dd], relErr < 10^-6];
      Print["    d=", dd, ": pred=", N[cPred, 8], "  true=", cTrue, "  rel=", N[relErr, 2]],
      {dd, {6, 8, 21}}]];

Print["=============================================="];
Print["  ", pass, " PASS / ", pass + fail, " total"];
If[fail == 0, Print["  bubEqual@(s=3) VERIFIED ✓"], Print["  FAILURES: ", fail]];
Quit[If[fail == 0, 0, 1]];
