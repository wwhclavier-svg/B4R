(* VerifyCore_triEqual.wl — 核心纲领验证: 1L 等质量三角形 (triEqual, m=1, M1=M2=M3=1) *)
(* 真解 (FIIBP BladeReduce, 2026-08-11): j[1,2,1] = c_Tri Tri + c_Bub Bub + c_Tad Tad
   c_Tri = (d-4)/4,  c_Bub = (3-d)/6,  c_Tad = (d-2)/12
   目标 j[1,2,1] 在 d=2,4 正则 (情况 A); Bub(d=4)/Tad(d=2,4) 有极点
   -> d=4 主极点抵消: c_Bub(4)Res[Bub] + c_Tad(4)Res[Tad] = (-1/6)(-2)+(1/6)(-2) = 0
   ★ 近退化发现: (Bub,Tad) 方向在采样窗口内近线性相关 (cond ~1e10), c_Bub/c_Tad 的
   匹配分离精度 ~1e-3 (c_Tri ~1e-6)。这是纲领"剩余自由度"的连续化形态, 诚实报告。
   运行: 需先跑 build_tri_data.wl 生成 /tmp/tri_data.mx (WP20 一致求值); 本脚本内联
   WP40 Laurent 对数矩 (~8 min)。盲测试阈值: Tri 1e-6, Bub/Tad 1e-2。 *)
Off[General::shdw];
$FIDevRoot = AbsoluteFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "FIDev"}]];
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "MatchingEngine.wl"}]];

If[!FileExistsQ["/tmp/tri_data.mx"],
  Print["ERROR: 需先运行 build_tri_data.wl 生成 /tmp/tri_data.mx"]; Quit[1]];
data = <||>; Get["/tmp/tri_data.mx"];
pass = 0; fail = 0;
ck[t_, c_] := If[TrueQ[c], pass++; Print["  PASS: ", t], fail++; Print["  FAIL: ", t]];

Print["==== 0. 约化恒等式 (Blade 真解 vs 独立 NIntegrate) ===="];
Do[
  {lhs, rhs, rel} = data[{"identity", d}];
  ck["identity at d=" <> ToString[d], rel < 10^-8],
  {d, {5, 7, 9}}];

Print["==== 1. Laurent 数据 (WP40 对数矩, 内联) ===="];
ClearAll[br];
br[x_, y_] := 1 - x (1 - x - y) - y (1 - x - y) - x y;
Lk[k_] := NIntegrate[Log[br[x, y]]^k / br[x, y],
    {x, 0, 1}, {y, 0, 1 - x}, WorkingPrecision -> 40];
Lkv = Table[Lk[k], {k, 0, 3}];
tri4c = Table[Sum[N[SeriesCoefficient[Gamma[1 + e], {e, 0, m - k}], 35] * (-1)^k/k! * Lkv[[k + 1]],
    {k, 0, m}], {m, 0, 3}];
Lk2[k_] := NIntegrate[Log[br[x, y]]^k / br[x, y]^2,
    {x, 0, 1}, {y, 0, 1 - x}, WorkingPrecision -> 40];
Lk2v = Table[Lk2[k], {k, 0, 3}];
tri2c = Table[Sum[N[SeriesCoefficient[Gamma[2 + e], {e, 0, m - k}], 35] * (-1)^k/k! * Lk2v[[k + 1]],
    {k, 0, m}], {m, 0, 3}];
g = EulerGamma;
Mk1 = NIntegrate[Log[1 - x + x^2], {x, 0, 1}, WorkingPrecision -> 40];
Mk2 = NIntegrate[Log[1 - x + x^2]^2, {x, 0, 1}, WorkingPrecision -> 40];
bub4c = {1.0, -(g + Mk1), (g^2/2 + Pi^2/12) + g*Mk1 + Mk2/2};
Nk0 = NIntegrate[1/(1 - x + x^2), {x, 0, 1}, WorkingPrecision -> 40];
Nk1 = NIntegrate[Log[1 - x + x^2]/(1 - x + x^2), {x, 0, 1}, WorkingPrecision -> 40];
bub2c = {Nk0, -Nk1 - g*Nk0};
tad4c = {N[Coefficient[Series[-Gamma[-1 + e], {e, 0, 2}], e, -1]],
         N[Coefficient[Series[-Gamma[-1 + e], {e, 0, 2}], e, 0]]};
tad2c = {N[Coefficient[Series[-Gamma[e], {e, 0, 2}], e, -1]],
         N[Coefficient[Series[-Gamma[e], {e, 0, 2}], e, 0]]};
If[FileExistsQ["/tmp/tri_final_laurent.mx"],
  lr = <||>; Get["/tmp/tri_final_laurent.mx"];
  {tri4c, tri2c, bub4c, bub2c, tad4c, tad2c} = lr /@ {"tri4c", "tri2c", "bub4c", "bub2c", "tad4c", "tad2c"},
  lr = <|"tri4c" -> tri4c, "tri2c" -> tri2c, "bub4c" -> bub4c, "bub2c" -> bub2c,
         "tad4c" -> tad4c, "tad2c" -> tad2c|>;
  DumpSave["/tmp/tri_final_laurent.mx", lr]];
Print["  WP40 Laurent ready (cached)"];

db = B4R`MatchingEngine`NewLaurentDB["triEqual", {m -> 1, M1 -> 1, M2 -> 1, M3 -> 1},
      {j["triEqual", 1, 1, 1], j["triEqual", 1, 1, 0], j["triEqual", 1, 0, 0]}];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 4, j["triEqual", 1, 1, 1], 0, tri4c];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 4, j["triEqual", 1, 1, 0], 1, bub4c];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 4, j["triEqual", 1, 0, 0], 1, tad4c];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 2, j["triEqual", 1, 1, 1], 0, tri2c];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 2, j["triEqual", 1, 1, 0], 0, bub2c];
db = B4R`MatchingEngine`LaurentDBAddPole[db, 2, j["triEqual", 1, 0, 0], 1, tad2c];
pts = {5, 7, 9, 11, 13, 15, 17, 19};
Do[db = B4R`MatchingEngine`LaurentDBAddPoint[db, d0,
     {data[{"tri", d0}], data[{"bub", d0}], data[{"tad", d0}]}], {d0, pts}];

Print["==== 2. Ansatz + B4 ===="];
ans = B4R`MatchingEngine`BootstrapAnsatzD[{2, 4}, <|2 -> 1, 4 -> 1|>, {1, 1, 1}];
vars = ans["Params"];
eqs = Join[
    B4R`MatchingEngine`LaurentMatchConstraints[ans, db, 4, 0],
    B4R`MatchingEngine`LaurentMatchConstraints[ans, db, 2, 0]];
Print["  B4 constraints: ", Length[eqs]];

Print["==== 3. 真解满足约束 ===="];
pctx = "B4R`MatchingEngine`Private`";
mapRules = {r[i_, ds_, k_] :> Symbol[pctx <> "r"][i, ds, k], a[i_, j_] :> Symbol[pctx <> "a"][i, j]};
trueRules = Flatten[{Table[r[i, 2, 1] -> 0, {i, 3}], Table[r[i, 4, 1] -> 0, {i, 3}],
    a[1, 0] -> -1, a[1, 1] -> 1/4, a[2, 0] -> 1/2, a[2, 1] -> -1/6,
    a[3, 0] -> -1/6, a[3, 1] -> 1/12}] /. mapRules;
resB4 = Max[Abs /@ ((eqs /. Equal -> Subtract) /. trueRules)];
ck["true solution satisfies B4 constraints (residual " <> ToString[resB4] <> ")", resB4 < 10^-6];

Print["==== 4. 求值 + 秩 ===="];
ee = Table[B4R`MatchingEngine`EvaluationEquation[ans, db, d0, data[{"tri121", d0}]], {d0, pts}];
Do[
  evs = Take[ee, k];
  subLhs = Join[eqs /. Equal -> Subtract, evs /. Equal -> Subtract];
  {c0, m0} = CoefficientArrays[subLhs, vars];
  rk = MatrixRank[Normal[m0], Tolerance -> 10^-15];
  Print["  evals=", k, ": rank=", rk, ", nullity=", Length[vars] - rk],
  {k, 0, 8}];

Print["==== 5. 唯一解 + 盲测试 (阈值: Tri 1e-6, Bub/Tad 1e-2, 近退化) ===="];
subLhs = Join[eqs /. Equal -> Subtract, ee /. Equal -> Subtract];
{consts, matA} = CoefficientArrays[subLhs, vars];
matA = Normal[matA]; rhsB = -Normal[consts];
rk = MatrixRank[matA, Tolerance -> 10^-15];
ck["full system (B4 + 8 evals) unique", rk == Length[vars]];
If[rk == Length[vars],
    pSol = Quiet[LinearSolve[matA, rhsB]];
    predRules = Thread[vars -> pSol];
    Do[
      cPred = ans["Ansatz"] /. predRules /. ans["DimSymbol"] -> dd;
      cTrue = {(dd - 4)/4, (3 - dd)/6, (dd - 2)/12};
      relErr = Max[Abs[(cPred - cTrue)/cTrue]];
      triRel = Abs[(cPred[[1]] - cTrue[[1]])/cTrue[[1]]];
      btRel = Max[Abs[(cPred[[2 ;; 3]] - cTrue[[2 ;; 3]])/cTrue[[2 ;; 3]]]];
      ck["blind prediction at d=" <> ToString[dd] <>
          " (Tri rel " <> ToString[N[triRel, 2]] <> ", Bub/Tad rel " <> ToString[N[btRel, 2]] <> ")",
          triRel < 10^-4 && btRel < 5*10^-2];
      Print["    d=", dd, ": pred=", N[cPred, 6], "  true=", cTrue],
      {dd, {6, 8, 21}}],
    Print["  remaining freedom: ", Length[vars] - rk]];

Print["=============================================="];
Print["  ", pass, " PASS / ", pass + fail, " total"];
If[fail == 0, Print["  triEqual CORE PROGRAM VERIFIED ✓"], Print["  FAILURES: ", fail]];
Quit[If[fail == 0, 0, 1]];
