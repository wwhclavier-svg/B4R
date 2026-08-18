(* ============================================================ *)
(* sr212_bootstrap_trackA.wl — 对偶差分方程 bootstrap            *)
(* SR212m3 rank-3 极点目标 (M=3 ISP 基)                          *)
(* 输入: /mnt/h/work/tmp/sr212_stage0.mx {R3, pm, kin, dZeros, rulesJ} *)
(* 输出: /mnt/h/work/tmp/sr212_trackA.mx + 打印验证报告           *)
(* 核心: 恒等式 c_nu(d-2) . R3(d) = Sum_alpha U_alpha(nu) c_{nu+alpha}(d) *)
(* 未知: c_nu = a (常数向量, deg=dot=0)                            *)
(*            + Sum_p Sum_{j in ker R3(p+2)^T} A_{p,j} u_{p,j}/(d-p) *)
(* 伙伴 c_{nu+alpha} 用真值 (rulesJ); 非齐次线性系统, 精确求解      *)
(* 运行 (WSL, 勿用 LD_PRELOAD):                                   *)
(*   wolframscript -script sr212_bootstrap_trackA.wl              *)
(* ============================================================ *)
Get["/mnt/h/work/tmp/sr212_stage0.mx"];

fam = "SR212m3";
kin = kin;
pm = pm;                            (* stage0.mx 存的是 pm (3-master 列表) *)
R3 = R3; dZeros = dZeros; rulesJ = rulesJ;
If[!AssociationQ[rulesJ] || !MatrixQ[R3] || Length[R3] != 3,
  Print["[setup] stage0 data missing/bad"]; Quit[]];

coeff3[nu_List] := Module[{tgt = "j"[fam, Sequence @@ nu], pos, expr},
  pos = First[FirstPosition[pm, tgt, {0}]];
  If[pos > 0, Return[UnitVector[3, pos]]];
  If[!KeyExistsQ[rulesJ, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesJ[tgt], m]], {m, pm}]];
ushifts = {{1,0,1,0,0}, {1,0,0,1,0}, {0,1,1,0,0}, {0,1,0,1,0},
           {1,0,0,0,1}, {0,1,0,0,1}, {0,0,1,0,1}, {0,0,0,1,1}};
suppOK[sh_, nu_] := And @@ MapThread[If[#1 === 0, True, #2 =!= 0] &, {sh, nu}];
uTerms[nu0_] := Module[{out = {}},
  Do[If[suppOK[sh, nu0],
      AppendTo[out, {Times @@ MapThread[If[#1 === 0, 1, #2] &, {sh, nu0}], nu0 + sh}]],
    {sh, ushifts}];
  out];

(* ---- 1. 锚点数据: 候选极点 p = det R3 零点 - 2, 方向 = ker R3(p+2)^T 全基 ---- *)
Print["== anchors =="];
cand = {0, 2/3, -2/3, 1};
dirs = {};                       (* dirs[[ip]] = 核基向量列表 (每个 3-向量) *)
Do[
  R0 = Together[R3 /. d -> (p + 2)];
  nul = Quiet[Rationalize[NullSpace[Transpose[R0]], 0]];
  Print["  p=", p, " (sp=", p + 2, "): nullity=", Length[nul],
    If[nul === {}, "", "  basis=" <> ToString[nul]]];
  If[nul === {}, Print["  ⚠ 无核方向 — 该候选极点不可入 ansatz"]; Quit[]];
  AppendTo[dirs, nul],
  {p, cand}];
nPole = Length[cand];
nP = Total[Length /@ dirs];      (* 每目标极点方向参数总数 *)
Print["  det R3 zeros: ", dZeros, "  总方向参数/目标: ", nP];

(* ---- 2. 采样点 (避开一切奇点) ---- *)
badD = DeleteDuplicates[Join[dZeros, cand, cand + 2, cand - 2,
  Flatten[Quiet[If[FreeQ[Denominator[Together[#]], d], {},
          x /. Solve[Denominator[Together[#]] == 0, x]]] & /@ (Flatten[R3] /. d -> x)]]];
samp0 = Table[17/5 + k*4/5, {k, 0, 9}] // Rationalize;
samp = Select[samp0, !MemberQ[badD, #] && !MemberQ[badD, # - 2] &];
Print["\n== sampling ==\n  excluded: ", badD, "\n  samples d: ", samp];
If[Length[samp] < 6, Print["  TOO FEW samples"]; Quit[]];

(* ---- 3. 未知参数与方程组装 ---- *)
V = {{1, -3, 1, 0, 1}, {1, 0, 1, -3, 1}, {1, -2, 1, -1, 1}, {1, -1, 1, -2, 1}};
nA = 3;
nUnk = Length[V] * (nA + nP);
M = {}; b = {};
Do[
  nu = V[[iv]];
  base = (iv - 1) * (nA + nP);
  rhsD = Sum[ut[[1]] * coeff3[ut[[2]]], {ut, uTerms[nu]}];
  If[MemberQ[rhsD, _Missing, Infinity], Print["  MISSING partner for ", nu]; Continue[]];
  Do[
    d0 = sd;
    r3d = Together[R3 /. d -> d0];
    rhs = Together[rhsD /. d -> d0];
    Do[
      row = ConstantArray[0, nUnk];
      Do[row[[base + k]] = r3d[[k, comp]], {k, 3}];
      off = 0;
      Do[
        Do[
          u = dirs[[ip, j]];
          row[[base + nA + off + j]] = Sum[u[[k]] * r3d[[k, comp]], {k, 3}] / (d0 - 2 - cand[[ip]]),
        {j, Length[dirs[[ip]]]}];
        off += Length[dirs[[ip]]],
      {ip, nPole}];
      AppendTo[M, row]; AppendTo[b, rhs[[comp]]],
      {comp, 3}],
    {sd, samp}],
  {iv, Length[V]}];
Print["\n== linear system ==\n  M: ", Dimensions[M], "  unknowns: ", nUnk];
Print["  rank(M): ", MatrixRank[M], " / ", nUnk];

(* ---- 4. 求解 (精确法: 正规方程; 数值法备用) ---- *)
sol = Quiet[LinearSolve[Transpose[M] . M, Transpose[M] . b]];
If[Head[sol] =!= List,
  Print["  normal equations singular — LeastSquares(50 digits)"];
  sol = LeastSquares[N[M, 50], N[b, 50]]];
Print["  residual ||M x - b||: ", Norm[M . sol - b]];

(* ---- 5. 重构与验证 ---- *)
poleOffset[ip_] := Sum[Length[dirs[[ip0]]], {ip0, 1, ip - 1}];
recov[nu_] := Module[{pos, base, c, off},
  pos = FirstPosition[V, nu][[1]];
  base = (pos - 1) * (nA + nP);
  c = Take[sol, {base + 1, base + nA}];
  Do[
    off = poleOffset[ip];
    Do[
      u = dirs[[ip, j]];
      c = c + sol[[base + nA + off + j]] * u / (d - cand[[ip]]),
      {j, Length[dirs[[ip]]]}],
    {ip, nPole}];
  Together[Rationalize[Chop[c, 10^-8]]]];
poleResidue[nu_, ip_] := Module[{pos, base, off, r},
  pos = FirstPosition[V, nu][[1]];
  base = (pos - 1) * (nA + nP);
  off = poleOffset[ip];
  r = Sum[sol[[base + nA + off + j]] * dirs[[ip, j]], {j, Length[dirs[[ip]]]}];
  Together[Rationalize[Chop[r, 10^-8]]]];

Print["\n== reconstruction vs truth =="];
maxErr = 0;
Do[
  nu = V[[iv]];
  cHat = recov[nu];
  cTrue = coeff3[nu];
  err = Max[Abs[N[cHat, 30] - N[cTrue, 30]]];
  maxErr = Max[maxErr, err];
  Print["  ", nu, ": err(d=17/5) = ", N[err, 6],
    "\n      recovered: ", N[cHat, 8],
    "\n      truth:     ", N[cTrue, 8]];
  Do[
    p = cand[[ip]];
    resF = poleResidue[nu, ip];
    resT = Quiet[Limit[(d - p) cTrue, d -> p]];
    If[FreeQ[resT, Indeterminate | ComplexInfinity | DirectedInfinity],
      Print["      pole p=", p, ": fit res = ", N[resF, 6],
        "  truth res = ", N[resT, 6],
        "  err = ", N[Norm[N[resF, 30] - N[resT, 30]], 6]]],
    {ip, nPole}],
  {iv, Length[V]}];
Print["\n  MAX reconstruction error: ", N[maxErr, 8]];

(* ---- 6. 直接符号解诊断: c_nu(d-2) = rhs . R3^{-1} 的极点 ---- *)
Print["\n== direct solve poles (rhs . R3^{-1}) =="];
Do[
  nu = V[[iv]];
  rhsD = Sum[ut[[1]] * coeff3[ut[[2]]], {ut, uTerms[nu]}];
  cDirect = Together[rhsD . Inverse[R3]] /. d -> (d + 2);
  Print["  ", nu, ": c[1] den = ", Factor[Denominator[cDirect[[1]]]],
    "   num = ", Factor[Numerator[cDirect[[1]]]]];
  pol = DeleteDuplicates[Flatten[
    Quiet[If[FreeQ[Denominator[#], d], {},
          d /. Solve[Denominator[#] == 0, d]]] & /@ cDirect]];
  Print["  ", nu, ": poles = ", Sort[pol],
    "   (candidate set: ", Sort[cand], ")"],
  {iv, Length[V]}];

DumpSave["/mnt/h/work/tmp/sr212_trackA.mx", {V, cand, dirs, samp, sol, M, b}];
Print["\n[trackA] SAVED /mnt/h/work/tmp/sr212_trackA.mx"];
Print["[trackA] ALL DONE"];
