(* oneloop_polezero.wl — 1L 家族: 约化系数 d-极点 vs det R 零点的对应 (pole-chain 验证) *)
(* 2026-08-14: 有意义的验证 — 系数极点的 recursion 类 (detR 零点闭包+吸收) vs Gamma 输入类 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];

normD = {x_Symbol /; SymbolName[x] === "d" :> d};
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly]; roots = {};
  Do[fac = fl[[i, 1]]; If[FreeQ[fac, var], Continue[]];
    sol = Quiet[Solve[fac == 0, var]];
    If[Length[sol] > 0, root = var /. First[sol]; If[NumericQ[root], AppendTo[roots, root]]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

(* 每个家族: {fam, kin, 目标生成} *)
runFam[fam_, kin_, tgGen_] := Module[{top, masters, seeds, drR, CM, res, r6, tg6,
  dtC, detZero, cvec, poles, closure, d0, rv, ann, expr, cmk, k, pi},
  Print["\n===== ", fam, " ====="];
  top = Topology[fam, kin];
  npd = Length[Propagators[top]];
  corners = Select[Tuples[{0, 1}, npd], Total[#] >= 1 &];
  res = TimeConstrained[BladeReduce[top, j[fam, Sequence @@ #] & /@ corners, "Numeric" -> kin], 1800, $Aborted];
  If[res === $Aborted || !AssociationQ[res] || !KeyExistsQ[res, "Rules"], Print["  masters FAILED"]; Return[]];
  masters = res["Masters"];
  Print["  masters: ", Length[masters]];
  seeds = Rest /@ (List @@ # & /@ masters);
  drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 3600, $Aborted];
  If[drR === $Aborted || !AssociationQ[drR] || !KeyExistsQ[drR, "CMatrix"], Print["  DRR FAILED"]; Return[]];
  CM = drR["CMatrix"] /. normD;
  cmk = CM /. kin;
  dtC = TimeConstrained[Together[Det[Map[Together, cmk, {2}]]], 600, $Aborted];
  If[dtC === $Aborted, Print["  det TIMEOUT"]; Return[]];
  detZero = numRoots[Numerator[dtC], d];
  Print["  det R 零点: ", detZero, "   (det L 极点 = 零点-2: ", detZero - 2, ")"];
  (* 目标约化 *)
  tg6 = tgGen[npd];
  res6 = TimeConstrained[BladeReduce[top, tg6, masters, "Numeric" -> kin], 5400, $Aborted];
  If[res6 === $Aborted || !AssociationQ[res6] || !KeyExistsQ[res6, "Rules"], Print["  target reduction FAILED"]; Return[]];
  r6 = Association[res6["Rules"]];
  closure = DeleteDuplicates[Flatten[Table[z - 2 j, {z, detZero}, {j, 0, 3}]]];
  Print["  detR零点 2Z-闭包: ", closure];
  Do[
    t6 = tg6[[k]];
    If[!KeyExistsQ[r6, t6], Continue[]];
    expr = r6[t6];
    cvec = Table[Together[Coefficient[expr, m]], {m, masters}] /. kin /. $d -> d;
    poles = DeleteDuplicates[Flatten[numRoots[Denominator[#], d] & /@ cvec]];
    Print["  target ", ToString[Rest[List @@ t6], InputForm], "  系数 d-极点: ",
      If[poles === {}, "-", ToString[poles, InputForm]],
      "   ⊆ detR闭包? ", SubsetQ[closure, poles],
      "   闭包外(Γ输入类): ", If[poles === {}, "-", ToString[Complement[poles, closure], InputForm]]];
    Do[
      d0 = poles[[pi]];
      rv = Together[(d - d0)*cvec] /. d -> d0;
      If[FreeQ[rv, ComplexInfinity | Indeterminate | DirectedInfinity],
        ann = Together[rv . (cmk /. d -> d0 + 2)];
        Print["      d0=", d0, "  ||Res.R(d0+2)|| = ", N[Max[Abs[ann]]],
          "  吸收? ", N[Max[Abs[ann]]] < 10^-6],
        Print["      d0=", d0, "  高阶极点"]],
      {pi, Length[poles]}],
    {k, Length[tg6]}];
];

(* triEqual: 三角高 dot *)
triTg[npd_] := j["triEqual", Sequence @@ #] & /@ {
  {2, 1, 1}, {1, 2, 1}, {1, 1, 2}, {3, 1, 1}, {2, 2, 1}, {1, 1, 3}, {4, 1, 1}, {1, 1, 4}};
(* bubEqual: 泡泡高 dot *)
bubTg[npd_] := j["bubEqual", Sequence @@ #] & /@ {{1, 2}, {1, 3}, {2, 1}, {3, 1}, {1, 4}, {4, 1}};
(* BOX: 盒高 dot *)
boxTg[npd_] := j["BOX", Sequence @@ #] & /@ {
  {2, 1, 1, 1}, {1, 2, 1, 1}, {1, 1, 1, 2}, {3, 1, 1, 1}, {2, 2, 1, 1}, {1, 1, 1, 3}};

runFam["triEqual", {s -> 3, m1 -> 1}, triTg];
runFam["bubEqual", {s -> 3, m1 -> 1}, bubTg];
runFam["BOX", {m1 -> 1, m2 -> 2, m3 -> 3, m4 -> 4, M1 -> 1, M2 -> 2, M3 -> 3, M4 -> 4, s -> 5, t -> 6}, boxTg];

Print["\nDONE"];
