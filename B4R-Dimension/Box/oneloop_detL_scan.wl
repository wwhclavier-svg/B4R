(* oneloop_detL_scan.wl — 多个 1L 家族: det L 有限处是否有零点? *)
(* 2026-08-14: 检验 "闭合族 det R 为 d-多项式 => det L 无有限零点" 的普适性 *)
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

fams = {
  {"bub00", {s -> 3}},
  {"bub10", {s -> 3, msq -> 1}},
  {"bub11", {s -> 3, msq -> 1}},
  {"bub0", {s -> 3}},
  {"bub1", {s -> 3, m -> 1}},
  {"bubEqual", {s -> 3, m1 -> 1}},
  {"triEqual", {s -> 3, m1 -> 1}},
  {"box", {M1 -> 1, M2 -> 2, M3 -> 3, M4 -> 4, s -> 6, t -> 7, m1 -> 0, m2 -> 0, m3 -> 0, m4 -> 0}}
};

Print["### 1L 家族 det L 有限零点扫描 ###"];
Do[
  fam = fams[[fi, 1]]; kin = fams[[fi, 2]];
  Print["\n===== ", fam, "  kin ", kin, " ====="];
  top = Topology[fam, kin];
  (* masters: corner 约化 *)
  npd = Length[Propagators[top]];
  corners = Select[Tuples[{0, 1}, npd], Total[#] >= 1 &];
  targs = j[fam, Sequence @@ #] & /@ corners;
  t0 = AbsoluteTime[];
  res = TimeConstrained[BladeReduce[top, targs, "Numeric" -> kin], 1800, $Aborted];
  If[res === $Aborted || !AssociationQ[res] || !KeyExistsQ[res, "Rules"],
    Print["  master discovery FAILED"]; Continue[]];
  masters = res["Masters"];
  Print["  masters: ", Length[masters], "  (", Round[AbsoluteTime[] - t0], " s)"];
  seeds = Rest /@ (List @@ # & /@ masters);
  (* DRR *)
  drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 3600, $Aborted];
  If[drR === $Aborted || !AssociationQ[drR] || !KeyExistsQ[drR, "CMatrix"],
    Print["  raising FAILED"]; Continue[]];
  CM = drR["CMatrix"] /. normD;
  drL = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Lowering", Method -> "Blade"], 3600, $Aborted];
  If[drL === $Aborted || !AssociationQ[drL] || !KeyExistsQ[drL, "CMatrix"],
    Print["  lowering FAILED"]; Continue[]];
  LM = drL["CMatrix"] /. normD;
  n = Length[masters];
  Print["  dims: ", Dimensions[CM], " / ", Dimensions[LM]];
  (* 闭合 *)
  Id = IdentityMatrix[n];
  Pn = N[(CM /. kin /. d -> 7 + 2) . (LM /. kin /. d -> 7) - Id];
  Qn = N[(LM /. kin /. d -> 7 - 2) . (CM /. kin /. d -> 7) - Id];
  Print["  闭合 d=7: ||C(9)L(7)-I||=", Max[Abs[Pn]], "  ||L(5)C(7)-I||=", Max[Abs[Qn]]];
  (* det *)
  cm = CM /. kin; lm = LM /. kin;
  dtC = TimeConstrained[Together[Det[Map[Together, cm, {2}]]], 600, $Aborted];
  dtL = TimeConstrained[Together[Det[Map[Together, lm, {2}]]], 600, $Aborted];
  If[dtC =!= $Aborted && dtL =!= $Aborted,
    Print["  det C: num=", Factor[Numerator[dtC]], "  den=", Factor[Denominator[dtC]]];
    Print["  det L: num=", Factor[Numerator[dtL]], "  den=", Factor[Denominator[dtL]]];
    Print["  det C 零点: ", numRoots[Numerator[dtC], d], "  d-极点: ", numRoots[Denominator[dtC], d]];
    Print["  det L 零点: ", numRoots[Numerator[dtL], d], "  d-极点: ", numRoots[Denominator[dtL], d]],
    Print["  det TIMEOUT/FAILED"]];
  DumpSave[StringJoin["oneloop_", fam, "_drr.mx"], {CM, LM, masters}],
  {fi, Length[fams]}];

Print["\nDONE"];
