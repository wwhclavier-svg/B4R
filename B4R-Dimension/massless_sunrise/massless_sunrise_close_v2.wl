(* massless_sunrise_close_v2.wl — 修复后 FIDev: 无质量 sunrise L=2 DRR 闭合重估 *)
(* 2026-08-14: TODO3 — 旧 2/3 对角残差可能随 SortBy 修复消失, 重跑闭合检查 *)
Off[General::shdw];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];

num = {m1 -> 0, m2 -> 0, m3 -> 0, m4 -> 0, m5 -> 0, s -> 3/2};
top = Topology["SR212", num];
fam = "SR212";
cleanName[m_ /; Head[m] === "j"] := "j"[fam, Sequence @@ Drop[List @@ m, 1]];
normD = {x_Symbol /; SymbolName[x] === "d" :> d};

corners = Select[Tuples[{0,1},5], Total[#] >= 1 &];
targets = "j"[fam, Sequence @@ #] & /@ corners;
res = BladeReduce[top, targets, "Numeric" -> num];
If[!AssociationQ[res] || !KeyExistsQ[res,"Rules"], Print["FAIL masters: ", res]; Quit[]];
masters = res["Masters"];
Print["Masters (", Length[masters], "): ", cleanName /@ masters];
seeds = Rest /@ (List @@ # & /@ masters);

drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
drL = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Lowering", Method -> "Blade"], 7200, $Aborted];
If[!AssociationQ[drR] || !KeyExistsQ[drR,"RaisingDRRMatrix"], Print["FAIL raising: ", drR]; Quit[]];
If[!AssociationQ[drL] || !KeyExistsQ[drL,"LoweringDRRMatrix"], Print["FAIL lowering: ", drL]; Quit[]];

Cd = drR["RaisingDRRMatrix"] /. normD;
Ld = drL["LoweringDRRMatrix"] /. normD;
effR = drR["BladeMasters"]; effL = drL["BladeMasters"];
Print["Raising C dims: ", Dimensions[Cd], "  masters: ", Length[effR]];
Print["Lowering L dims: ", Dimensions[Ld], "  masters: ", Length[effL]];
Cd = Cd /. num; Ld = Ld /. num;

n = Length[masters];
Id = IdentityMatrix[n];
P = Together[(Cd /. d -> d + 2) . Ld - Id];
Q = Together[(Ld /. d -> d - 2) . Cd - Id];
Print["\n=== C(d+2)L(d) - I ==="];
Print["  全零? ", Simplify[P == ConstantArray[0, {n, n}]], "   对角: ", Diagonal[P]];
Print["  行 1 非对角: ", DeleteCases[Flatten[P[[1]]], 0]];
Print["=== L(d-2)C(d) - I ==="];
Print["  全零? ", Simplify[Q == ConstantArray[0, {n, n}]], "   对角: ", Diagonal[Q]];

(* 数值逐 d 检查 *)
Do[
  Print["d=", d0, ": ||C(d+2)L(d)-I||=", N[Max[Abs[(Cd /. d -> d0 + 2) . (Ld /. d -> d0) - Id]]],
    "  ||L(d-2)C(d)-I||=", N[Max[Abs[(Ld /. d -> d0 - 2) . (Cd /. d -> d0) - Id]]]],
  {d0, {5, 6, 7, 11/2}}];

(* 香蕉 corner 块 (M1) 的显式递推比值 *)
Print["\n=== banana corner M1 显式递推 (与 2/3 残差定位) ==="];
Print["  C[1,1](d) = ", Together[Cd[[1,1]]]];
Print["  L[1,1](d) = ", Together[Ld[[1,1]]]];
Print["  C[1,1](d+2)*L[1,1](d) = ", Together[(Cd[[1,1]] /. d -> d + 2) Ld[[1,1]]]];
Print["  L[1,1](d-2)*C[1,1](d) = ", Together[(Ld[[1,1]] /. d -> d - 2) Cd[[1,1]]]];

DumpSave["massless_sunrise_close_v2.mx", {Cd, Ld, masters, drR, drL}];
Print["\nSaved massless_sunrise_close_v2.mx"];
Print["DONE"];
