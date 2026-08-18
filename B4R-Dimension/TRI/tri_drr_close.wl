(* TRI (1-loop 3点): 检验 lowering/raising DRR 闭合 *)
Off[General::shdw];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];

num = {m1 -> 1, m2 -> 2, m3 -> 3, M1 -> 4, M2 -> 5, M3 -> 6};
top = Topology["TRI", num];
fam = "TRI";
cleanName[m_ /; Head[m] === "j"] := "j"[fam, Sequence @@ Drop[List @@ m, 1]];

(* 完整主积分基: 约化所有 corner *)
corners = Select[Tuples[{0,1},3], Total[#] >= 1 &];
targets = "j"[fam, Sequence @@ #] & /@ corners;
res = BladeReduce[top, targets, "Numeric" -> num];
If[!AssociationQ[res] || !KeyExistsQ[res,"Rules"], Print["FAIL masters"]; Quit[]];
masters = res["Masters"];
Print["Masters (", Length[masters], "): ", cleanName /@ masters];
seeds = Rest /@ (List @@ # & /@ masters);

(* raising & lowering *)
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
drL = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Lowering", Method -> "Blade"], 7200, $Aborted];
If[!AssociationQ[drR] || !KeyExistsQ[drR,"RaisingDRRMatrix"], Print["FAIL raising"]; Quit[]];
If[!AssociationQ[drL] || !KeyExistsQ[drL,"LoweringDRRMatrix"], Print["FAIL lowering"]; Quit[]];

Cd = drR["RaisingDRRMatrix"] /. "d" -> d;
Ld = drL["LoweringDRRMatrix"] /. "d" -> d;
effR = drR["BladeMasters"]; effL = drL["BladeMasters"];
Print["Raising C dims: ", Dimensions[Cd], "  masters: ", Length[effR]];
Print["Lowering L dims: ", Dimensions[Ld], "  masters: ", Length[effL]];
If[Length[effR] != Length[masters] || Length[effL] != Length[masters],
  Print["WARNING: 基不完备 (需更多 master)"]];
Cd = Cd /. num; Ld = Ld /. num;

(* 闭合检查: C(d+2)L(d) 与 L(d-2)C(d) *)
Id = IdentityMatrix[Length[masters]];
P = Together[(Cd /. d -> d + 2) . Ld - Id];
Q = Together[(Ld /. d -> d - 2) . Cd - Id];
Print["\n=== C(d+2)L(d) - I ==="];
Print["  zero? ", Simplify[P == 0], "   MaxAbs=", Max[Abs[Cases[Flatten[P], _Integer, Infinity]] /. {} -> 0]];
Print["=== L(d-2)C(d) - I ==="];
Print["  zero? ", Simplify[Q == 0], "   MaxAbs=", Max[Abs[Cases[Flatten[Q], _Integer, Infinity]] /. {} -> 0]];

(* 若不等, 数值核对 *)
Do[
  Print["d=", d0, ": ||C(d+2)L(d)-I||=", N[Max[Abs[(Cd /. d -> d0 + 2) . (Ld /. d -> d0) - Id]]],
    "  ||L(d-2)C(d)-I||=", N[Max[Abs[(Ld /. d -> d0 - 2) . (Cd /. d -> d0) - Id]]]],
  {d0, {5, 6, 7, 11/2}}];
DumpSave["tri_drr_close.mx", {Cd, Ld, masters, drR, drL}];
Print["\nSaved tri_drr_close.mx"];
Print["DONE"];
