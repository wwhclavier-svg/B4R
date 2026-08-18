(* 无质量 sunrise (SR212, m=0): 检验 lowering/raising DRR 闭合 *)
Off[General::shdw];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];

num = {m1 -> 0, m2 -> 0, m3 -> 0, m4 -> 0, m5 -> 0, s -> 3/2};
top = Topology["SR212", num];
fam = "SR212";
cleanName[m_ /; Head[m] === "j"] := "j"[fam, Sequence @@ Drop[List @@ m, 1]];

(* 完整主积分基 *)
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

Cd = drR["RaisingDRRMatrix"] /. "d" -> d;
Ld = drL["LoweringDRRMatrix"] /. "d" -> d;
effR = drR["BladeMasters"]; effL = drL["BladeMasters"];
Print["Raising C dims: ", Dimensions[Cd], "  masters: ", Length[effR]];
Print["Lowering L dims: ", Dimensions[Ld], "  masters: ", Length[effL]];
Cd = Cd /. num; Ld = Ld /. num;

Id = IdentityMatrix[Length[masters]];
P = Together[(Cd /. d -> d + 2) . Ld - Id];
Q = Together[(Ld /. d -> d - 2) . Cd - Id];
Print["\n=== C(d+2)L(d) - I ==="];
Print["  zero? ", Simplify[P == 0], "   MaxAbs=", Max[Abs[Cases[Flatten[P], _Integer, Infinity]] /. {} -> 0]];
Print["=== L(d-2)C(d) - I ==="];
Print["  zero? ", Simplify[Q == 0], "   MaxAbs=", Max[Abs[Cases[Flatten[Q], _Integer, Infinity]] /. {} -> 0]];
Do[
  Print["d=", d0, ": ||C(d+2)L(d)-I||=", N[Max[Abs[(Cd /. d -> d0 + 2) . (Ld /. d -> d0) - Id]]],
    "  ||L(d-2)C(d)-I||=", N[Max[Abs[(Ld /. d -> d0 - 2) . (Cd /. d -> d0) - Id]]]],
  {d0, {5, 6, 7, 11/2}}];
DumpSave["massless_sunrise_close.mx", {Cd, Ld, masters, drR, drL}];
Print["\nSaved massless_sunrise_close.mx"];
Print["DONE"];
