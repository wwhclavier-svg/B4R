(* BOX (1-loop 4点): 检验 lowering/raising DRR 闭合 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];

num = {m1 -> 1, m2 -> 2, m3 -> 3, m4 -> 4, M1 -> 1, M2 -> 2, M3 -> 3, M4 -> 4, s -> 5, t -> 6};
top = Topology["BOX", num];
fam = "BOX";
cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];

(* 完整主积分基 *)
corners = Select[Tuples[{0,1},4], Total[#] >= 1 &];
targets = j[fam, Sequence @@ #] & /@ corners;
res = BladeReduce[top, targets, "Numeric" -> num];
If[!AssociationQ[res] || !KeyExistsQ[res,"Rules"], Print["FAIL masters: ", res]; Quit[]];
masters = res["Masters"];
Print["Masters (", Length[masters], "): ", cleanName /@ masters];
seeds = Rest /@ (List @@ # & /@ masters);

drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
drL = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Lowering", Method -> "Blade"], 7200, $Aborted];
If[!AssociationQ[drR] || !KeyExistsQ[drR,"CMatrix"], Print["FAIL raising: ", drR]; Quit[]];
If[!AssociationQ[drL] || !KeyExistsQ[drL,"CMatrix"], Print["FAIL lowering: ", drL]; Quit[]];

Cd = drR["CMatrix"] /. FIDev`FIDRR`Private`d -> d;
Ld = drL["CMatrix"] /. FIDev`FIDRR`Private`d -> d;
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
DumpSave["box_drr_close.mx", {Cd, Ld, masters, drR, drL}];
Print["\nSaved box_drr_close.mx"];
Print["DONE"];
