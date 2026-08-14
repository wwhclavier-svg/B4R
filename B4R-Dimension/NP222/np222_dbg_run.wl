(* 重跑 NP222 raising 验证 blRes 行序 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];
kin = {s -> 3, s2 -> 1, msq -> 1};
top = Topology["NP222", kin];
fam = "NP222";
corners = Select[Tuples[{0, 1}, 7], Total[#] >= 1 &];
res = TimeConstrained[BladeReduce[top, j[fam, Sequence @@ #] & /@ corners, "Numeric" -> kin], 1800, $Aborted];
masters = res["Masters"];
seeds = Rest /@ (List @@ # & /@ masters);
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[drR === $Aborted || !AssociationQ[drR], Print["raising FAILED"]; Quit[]];
Print["DONE"];
Quit[];
