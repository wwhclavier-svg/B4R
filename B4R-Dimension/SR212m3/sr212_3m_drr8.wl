(* 8-master 完整基 raising DRR *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];
masters = {
  j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]
};
seeds = Rest /@ (List @@ # & /@ masters);
Print["Input masters (", Length[masters], ")"];
dr = TimeConstrained[DimensionalRecurrence[Topology["SR212m3"], fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[dr === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[dr] || !KeyExistsQ[dr, "CMatrix"], Print["Failed: ", dr]; Quit[]];
CM = dr["CMatrix"]; effM = dr["BladeMasters"];
Print["CMatrix dims: ", Dimensions[CM]];
Print["Output masters: ", Length[effM]];
If[Length[effM] != Length[masters], Print["WARNING: still not closed. extra = ", cleanName /@ Complement[effM, masters]]];
DumpSave["sr212_3m_drr8.mx", {CM, masters, effM, dr}];
Print["Saved sr212_3m_drr8.mx"];
Print["DONE"];
