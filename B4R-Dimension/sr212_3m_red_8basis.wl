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
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};
targets = {j[fam,1,-3,1,0,1], j[fam,1,0,1,-3,1], j[fam,1,-2,1,-1,1], j[fam,1,-1,1,-2,1],
  j[fam,2,-1,1,0,1], j[fam,3,-1,1,0,1]};
res = TimeConstrained[BladeReduce[Topology["SR212m3"], targets, masters, "Numeric" -> {}], 7200, $Aborted];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res] || !KeyExistsQ[res,"Rules"], Print["Failed: ", res]; Quit[]];
rulesA = Association[res["Rules"]];
DumpSave["sr212_3m_red_8basis.mx", {rulesA, masters, targets}];
Print["REDUCTION OK; saved."];
