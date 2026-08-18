Get["Common.wl"];



masters = {"j"[fam,1,0,1,0,0], "j"[fam,1,1,1,0,0], "j"[fam,0,1,0,1,1], "j"[fam,0,1,-1,1,1],
  "j"[fam,1,0,1,0,1], "j"[fam,1,-1,1,-1,1], "j"[fam,1,1,1,1,0], "j"[fam,1,1,1,1,1]};
targets = {"j"[fam,1,-3,1,0,1], "j"[fam,1,0,1,-3,1], "j"[fam,1,-2,1,-1,1], "j"[fam,1,-1,1,-2,1],
  "j"[fam,2,-1,1,0,1], "j"[fam,3,-1,1,0,1]};
res = TimeConstrained[BladeReduce[Topology["SR212m3"], targets, masters, "Numeric" -> {}], 7200, $Aborted];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res] || !KeyExistsQ[res,"Rules"], Print["Failed: ", res]; Quit[]];
rulesA = Association[res["Rules"]];
DumpSave["sr212_3m_red_8basis.mx", {rulesA, masters, targets}];
Print["REDUCTION OK; saved."];
