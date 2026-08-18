(* 8-master 完整基 raising DRR *)
Get["Common.wl"];



masters = {
  "j"[fam,1,0,1,0,0], "j"[fam,1,1,1,0,0], "j"[fam,0,1,0,1,1], "j"[fam,0,1,-1,1,1],
  "j"[fam,1,0,1,0,1], "j"[fam,1,-1,1,-1,1], "j"[fam,1,1,1,1,0], "j"[fam,1,1,1,1,1]
};
seeds = Rest /@ (List @@ # & /@ masters);
Print["Input masters (", Length[masters], ")"];
dr = TimeConstrained[DimensionalRecurrence[Topology["SR212m3"], fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[dr === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[dr] || !KeyExistsQ[dr, "RaisingDRRMatrix"], Print["Failed: ", dr]; Quit[]];
CM = dr["RaisingDRRMatrix"]; effM = dr["BladeMasters"];
Print["CMatrix dims: ", Dimensions[CM]];
Print["Output masters: ", Length[effM]];
If[Length[effM] != Length[masters], Print["WARNING: still not closed. extra = ", cleanName /@ Complement[effM, masters]]];
DumpSave["sr212_3m_drr8.mx", {CM, masters, effM, dr}];
Print["Saved sr212_3m_drr8.mx"];
Print["DONE"];
