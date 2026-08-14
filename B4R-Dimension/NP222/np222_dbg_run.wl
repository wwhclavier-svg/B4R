(* 重跑 NP222 raising 验证 blRes 行序 *)
Get["Common.wl"];


top = Topology["NP222", kin];


res = TimeConstrained[BladeReduce[top, j[fam, Sequence @@ #] & /@ corners, "Numeric" -> kin], 1800, $Aborted];
masters = res["Masters"];
seeds = Rest /@ (List @@ # & /@ masters);
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[drR === $Aborted || !AssociationQ[drR], Print["raising FAILED"]; Quit[]];
Print["DONE"];
Quit[];
