(* 约化所有 corner 积分, 收集完整主积分基 *)
Get["Common.wl"];

cleanName[m_ /; Head[m] === "j"] := "j"["SR212m3", Sequence @@ Drop[List @@ m, 1]];
(* 所有 {0,1} 指标向量, 至少一个 1 *)
corners = Select[Tuples[{0,1},5], Total[#] >= 1 &];
targets = "j"["SR212m3", Sequence @@ #] & /@ corners;
Print["Corner targets: ", Length[targets]];
res = TimeConstrained[BladeReduce[Topology["SR212m3"], targets, "Numeric" -> {}], 7200, $Aborted];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res] || !KeyExistsQ[res, "Rules"], Print["Failed: ", res]; Quit[]];
mast = res["Masters"];
Print["Complete masters (", Length[mast], "):"];
Do[Print["  ", cleanName[mast[[i]]]], {i, Length[mast]}];
DumpSave["sr212_3m_corner_masters.mx", {mast, targets, res}];
Print["Saved sr212_3m_corner_masters.mx"];
Print["DONE"];
