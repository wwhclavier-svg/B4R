(* check_seed2.wl — FIDev 内部 DRR: rank-2 目标 {1,-2,1,0,1} 为 seed *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
kin = {msq -> 1, s -> 3/2};
top = Topology["SR212m3", kin];
masters = {j["SR212m3",1,0,1,0,0], j["SR212m3",1,0,1,0,1], j["SR212m3",1,-1,1,-1,1]};
dr = TimeConstrained[DimensionalRecurrence[top, "SR212m3", masters, {{1,-2,1,0,1}},
      Direction -> "Raising", Method -> "Blade"], 1800, $Aborted];
If[dr === $Aborted, Print["TIMEOUT"]; Quit[]];
cm = dr["CMatrix"] /. {x_Symbol /; SymbolName[x] === "d" :> d};
Print["DR(1xM) for seed j[1,-2,1,0,1]:"];
Print[Factor[cm]];
Print["ShiftRelations:"];
Print[dr["ShiftRelations"]];
Print["DONE"];
