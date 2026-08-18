(* check_seed2.wl — FIDev 内部 DRR: rank-2 目标 {1,-2,1,0,1} 为 seed *)
Get["Common.wl"];


top = Topology["SR212m3", kin];
masters = {"j"["SR212m3",1,0,1,0,0], "j"["SR212m3",1,0,1,0,1], "j"["SR212m3",1,-1,1,-1,1]};
dr = TimeConstrained[DimensionalRecurrence[top, "SR212m3", masters, {{1,-2,1,0,1}},
      Direction -> "Raising", Method -> "Blade"], 1800, $Aborted];
If[dr === $Aborted, Print["TIMEOUT"]; Quit[]];
cm = dr["RaisingDRRMatrix"] /. {x_Symbol /; SymbolName[x] === "d" :> d};
Print["DR(1xM) for seed j[1,-2,1,0,1]:"];
Print[Factor[cm]];
Print["ShiftRelations:"];
Print[dr["ShiftRelations"]];
Print["DONE"];
