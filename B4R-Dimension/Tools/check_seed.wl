(* check_seed.wl — FIDev 内部 DRR: 以极点目标为 seed *)
Get["Common.wl"];


top = Topology["SR212m3", kin];
masters = {"j"["SR212m3",1,0,1,0,0], "j"["SR212m3",1,0,1,0,1], "j"["SR212m3",1,-1,1,-1,1]};
dr = TimeConstrained[DimensionalRecurrence[top, "SR212m3", masters, {{1,-3,1,0,1}},
      Direction -> "Raising", Method -> "Blade"], 3600, $Aborted];
If[dr === $Aborted, Print["TIMEOUT"]; Quit[]];
cm = dr["RaisingDRRMatrix"] /. {x_Symbol /; SymbolName[x] === "d" :> d};
Print["DR(1xM) for seed j[1,-3,1,0,1]:"];
Print[Factor[cm]];
Print["ShiftRelations:"];
Print[dr["ShiftRelations"]];
Print["DONE"];
