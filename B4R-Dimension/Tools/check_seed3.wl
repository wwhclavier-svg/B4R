(* check_seed3.wl — FIDev 内部 DRR: 非主积分种子 (修正 seeds 长度) *)
(* seeds 必须 = Length[masters]; 同一 seed 重复 3 次, 读第 1 行 *)
Get["Common.wl"];


top = Topology["SR212m3", kin];
masters = {"j"["SR212m3",1,0,1,0,0], "j"["SR212m3",1,0,1,0,1], "j"["SR212m3",1,-1,1,-1,1]};

Do[
  seeds = Table[seed, {Length[masters]}];
  dr = TimeConstrained[DimensionalRecurrence[top, "SR212m3", masters, seeds,
        Direction -> "Raising", Method -> "Blade"], 1800, $Aborted];
  If[dr === $Aborted, Print["TIMEOUT for ", seed]; Continue[]];
  cm = dr["RaisingDRRMatrix"] /. {x_Symbol /; SymbolName[x] === "d" :> d};
  Print["=== seed ", seed, " ==="];
  Print["CMatrix row 1: ", Factor[cm[[1]]]];
  Print["ShiftRelations[1] (nonzero): ", Cases[dr["ShiftRelations"][[1]], {c_, _} /; c =!= 0]],
  {seed, {{1,-2,1,0,1}, {1,-3,1,0,1}}}];
Print["DONE"];
