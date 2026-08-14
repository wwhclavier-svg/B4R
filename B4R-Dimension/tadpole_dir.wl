(* tadpole_dir.wl — 用 tadpole 解析答案判定 Blade DRR 的方向约定 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["tad1", Association[
  "Label" -> "1L tadpole",
  "Loop" -> {l1},
  "Leg" -> {},
  "Propagators" -> {l1^2 - msq},
  "MomCons" -> {},
  "Replacements" -> {},
  "Top" -> {1}
]];
top = Topology["tad1"];
masters = {j["tad1", 1]};
seeds = {{1}};
Do[
  dr = DimensionalRecurrence[top, "tad1", masters, seeds, Direction -> dir, Method -> "Blade"];
  cm = dr["CMatrix"] /. {x_Symbol /; SymbolName[x] === "d" :> d};
  Print[dir, " CMatrix = ", Factor[cm], "   prefactor = ", dr["Prefactor"][d]];
  Print["   analytic: T(d-2) = -(d-2)/(2msq) T(d);  T(d+2) = -2msq/d T(d)"],
  {dir, {"Raising", "Lowering"}}];
Print["DONE"];
