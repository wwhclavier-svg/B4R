(* sr212m0_lowering.wl — 无质量 SR212 lowering DRR (基 = {corner}) *)
Off[General::shdw];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

SetTopology["SR212m0", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2, (l1 + p)^2, l2^2, (l2 + p)^2, (l1 + l2 + p)^2},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 1, 1, 1, 1}
]];
fam = "SR212m0";
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kin = {s -> 3/2};
top = Topology["SR212m0", kin];
masters = {"j"[fam, 1, 1, 1, 1, 1]};
seeds = {{1, 1, 1, 1, 1}};
drL = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds,
  Direction -> "Lowering", Method -> "Blade"], 3600, $Aborted];
If[!AssociationQ[drL] || !KeyExistsQ[drL, "LoweringDRRMatrix"], Print["lowering FAILED: ", drL]; Quit[]];
LM = drL["LoweringDRRMatrix"] /. normD;
effL = drL["BladeMasters"];
Print["LM dims: ", Dimensions[LM], "  effL: ", Length[effL]];
Print["L[1,1](d) = ", Together[LM[[1, 1]]]];
DumpSave["sr212m0_drr_lowering.mx", {LM, masters, effL, drL}];
Print["Saved sr212m0_drr_lowering.mx"];
Print["DONE"];
