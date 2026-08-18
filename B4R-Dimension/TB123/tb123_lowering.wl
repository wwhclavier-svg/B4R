(* tb123_lowering.wl — 计算 TB123 lowering DRR (L 矩阵), 用于 det L 分析 *)
Get["Common.wl"];

top = Topology["TB123"];
Get["tb123_drr.mx"];   (* CM, masters, effR, drR *)

seeds = Rest /@ (List @@ # & /@ effR);
Print["#effR = ", Length[effR], "  seeds ok"];
t0 = AbsoluteTime[];
drL = TimeConstrained[DimensionalRecurrence[top, fam, effR, seeds,
      Direction -> "Lowering", Method -> "Blade"], 3600, $Aborted];
If[drL === $Aborted, Print["LOWERING TIMEOUT"]; Quit[]];
If[!AssociationQ[drL] || !KeyExistsQ[drL, "LoweringDRRMatrix"], Print["LOWERING FAILED: ", drL]; Quit[]];
CMl = drL["LoweringDRRMatrix"] /. normD;
Print["L dims: ", Dimensions[CMl], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
DumpSave["tb123_lowering.mx", {CMl, effR, drL}];
Print["saved tb123_lowering.mx"];
