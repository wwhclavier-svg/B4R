(* box_kin2.wl — 第二运动学点 (s=7, t=11) 的 DRR: det R/L 结构不变性检查 *)
Get["Common.wl"];
RegisterAllFamilies[];

kin2 = {m1 -> 1, m2 -> 2, m3 -> 3, m4 -> 4, M1 -> 1, M2 -> 2, M3 -> 3, M4 -> 4, s -> 7, t -> 11};
top = Topology["BOX", kin2];
corners = Select[Tuples[{0, 1}, 4], Total[#] >= 1 &];
targs = "j"["BOX", Sequence @@ #] & /@ corners;
res = TimeConstrained[BladeReduce[top, targs, "Numeric" -> kin2], 1800, $Aborted];
masters2 = res["Masters"];
seeds = Rest /@ (List @@ # & /@ masters2);
drR2 = TimeConstrained[DimensionalRecurrence[top, "BOX", masters2, seeds, Direction -> "Raising", Method -> "Blade"], 3600, $Aborted];
drL2 = TimeConstrained[DimensionalRecurrence[top, "BOX", masters2, seeds, Direction -> "Lowering", Method -> "Blade"], 3600, $Aborted];
CM2 = drR2["RaisingDRRMatrix"] /. normD;
LM2 = drL2["LoweringDRRMatrix"] /. normD;
n2 = Length[masters2];
Print["masters: ", n2];
dtC = Together[Det[Map[Together, CM2, {2}]]];
dtL = Together[Det[Map[Together, LM2, {2}]]];
Print["det R (kin2, s=7 t=11) = ", Factor[dtC]];
Print["det L (kin2, s=7 t=11) = ", Factor[dtL]];
Print["闭合: ", Simplify[Together[dtL * (dtC /. d -> d + 2)] - 1] === 0];
Print["R 线性: ", Simplify[D[CM2, {d, 2}] === ConstantArray[0, {n2, n2}]]];
DumpSave["box_kin2_drr.mx", {CM2, LM2, masters2, kin2}];
Print["DONE"];
