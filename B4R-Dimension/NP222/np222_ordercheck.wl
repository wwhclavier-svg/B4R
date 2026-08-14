(* 精确验证 blRes 行序: 每行 a 的 BLInternalEX master sectors 是否 ⊆ 目标 a 的 sector *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];
kin = {s -> 3, s2 -> 1, msq -> 1};
top = Topology["NP222", kin];
fam = "NP222";
corners = Select[Tuples[{0, 1}, 7], Total[#] >= 1 &];
res = TimeConstrained[BladeReduce[top, j[fam, Sequence @@ #] & /@ corners, "Numeric" -> kin], 1800, $Aborted];
masters = res["Masters"];
seeds = Rest /@ (List @@ # & /@ masters);
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[drR === $Aborted || !AssociationQ[drR], Print["raising FAILED"]; Quit[]];
CM = drR["CMatrix"]; effM = drR["BladeMasters"];
Print["dims: ", Dimensions[CM], "  effM: ", Length[effM]];
(* 保存 checkpoint *)
DumpSave["np222_drr_raising_v5.mx", {CM, masters, effM, drR}];
Print["saved v5"];

(* 逐行 sector 一致性: reduced[[a]] 的非零列 effM sector ⊆ 目标 a sector *)
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];
ai = drR["AllShiftedIntegrals"];
coeffM = drR["CoefficientMatrix"];
epsR = {FIDev`FIDRR`Private`epsBlade -> (4 - d)/2};
val[a_, j_] := N[coeffM[[a, j]] /. kin /. epsR /. d -> 5];
bad = {};
good = 0;
Do[
  tgt = ai[[a]];
  secT = sectorOf[Rest[List @@ tgt]];
  nza = Select[Range[Length[effM]], Abs[val[a, #]] > 10^-10 &];
  If[Length[nza] > 0,
    If[AllTrue[nza, SubsetQ[secT, sectorOf[Rest[List @@ effM[[#]]]]] &], good++,
      AppendTo[bad, {a, secT, nza}]],
    (* 无约化 (全零) *)
    AppendTo[bad, {a, secT, "zero"}]],
  {a, Length[ai]}];
Print["一致行: ", good, " / ", Length[ai], "  异常行: ", Length[bad]];
Print["异常前 10: "];
Do[Print["  a=", bad[[k, 1]], " 目标 sector ", bad[[k, 2]], "  非零列 ", bad[[k, 3]]], {k, Min[10, Length[bad]]}];
Quit[];
