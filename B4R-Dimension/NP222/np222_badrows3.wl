(* 完整违规行分析: coeffM[a,j] 非零 ⟹ effM[j] sector ⊆ 目标 a sector *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
kin = {s -> 3, s2 -> 1, msq -> 1};
epsR = {FIDev`FIDRR`Private`epsBlade -> (4 - d)/2};
Get["np222_drr_raising_v4.mx"];
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];
coeffM = drR["CoefficientMatrix"];
ai = drR["AllShiftedIntegrals"];
val[a_, j_] := N[coeffM[[a, j]] /. kin /. epsR /. d -> 5];
bad = {};
Do[
  tgt = ai[[a]]; secT = sectorOf[Rest[List @@ tgt]];
  nza = Select[Range[64], Abs[val[a, #]] > 10^-10 &];
  If[Length[nza] > 0,
    badA = Select[nza, !SubsetQ[secT, sectorOf[Rest[List @@ effM[[#]]]]] &];
    If[Length[badA] > 0, AppendTo[bad, {a, secT, Length[nza], badA}]]],
  {a, Length[ai]}];
Print["违规行数: ", Length[bad], " / 574"];
Do[
  Print["  行 ", bad[[k, 1]], " 目标 sector ", bad[[k, 2]], " 非零列 ", bad[[k, 3]],
    " 违规列 ", bad[[k, 4]]],
  {k, Min[8, Length[bad]]}];
(* 目标 46 详细 *)
Print["目标 46: ", ToString[ai[[46]], InputForm]];
nz46 = Select[Range[64], Abs[val[46, #]] > 10^-10 &];
Print["coeffM[46,.] 非零列: ", nz46];
Do[Print["  列 ", c, " effM ", ToString[effM[[c]], InputForm], " sector ",
  sectorOf[Rest[List @@ effM[[c]]]], " val=", val[46, c]], {c, nz46}];
Quit[];
