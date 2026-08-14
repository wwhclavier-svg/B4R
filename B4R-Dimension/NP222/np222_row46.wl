(* 检查 coeffM 行 46 的非零列 sector 与目标 46 sector *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
kin = {s -> 3, s2 -> 1, msq -> 1};
Get["np222_drr_raising_v4.mx"];
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];
tgt = drR["AllShiftedIntegrals"][[46]];
Print["目标 46: ", ToString[tgt, InputForm], "  sector: ", sectorOf[Rest[List @@ tgt]]];
coeffM = drR["CoefficientMatrix"];
nzcols = Select[Range[64], Abs[N[coeffM[[46, #]] /. kin]] > 10^-12 &];
Print["coeffM[46, .] 非零列数: ", Length[nzcols]];
Do[
  c = nzcols[[k]];
  Print["  列 ", c, " effM: ", ToString[effM[[c]], InputForm], " sector ", sectorOf[Rest[List @@ effM[[c]]]],
    "  coeff=", N[coeffM[[46, c]] /. kin]],
  {k, Min[10, Length[nzcols]]}];
(* 若全部 ⊄ {3,4,5,7} → 列序错位 *)
bad = Select[nzcols, !SubsetQ[{3, 4, 5, 7}, sectorOf[Rest[List @@ effM[[#]]]]] &];
Print["违反 sector 的列: ", bad, "  共 ", Length[bad]];
Quit[];
