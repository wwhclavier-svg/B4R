(* 打印 coeffM 行 46 详细 + 目标 46 与约化结果的 sector 一致性 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
kin = {s -> 3, s2 -> 1, msq -> 1};
Get["np222_drr_raising_v4.mx"];
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];
coeffM = drR["CoefficientMatrix"];
ai = drR["AllShiftedIntegrals"];
Print["目标 46: ", ToString[ai[[46]], InputForm], " sector ", sectorOf[Rest[List @@ ai[[46]]]]];
nz = Select[Range[64], Abs[N[coeffM[[46, #]] /. kin]] > 10^-10 &];
Print["coeffM[46, .] 非零列 (", Length[nz], "): ", nz];
Do[
  c = nz[[k]];
  Print["  列 ", c, " effM ", ToString[effM[[c]], InputForm], " sector ", sectorOf[Rest[List @@ effM[[c]]]],
    "  coeff=", N[coeffM[[46, c]] /. kin]],
  {k, Length[nz]}];
(* 行 358 (含列 3 的行) 详细 *)
Print["目标 358: ", ToString[ai[[358]], InputForm], " sector ", sectorOf[Rest[List @@ ai[[358]]]]];
nz358 = Select[Range[64], Abs[N[coeffM[[358, #]] /. kin]] > 10^-10 &];
Print["coeffM[358, .] 非零列 (", Length[nz358], "): ", nz358];
(* 全局: 每行目标 sector 是否 ⊇ 所有非零列 effM sector *)
bad = {};
Do[
  tgt = ai[[a]]; secT = sectorOf[Rest[List @@ tgt]];
  nza = Select[Range[64], Abs[N[coeffM[[a, #]] /. kin]] > 10^-10 &];
  If[Length[nza] > 0,
    badA = Select[nza, !SubsetQ[secT, sectorOf[Rest[List @@ effM[[#]]]]] &];
    If[Length[badA] > 0, AppendTo[bad, {a, Length[nza], Length[badA]}]]],
  {a, Length[ai]}];
Print["总违规行数: ", Length[bad], " / 574"];
Print["样例: ", bad[[1 ;; Min[6, Length[bad]]]]];
Quit[];
