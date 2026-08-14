(* 验证 blRes 行序: reduced[[a]] 对应 goodShifted[[a]]? *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
kin = {s -> 3, s2 -> 1, msq -> 1};
Get["np222_drr_raising_v4.mx"];
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];
coeffM = drR["CoefficientMatrix"];
ai = drR["AllShiftedIntegrals"];
Print["coeffM dims: ", Dimensions[coeffM], "  AllShiftedIntegrals len: ", Length[ai]];
(* 对每行 a: 找非零列中 sector ⊆ sector(目标 a) 的比例 *)
badRows = {};
Do[
  tgt = ai[[a]];
  secT = sectorOf[Rest[List @@ tgt]];
  nz = Select[Range[64], Abs[N[coeffM[[a, #]] /. kin]] > 10^-10 &];
  If[Length[nz] > 0,
    bad = Select[nz, !SubsetQ[secT, sectorOf[Rest[List @@ effM[[#]]]]] &];
    If[Length[bad] > 0, AppendTo[badRows, {a, Length[nz], Length[bad]}]]],
  {a, 1, 100}];
Print["前 100 行中违规行数: ", Length[badRows]];
Print["违规行样例: ", badRows[[1 ;; Min[5, Length[badRows]]]]];
(* 检查: 目标 46 的约化行到底该是什么 — 用行 46 的 effM 列 sector 反推 *)
Print["--- 行 46 非零列 effM sectors: ---");
Do[
  c = nzcols46[[k]],
  {nzcols46, {Select[Range[64], Abs[N[coeffM[[46, #]] /. kin]] > 10^-10 &]}},
  {k, 1}];
Quit[];
