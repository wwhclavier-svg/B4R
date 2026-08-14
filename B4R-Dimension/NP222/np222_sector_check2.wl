(* np222_sector_check2.wl — 修复后 NP222 raising CM 的 sector 一致性 (读 v2 checkpoint) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
kin = {s -> 3, s2 -> 1, msq -> 1};
Get["np222_drr_raising_v2.mx"];   (* {CM, masters, effM, drR} *)
cm = CM /. kin;
alld = {x_Symbol /; SymbolName[x] === "d" :> d};
cm = cm /. alld;
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];
Print["CM dims: ", Dimensions[CM], "  effMasters: ", Length[effM]];
Print["effM[1..4] sectors: ", ToString[sectorOf[Rest[List @@ #]] & /@ effM[[1 ;; 4]], InputForm]];
Print["effM[7] sector: ", ToString[sectorOf[Rest[List @@ effM[[7]]]], InputForm]];
Print["CM[7,1] (effM[1]) = ", N[cm[[7, 1]] /. d -> 5],
  "   effM[1] sector: ", ToString[sectorOf[Rest[List @@ effM[[1]]]], InputForm]];
Print["CM[7,7] = ", N[cm[[7, 7]] /. d -> 5],
  "   effM[7] sector: ", ToString[sectorOf[Rest[List @@ effM[[7]]]], InputForm]];
(* 全行 sector 一致性: 非零列 sector 必须 ⊆ seed sector *)
viol = 0; tot = 0;
Do[
  seedSec = sectorOf[Rest[List @@ masters[[i]]]];
  Do[
    If[Abs[N[cm[[i, j]] /. d -> 5]] > 10^-8,
      tot++;
      If[!SubsetQ[seedSec, sectorOf[Rest[List @@ effM[[j]]]],
        viol++; If[viol <= 8,
          Print["  VIOLATION: 行 ", i, " (", ToString[seedSec, InputForm], ") -> 列 ", j,
            " (", ToString[sectorOf[Rest[List @@ effM[[j]]]], InputForm], ") val=", N[cm[[i, j]] /. d -> 5]]]]],
    {j, Length[effM]}],
  {i, Length[masters]}];
Print["非零元总数: ", tot, "  违反 sector 包含: ", viol, "  (修复后应 0)"];
(* 每行非零列数 *)
cnts = Table[Count[Table[Abs[N[cm[[i, j]] /. d -> 5]] > 10^-8, {j, Length[effM]}], True], {i, Length[masters]}];
Print["每行非零列数: min=", Min[cnts], " max=", Max[cnts], " 平均=", N[Mean[cnts], 4]];
Print["DONE"];
