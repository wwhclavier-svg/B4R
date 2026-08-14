(* np222_verify_fix2.wl — 最终修复验证: NP222 raising + CM sector 一致性 *)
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
Print["masters: ", Length[masters]];
seeds = Rest /@ (List @@ # & /@ masters);
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[drR === $Aborted || !AssociationQ[drR], Print["raising FAILED"]; Quit[]];
CM = drR["CMatrix"] /. {x_Symbol /; SymbolName[x] === "d" :> d};
effM = drR["BladeMasters"];
Print["raising dims: ", Dimensions[CM], "  effMasters: ", Length[effM]];
DumpSave["np222_drr_raising_v3.mx", {CM, masters, effM, drR}];

cm = CM /. kin;
alld = {x_Symbol /; SymbolName[x] === "d" :> d};
cm = cm /. alld;
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];
secEff = sectorOf /@ (Rest[List @@ #] & /@ effM);
Print["effM[1..4] sectors: ", ToString[secEff[[1 ;; 4]], InputForm]];
Print["effM[7] sector: ", ToString[secEff[[7]], InputForm]];
Print["CM[7,1] = ", N[cm[[7, 1]] /. d -> 5], "  (effM[1] sector ", ToString[secEff[[1]], InputForm], ")"];

viol = 0; tot = 0;
Do[
  seedSec = sectorOf[Rest[List @@ masters[[i]]]];
  Do[
    If[Abs[N[cm[[i, j]] /. d -> 5]] > 10^-8,
      tot++;
      If[!SubsetQ[seedSec, secEff[[j]]],
        viol++;
        If[viol <= 6,
          Print["  VIOLATION 行 ", i, " (", ToString[seedSec, InputForm], ") -> 列 ", j,
            " (", ToString[secEff[[j]], InputForm], ") val=", N[cm[[i, j]] /. d -> 5]]]]],
    {j, Length[effM]}],
  {i, Length[masters]}];
Print["非零元: ", tot, "  违反 sector: ", viol, "  (应 0)"];
cnts = Table[Count[Table[Abs[N[cm[[i, j]] /. d -> 5]] > 10^-8, {j, Length[effM]}], True], {i, Length[masters]}];
Print["每行非零列: min=", Min[cnts], " max=", Max[cnts], " mean=", N[Mean[cnts], 4]];
Print["DONE"];
