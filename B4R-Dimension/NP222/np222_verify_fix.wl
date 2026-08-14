(* np222_verify_fix.wl — 验证 BladeDRR 修复: NP222 raising 后 CM 的 sector 一致性 *)
(* 2026-08-15: BLInternalEX -> Blade 实际 masters 修复后, CM[seed7, {1,4}] 应为 0 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];

kin = {s -> 3, s2 -> 1, msq -> 1};
top = Topology["NP222", kin];
fam = "NP222";

(* masters: 缓存 corner 约化 *)
corners = Select[Tuples[{0, 1}, 7], Total[#] >= 1 &];
t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, j[fam, Sequence @@ #] & /@ corners, "Numeric" -> kin], 1800, $Aborted];
masters = res["Masters"];
Print["masters: ", Length[masters], "  (", Round[AbsoluteTime[] - t0], " s)"];
seeds = Rest /@ (List @@ # & /@ masters);

t0 = AbsoluteTime[];
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[drR === $Aborted || !AssociationQ[drR] || !KeyExistsQ[drR, "CMatrix"], Print["raising FAILED"]; Quit[]];
CM = drR["CMatrix"] /. {x_Symbol /; SymbolName[x] === "d" :> d};
effM = drR["BladeMasters"];
Print["raising dims: ", Dimensions[CM], "  effMasters: ", Length[effM], "  (", Round[AbsoluteTime[] - t0], " s)"];
DumpSave["np222_drr_raising_v2.mx", {CM, masters, effM, drR}];

cm = CM /. kin;
alld = {x_Symbol /; SymbolName[x] === "d" :> d};
cm = cm /. alld;
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];

(* 检查 1: seed7 行 (sector {3,4,5,7}) 的非零列 sector 必须 ⊆ {3,4,5,7} *)
Print["### 检查 seed7 (sector {3,4,5,7}) 行 ###"];
Print["  CM[7,1] (effM1={1,4}) = ", N[cm[[7, 1]] /. d -> 5], "  (修复后应为 0)"];
Print["  CM[7,7] (对角 seed7) = ", N[cm[[7, 7]] /. d -> 5]];
Print["  行 7 数值非零列 (d=5):"];
Do[
  If[Abs[N[cm[[7, j]] /. d -> 5]] > 10^-8,
    Print["    j=", j, "  sector=", ToString[sectorOf[Rest[List @@ effM[[j]]]], InputForm],
      "  val=", N[cm[[7, j]] /. d -> 5]]],
  {j, Length[effM]}];

(* 检查 2: 全部行的 sector 一致性 *)
Print["### 全部行: 非零列 sector ⊆ seed sector? ###"];
viol = 0; tot = 0;
Do[
  seedSec = sectorOf[seeds[[i]]];
  Do[
    If[Abs[N[cm[[i, j]] /. d -> 5]] > 10^-8,
      tot++;
      If[!SubsetQ[seedSec, sectorOf[Rest[List @@ effM[[j]]]],
        viol++; If[viol <= 5,
          Print["  VIOLATION: 行 ", i, " (", ToString[seedSec, InputForm], ") -> 列 ", j,
            " (", ToString[sectorOf[Rest[List @@ effM[[j]]]], InputForm], ")"]]]],
    {j, Length[effM]}],
  {i, Length[seeds]}];
Print["  非零元总数: ", tot, "  违反 sector 包含: ", viol, "  (应 0)"];

(* 检查 3: 对角块密度 *)
Print["### 每行非零列数 ###"];
cnts = Table[Count[Table[Abs[N[cm[[i, j]] /. d -> 5]] > 10^-8, {j, Length[effM]}], True], {i, Length[seeds]}];
Print["  每行非零列数范围: ", MinMax[cnts]];

Print["DONE"];
