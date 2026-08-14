(* np222_sector_analysis.wl — NP222: R 的 sector 块结构 + 弱三角性检查 (读 checkpoint) *)
(* 2026-08-14: 检验 (a) 系数三角性 (b) R 弱三角性 => sector 子阵方程闭合性 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

fam = "NP222";
kin = {s -> 3, s2 -> 1, msq -> 1};

Get["np222_drr_raising.mx"];   (* {CM, masters, drR} *)
effM = drR["BladeMasters"];
nseed = Length[masters]; ncol = Length[effM];
Print["seeds: ", nseed, "  effMasters: ", ncol, "  CM dims: ", Dimensions[CM]];

cm = CM /. kin;

(* sector of an integral index vector *)
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];
sectorName[m_] := sectorOf[Rest[List @@ m]];
seedSec = sectorName /@ masters;
colSec = sectorName /@ effM;
Print["seed sectors: ", ToString[seedSec, InputForm]];
Print["col sectors: ", ToString[colSec, InputForm]];

(* 非零元模式: zeroQ *)
zeroQ[e_] := Together[e] === 0;   (* 精确: 化简后是否为 0 字面量 *)
pat = Table[!zeroQ[cm[[i, j]]], {i, nseed}, {j, ncol}];
Print["非零元总数: ", Count[pat, True], " / ", nseed*ncol];

(* (b) 弱三角性: 对每个非零元 (i,j), sector(j) 相对 sector(seed_i) 增长多少传播子? *)
growth = {};
Do[
  Do[
    If[pat[[i, j]],
      extra = Complement[colSec[[j]], seedSec[[i]]];
      If[Length[extra] > 2, Print["  超 2 传播子增长: seed ", seedSec[[i]], " -> col ", colSec[[j]], " extra ", extra]];
      AppendTo[growth, {Length[extra], seedSec[[i]], colSec[[j]]}]],
    {j, ncol}],
  {i, nseed}];
Print["非零元传播子增长分布: ", Tally[growth[[All, 1]]]];
Print["  (raising 引入传播子数 = 增长, 2 圈期望 <= 2)"];

(* 按 sector 分组: 行 (seeds) 与列 (masters) 的 sector 直方图 *)
Print["seed 按 |sector| 分组: ", Tally[Length /@ seedSec]];
Print["col  按 |sector| 分组: ", Tally[Length /@ colSec]];

(* 块结构: 对固定 sector 大小 s, 行(seed |sec|=s) 的非零列落在 |colSec| <= s+2? *)
bad = 0;
Do[
  If[pat[[i, j]] && Length[colSec[[j]]] > Length[seedSec[[i]]] + 2, bad++],
  {i, nseed}, {j, ncol}];
Print["违反 |col| <= |seed|+2 的非零元: ", bad];

(* 子阵存在性: 对每个 seed sector θ, 列集 {j: colSec[j] ⊆ θ} 的非零行模式 *)
Print["### sector 子阵: 对每个 seed sector θ, 相关列数 ###"];
Do[
  theta = seedSec[[i]];
  colsIn = Select[Range[ncol], SubsetQ[theta, colSec[[#]]] &];
  rowsOK = Select[Range[nseed], SubsetQ[theta, seedSec[[#]]] &];
  (* 该行在 colsIn 上的非零元 *)
  nzIn = Count[Select[Range[ncol], MemberQ[colsIn, #] &], j_ /; pat[[i, j]]];
  Print["  seed ", i, " sector ", ToString[theta, InputForm],
    "  相关列数(⊆θ)=", Length[colsIn], "  行内非零元=", Count[Table[pat[[i, j]], {j, ncol}], True],
    "  其中在⊆θ列上=", nzIn,
    "  (子阵闭合所需: 所有行内非零元都在⊆θ列上?) ", Count[Table[pat[[i, j]], {j, ncol}], True] == nzIn],
  {i, nseed}];

Print["DONE"];
