(* 验证 BLReduce 输出顺序 = 输入 blTargets 顺序 *)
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
(* 模拟 BladeDRR: TarasovShift + BLReduce *)
fields = FIDev`FIDRR`Private`ExtractDRRFields[top];
{pdlist, loopmom, extmom, spsRep} = fields;
momCon = Cases[spsRep, (x_Symbol -> y_) /; FreeQ[{pdlist, loopmom, extmom}, x]];
repl = Select[spsRep, !MemberQ[momCon, #] &];
shift = FIDev`FIDRR`Private`TarasovShift[pdlist, loopmom, extmom, spsRep, Direction -> "Raising"];
{prefactor, shiftRules} = shift;
shiftRelations = Table[
  Module[{seedVec = seeds[[i]]},
    Table[With[{coeff = rule[[1]] /. n[i_] :> seedVec[[i]], shiftVec = rule[[2]]},
      {coeff, j[fam, Sequence @@ (seedVec + shiftVec)]}], {rule, shiftRules}]],
  {i, Length[masters]}];
allShifted = Union[Flatten[shiftRelations[[All, All, 2]]]];
allShifted = FIDev`FIDRR`Private`LaportaSort[allShifted];
sectorZeroQ[idx_] := sectorZeroQ[idx] = Module[{sector = Flatten[Position[idx, _?Positive]]},
  sector === {} || FIDev`FIRep`ZeroSectorQ[sector, pdlist, extmom, loopmom, spsRep]];
goodShifted = Select[allShifted, !sectorZeroQ[Rest[List @@ #]] &];
bladeFamSym = Symbol["DRR" <> fam <> "B" <> IntegerString[
  Hash[{pdlist, loopmom, extmom, repl, momCon, Table[1, 7], FIDev`FIDRR`Private`epsBlade}, "MD5"], 36]];
Quiet[Blade`BLFamilyDefine[bladeFamSym, 4 - 2*FIDev`FIDRR`Private`epsBlade,
  pdlist, loopmom, extmom, momCon, repl, Table[1, 7], {}]];
blMasters = Blade`BL[bladeFamSym, Rest[List @@ #]] & /@ masters;
blTargets = Blade`BL[bladeFamSym, Rest[List @@ #]] & /@ goodShifted;
blKey = "drr" <> IntegerString[Hash[{goodShifted, masters}, "MD5"], 36];
Print["targets: ", Length[blTargets], " goodShifted: ", Length[goodShifted]];
blRes = Quiet[Blade`BLReduce[blTargets, blMasters, blKey, "PreferredMI" -> "None", "ReadCacheQ" -> False]];
Print["blRes len: ", Length[blRes]];
Print["blRes[[1]] 示例: ", ToString[blRes[[1]], InputForm] // StringTake[#, UpTo(200)] &];
exIdx = DeleteDuplicates[Cases[blRes, Blade`BLInternalEX[i_] :> i, Infinity]];
Print["BLInternalEX 索引 min/max: ", Min[exIdx], "/", Max[exIdx], "  数: ", Length[exIdx]];
Print["masters 数: ", Length[masters]];
(* 关键: 从 blRes[[a]] 推断目标 — 用 BLInternalUS? 检查是否含目标自身 *)
Print["blRes[[1]] 中 BL 头项: ", ToString[DeleteDuplicates[Cases[blRes[[1]], _Blade`BL, Infinity]][[1;;3]], InputForm]];
Quit[];
