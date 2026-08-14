(* 最小实验: Blade BLReduce 输出顺序 vs 输入 blTargets 顺序 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};
seeds = Rest /@ (List @@ # & /@ masters);
top = Topology["SR212m3"];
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
  Hash[{pdlist, loopmom, extmom, repl, momCon, Table[1, 5], FIDev`FIDRR`Private`epsBlade}, "MD5"], 36]];
Quiet[Blade`BLFamilyDefine[bladeFamSym, 4 - 2*FIDev`FIDRR`Private`epsBlade,
  pdlist, loopmom, extmom, momCon, repl, Table[1, 5], {}]];
blMasters = Blade`BL[bladeFamSym, Rest[List @@ #]] & /@ masters;
blTargets = Blade`BL[bladeFamSym, Rest[List @@ #]] & /@ goodShifted;
blKey = "drr" <> IntegerString[Hash[{goodShifted, masters}, "MD5"], 36];
Print["targets: ", Length[blTargets], " goodShifted: ", Length[goodShifted]];
blRes = Quiet[Blade`BLReduce[blTargets, blMasters, blKey, "PreferredMI" -> "None", "ReadCacheQ" -> False]];
Print["blRes len: ", Length[blRes]];
(* 每个 blRes 元素: 用 BLInternalEX/MastersRules 反解目标? 先看元素结构 *)
Print["blRes[[1]]: ", ToString[blRes[[1]], InputForm] // StringTake[#, UpTo(150)] &];
(* 用 v3 的 CMatrix 行 1 对比: 目标 goodShifted[[1]] *)
Print["goodShifted[[1]]: ", ToString[goodShifted[[1]], InputForm]];
(* 关键测试: BLReduce 顺序 — 用不同顺序的目标重跑? 改为检查 blRes 每个元素的目标 *)
Print["### 检查每个 blRes 元素对应的目标 (用约化结果中系数=1 的目标项) ###"];
Do[
  ex = Cases[blRes[[a]], Blade`BLInternalEX[i_] :> i, Infinity];
  Print["  blRes[", a, "] BLInternalEX: ", DeleteDuplicates[ex], "  目标应: ", ToString[goodShifted[[a]], InputForm]],
  {a, 1, 5}];
Quit[];
