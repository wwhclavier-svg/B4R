(* 修复 raising: 用子图 U (sector) 生成移位规则, 重算 C, 验 C·L=I *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};
seeds = Rest /@ (List @@ # & /@ masters);

top = Topology["SR212m3"];
{pd, lm, em} = {Propagators[top], Loop[top], Leg[top]};
repl = Join[MomCons[top], Replacements[top]];

(* 子图 Symanzik 单项式: 返回 {fullExponentVector -> coeff} *)
subSymanzik[sector_List] := Module[{subpd, sublm, subem, uf, U, xvars, cr, map,
  fullExp, mon, i, j},
  subpd = pd[[sector]];
  sublm = Select[lm, !FreeQ[subpd, #] &];
  subem = Select[em, !FreeQ[subpd, #] &];
  uf = FPRepresentation[subpd, sublm, subem, repl];
  If[!ListQ[uf] || Length[uf] < 1, Print["  FPRepresentation failed for sector ", sector]; Return[{}]];
  U = Together[uf[[1]]];
  xvars = Select[Variables[U], MatchQ[#, _Symbol[_Integer]] && StringMatchQ[SymbolName[Head[#]], "x"] &];
  If[xvars === {}, Return[{{Table[0, Length[pd]]} -> U}]];
  cr = CoefficientRules[U, xvars];
  (* 子图局部 x[j] -> 全传播子 sector[[j]] *)
  Table[
    fullExp = Table[0, Length[pd]];
    Do[fullExp[[sector[[xv[[1]]]]]] = xv[[2]], {xv, cr[[i,1]]}];
    fullExp -> cr[[i,2]],
    {i, Length[cr]}]
];

(* 为每个 seed 生成 raising 移位并约化 *)
raisingRow[seed_List] := Module[{sector, monos, shiftRules, shifted, redRes, rulesA,
  row, effM, expr, j},
  sector = Flatten[Position[seed, _?Positive]];
  If[sector === {}, Return[ConstantArray[0, Length[masters]]]];
  monos = subSymanzik[sector];
  shiftRules = Table[
    With[{coeff = m[[2]], exp = m[[1]]},
      coeff * (Times @@ MapThread[If[#1 > 0, n[#2], 1] &, {exp, Range[Length[pd]]}]) -> exp],
    {m, monos}];
  shifted = DeleteDuplicates[Table[
    With[{c = r[[1]] /. n[i_] :> seed[[i]], sv = r[[2]]},
      j[fam, Sequence @@ (seed + sv)]],
    {r, shiftRules}]];
  (* 过滤零扇区 *)
  shifted = Select[shifted, (Flatten[Position[Rest[List @@ #], _?Positive]] =!= {}) &];
  Print["  seed ", seed, "  sector ", sector, "  monos ", monos[[All,1]],
    "  shifted ", Length[shifted]];
  If[shifted === {}, Return[ConstantArray[0, Length[masters]]]];
  redRes = BladeReduce[top, shifted, masters, "Numeric" -> {msq -> 1, s -> 3/2}];
  If[!AssociationQ[redRes] || !KeyExistsQ[redRes, "Rules"], Print["   REDUCE FAIL: ", redRes]; Return[ConstantArray[0, Length[masters]]]];
  rulesA = Association[redRes["Rules"]];
  effM = redRes["Masters"];
  row = Table[
    Total[Table[Coefficient[rulesA[sh], mm], {sh, shifted}]],
    {mm, masters}];
  row /. $d -> d
];

Print["=== 计算修复后的 raising C (子图 U) ==="];
CdNew = Table[raisingRow[seeds[[i]]], {i, Length[seeds]}];
Print["C (fixed) dims: ", Dimensions[CdNew]];
Print["C[1,*] (tadpole²) = ", CdNew[[1]]];
DumpSave["sr212_raising_subgraph.mx", {CdNew, masters, seeds}];
Print["Saved sr212_raising_subgraph.mx"];
Print["DONE"];
