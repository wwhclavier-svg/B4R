(* 修复 raising: 子图 U (连通分量分解) 重算 C, 验 C·L=I *)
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
pd = Propagators[top]; lm = Loop[top]; em = Leg[top];
repl = Join[MomCons[top], Replacements[top]];

subU[sector_] := Module[{subpd, n, adj, edges, graph, comps, monos = {}, ci, comp,
  sublm, subem, uf, U, xv, cr, k, j, fullExp, localMono},
  subpd = pd[[sector]]; n = Length[sector];
  adj = Table[False, {n}, {n}];
  Do[Do[If[Length[Intersection[
       Cases[subpd[[a]], Alternatives @@ lm, Infinity] // DeleteDuplicates,
       Cases[subpd[[b]], Alternatives @@ lm, Infinity] // DeleteDuplicates]] > 0,
       adj[[a,b]] = True; adj[[b,a]] = True], {b, a+1, n}], {a, n}];
  edges = Flatten[Table[If[adj[[a,b]], a \[UndirectedEdge] b, Nothing], {a,n},{b,a+1,n}]];
  comps = If[n == 1, {{1}}, ConnectedComponents[Graph[Range[n], edges]]];
  Do[
    comp = comps[[ci]];
    sublm = Select[lm, !FreeQ[pd[[sector[[comp]]]], #] &];
    subem = Select[em, !FreeQ[pd[[sector[[comp]]]], #] &];
    uf = FPRepresentation[pd[[sector[[comp]]]], sublm, subem, repl];
    If[!ListQ[uf], Print["   FAIL comp ", comp]; Continue[]];
    U = Together[uf[[1]]];
    xv = Select[Variables[U], MatchQ[#, _Symbol[_Integer]] && StringMatchQ[SymbolName[Head[#]], "x"] &];
    localMono = If[xv === {},
      {{Table[0, Length[pd]]} -> U},
      (cr = CoefficientRules[U, xv];
       Table[fullExp = Table[0, Length[pd]];
         Do[fullExp[[sector[[comp[[j]]]]]] = cr[[k,1,j]], {j, Length[comp]}];
         fullExp -> cr[[k,2]], {k, Length[cr]}])];
    If[monos === {}, monos = localMono,
      monos = Flatten[Table[{m1[[1]] + m2[[1]] -> m1[[2]]*m2[[2]]}, {m1, monos}, {m2, localMono}], 1]];
    , {ci, Length[comps]}];
  monos
];

raisingRow[seed_List] := Module[{sector, monos, shiftRules, shifted, redRes, rulesA, row},
  sector = Flatten[Position[seed, _?Positive]];
  If[sector === {}, Return[ConstantArray[0, Length[masters]]]];
  monos = subU[sector];
  shiftRules = Table[
    With[{coeff = m[[2]], exp = m[[1]]},
      coeff * (Times @@ MapThread[If[#1 > 0, n[#2], 1] &, {exp, Range[Length[pd]]}]) -> exp],
    {m, monos}];
  shifted = DeleteDuplicates[Table[
    With[{c = r[[1]] /. n[i_] :> seed[[i]], sv = r[[2]]}, j[fam, Sequence @@ (seed + sv)]],
    {r, shiftRules}]];
  shifted = Select[shifted, (Flatten[Position[Rest[List @@ #], _?Positive]] =!= {}) &];
  Print["seed ", seed, "  monos ", monos[[All,1]], "  shifted ", Length[shifted]];
  If[shifted === {}, Return[ConstantArray[0, Length[masters]]]];
  redRes = BladeReduce[top, shifted, masters, "Numeric" -> {msq -> 1, s -> 3/2}];
  If[!AssociationQ[redRes] || !KeyExistsQ[redRes, "Rules"], Print["   REDUCE FAIL"]; Return[ConstantArray[0, Length[masters]]]];
  rulesA = Association[redRes["Rules"]];
  row = Table[Total[Table[Coefficient[rulesA[sh], mm], {sh, shifted}]], {mm, masters}];
  row /. $d -> d
];

Print["=== 修复后 raising C (子图 U) ==="];
CdNew = Table[raisingRow[seeds[[i]]], {i, Length[seeds]}];
Print["C dims: ", Dimensions[CdNew]];
Do[Print["C[", i, ",*] = ", Together[CdNew[[i]]]], {i, 1, 3}];
DumpSave["sr212_raising_subgraph2.mx", {CdNew, masters, seeds}];
Print["Saved sr212_raising_subgraph2.mx"];
Print["DONE"];
