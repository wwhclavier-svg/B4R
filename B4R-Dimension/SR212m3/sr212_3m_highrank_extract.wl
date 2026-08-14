Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["sr212_3m_highrank.mx"];
fam = "SR212m3";
cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]
];
rankOf[idx_] := Abs[idx[[2]]] + Abs[idx[[4]]];
dotOf[idx_] := Max[0, idx[[1]]-1] + Max[0, idx[[3]]-1] + Max[0, idx[[5]]-1];

out = OpenWrite["sr212_3m_highrank_poles.txt"];
WriteString[out, "# SR212m3 high-rank ISP reduction d-poles (numeric msq=1, s=3/2)\n\n"];
WriteString[out, "| target | dot | rank | d poles |\n"];
WriteString[out, "|---|---|---|---|\n"];
Do[
  idx = Rest[List @@ t];
  expr = rulesA[t];
  allDP = {};
  Do[
    c = Together[Coefficient[expr, mm]];
    If[c =!= 0,
      allDP = DeleteDuplicates[Join[allDP, numRoots[Denominator[c], $d]]]
    ],
    {mm, effM}];
  allDP = Sort[allDP];
  WriteString[out, "| `", ToString[idx], "` | ", ToString[dotOf[idx]], " | ", ToString[rankOf[idx]],
    " | ", If[allDP === {}, "-", ToString[allDP, InputForm]], " |\n"],
  {t, targets}];
Close[out];

Print["=== (dot, rank) -> d-pole set ==="];
groups = GatherBy[targets, {dotOf[Rest[List @@ #]]&, rankOf[Rest[List @@ #]]&}];
Do[
  g = groups[[gi]];
  dotv = dotOf[Rest[List @@ g[[1]]]];
  rankv = rankOf[Rest[List @@ g[[1]]]];
  allDP = {};
  Do[
    expr = rulesA[t];
    Do[
      c = Together[Coefficient[expr, mm]];
      If[c =!= 0, allDP = DeleteDuplicates[Join[allDP, numRoots[Denominator[c], $d]]]],
      {mm, effM}],
    {t, g}];
  Print["dot=", dotv, "  rank=", rankv, "  (", Length[g], " targets):  d-poles = ",
    If[Sort[allDP] === {}, "-", ToString[Sort[allDP], InputForm]]],
  {gi, Length[groups]}];
Print["Saved sr212_3m_highrank_poles.txt"];
Print["DONE"];
