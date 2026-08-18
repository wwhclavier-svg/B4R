(* SR212m3/Common.wl — SR212m3 家族共用定义 (2026-08-15 从 48 脚本提取) *)
Get["../Common/B4RCommon.wl"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
numericRules = {msq -> 1, s -> 3/2};
cleanName[m_ /; Head[m] === "j"] := "j"[fam, Sequence @@ Drop[List @@ m, 1]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]];
