(* SR212m3 sunrise: lowering DRR (d->d+2) + Baikov 表示 + 极点/行列式零点对比 *)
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

(* 8-master 完整基 *)
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};
seeds = Rest /@ (List @@ # & /@ masters);

(* 1. FIRep Baikov 表示 *)
Print["=== Baikov 表示 (FIRep) ==="];
{loops, legs} = {Loop[Topology["SR212m3"]], Leg[Topology["SR212m3"]]};
Print["Loop = ", loops, ", Leg = ", legs];
bk = BaikovPolynomial[Topology["SR212m3"]];
Print["BaikovPolynomial B = ", bk];
bm = BaikovMonomials[Topology["SR212m3"]];
Print["BaikovMonomials (coeff -> exponent vector):"];
Do[Print["   ", bm[[i]]], {i, Length[bm]}];
Print["Baikov monomial count = ", Length[bm]];

(* 2. LP 表示 *)
Print["\n=== Lee-Pomeransky (FIRep) ==="];
uf = FPRepresentation[Topology["SR212m3"]];
If[ListQ[uf] && Length[uf] >= 2,
  Print["U (第一 Symanzik) = ", uf[[1]]];
  Print["F (第二 Symanzik) = ", uf[[2]]];
  Print["G = U + F = ", Together[uf[[1]] + uf[[2]]]];
];

(* 3. lowering DRR *)
Print["\n=== Lowering DRR (d -> d+2) ==="];
dr = TimeConstrained[DimensionalRecurrence[Topology["SR212m3"], fam, masters, seeds,
  Direction -> "Lowering", Method -> "Blade"], 7200, $Aborted];
If[dr === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[dr] || !KeyExistsQ[dr, "CMatrix"], Print["FAIL: ", dr]; Quit[]];
LM = dr["CMatrix"];
effM = dr["BladeMasters"];
pref = dr["Prefactor"];
Print["CMatrix (L) dims: ", Dimensions[LM]];
Print["Output masters: ", Length[effM]];
Print["Prefactor[d] = ", pref[d]];
Print["BladeMasters: ", cleanName /@ effM];
If[Length[effM] != Length[masters], Print["WARNING: basis not closed (need more masters)"]];

DumpSave["sr212_lowering_drr.mx", {LM, masters, effM, dr, pref, bk, bm}];
Print["Saved sr212_lowering_drr.mx"];
Print["DONE"];
