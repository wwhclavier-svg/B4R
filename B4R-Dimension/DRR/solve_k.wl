(* solve_k.wl — 从数据反解移位系数 k (graph-U 移位集) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
kin = {msq -> 1, s -> 3/2};
pm = {j["SR212m3",1,0,1,0,0], j["SR212m3",1,0,1,0,1], j["SR212m3",1,-1,1,-1,1]};

extra = {j["SR212m3",2,0,2,0,0],
         j["SR212m3",2,0,2,0,1], j["SR212m3",2,0,1,0,2], j["SR212m3",1,0,2,0,2]};
If[!FileExistsQ["sr212_3m_extra_rules.mx"],
  res = BladeReduce[Topology["SR212m3", kin], extra, pm, "Numeric" -> kin];
  fresh = Association[res["Rules"]];
  DumpSave["sr212_3m_extra_rules.mx", fresh];
];
Get["../SR212m3/sr212_3m_extra_rules.mx"];   (* defines fresh *)
Get["../SR212m3/sr212_3m_isp_rules_v3.mx"]; rules3 = rulesA; Clear[rulesA, mast, targets];
Get["../SR212m3/sr212_3m_isp_rules_v4.mx"]; rules4 = rulesA; Clear[rulesA, mast, targets];

coeff3[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], pos, expr},
  pos = FirstPosition[pm, tgt, Missing["nomaster"]];
  If[IntegerQ[pos], Return[UnitVector[3, pos]]];
  Which[KeyExistsQ[rules3, tgt], expr = rules3[tgt],
        KeyExistsQ[rules4, tgt], expr = rules4[tgt],
        KeyExistsQ[fresh, tgt], expr = fresh[tgt],
        True, Return[$Missing[nu]]];
  Table[Together[Coefficient[expr, m]], {m, pm}] /. kin /. $d -> d
];

gshifts = {{1,0,1,0,0}, {1,0,0,0,1}, {0,0,1,0,1}};
gTerms[nu0_] := Table[
  kc = Times @@ MapThread[If[#1 > 0, nu0[[#2]], 1] &, {sh, Range[5]}];
  If[kc =!= 0, {kc, nu0 + sh}, Nothing], {sh, gshifts}];
seeds = {{1,0,1,0,0}, {1,0,1,0,1}, {1,-1,1,-1,1}};
R3 = Table[Sum[t[[1]] coeff3[t[[2]]], {t, gTerms[sd]}], {sd, seeds}];
If[MemberQ[R3, _Missing, Infinity], Print["MISSING in R3!"]; Quit[]];

solveK[nu0_] := Module[{c0, lhs, ps, cs, sol},
  c0 = coeff3[nu0];
  lhs = Together[(c0 /. d -> d - 2) . R3];
  ps = {nu0 + {1,0,1,0,0}, nu0 + {1,0,0,0,1}, nu0 + {0,0,1,0,1}};
  cs = coeff3 /@ ps;
  If[MemberQ[cs, _Missing, Infinity], Print["target ", nu0, ": partner data missing"]; Return[]];
  sol = Solve[Table[lhs[[j]] == {k13, k15, k35} . cs[[All, j]], {j, 3}], {k13, k15, k35}];
  If[Length[sol] == 0,
    Print["target ", nu0, ": 无解 (graph-U 移位集不足)"],
    Print["target ", nu0, ": (k13, k15, k35) = ", Together[{k13, k15, k35} /. sol[[1]]]]]
];
solveK[{1, -2, 1, 0, 1}];
solveK[{1, -3, 1, 0, 1}];
solveK[{1, 0, 1, -3, 1}];
solveK[{1, -2, 1, -1, 1}];
Print["DONE"];
