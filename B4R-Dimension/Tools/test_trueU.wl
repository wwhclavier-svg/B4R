(* test_trueU.wl — 正确 U = (x1+x2)(x3+x4)+x5(x1+..+x4) 重建 R3 + 闭环检验 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
kin = {msq -> 1, s -> 3/2};
pm = {j["SR212m3",1,0,1,0,0], j["SR212m3",1,0,1,0,1], j["SR212m3",1,-1,1,-1,1]};

If[!FileExistsQ["sr212_3m_extra_rules.mx"],
  extra = {j["SR212m3",2,0,2,0,0],
           j["SR212m3",2,0,2,0,1], j["SR212m3",2,0,1,0,2], j["SR212m3",1,0,2,0,2]};
  res = BladeReduce[Topology["SR212m3", kin], extra, pm, "Numeric" -> kin];
  fresh = Association[res["Rules"]];
  DumpSave["sr212_3m_extra_rules.mx", fresh];
];
Get["../SR212m3/sr212_3m_extra_rules.mx"];
Get["../SR212m3/sr212_3m_isp_rules_v3.mx"]; rules3 = rulesA; Clear[rulesA, mast, targets];
Get["../SR212m3/sr212_3m_isp_rules_v4.mx"]; rules4 = rulesA; Clear[rulesA, mast, targets];

coeff3[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], pos, expr},
  pos = First[FirstPosition[pm, tgt, {0}]];
  If[pos > 0, Return[UnitVector[3, pos]]];
  Which[KeyExistsQ[rules3, tgt], expr = rules3[tgt],
        KeyExistsQ[rules4, tgt], expr = rules4[tgt],
        KeyExistsQ[fresh, tgt], expr = fresh[tgt],
        True, Return[$Missing[nu]]];
  Table[Together[Coefficient[expr, m]], {m, pm}] /. kin /. $d -> d
];

(* 正确的 U: 对 {1,3},{1,4},{2,3},{2,4},{1,5},{2,5},{3,5},{4,5} *)
ushifts = {{1,0,1,0,0}, {1,0,0,1,0}, {0,1,1,0,0}, {0,1,0,1,0},
           {1,0,0,0,1}, {0,1,0,0,1}, {0,0,1,0,1}, {0,0,0,1,1}};
uTerms[nu0_] := Table[
  kc = Times @@ MapThread[If[#1 > 0, nu0[[#2]], 1] &, {sh, Range[5]}];
  If[kc =!= 0, {kc, nu0 + sh}, Nothing], {sh, ushifts}];

seeds = {{1,0,1,0,0}, {1,0,1,0,1}, {1,-1,1,-1,1}};
R3 = Table[Sum[t[[1]] coeff3[t[[2]]], {t, uTerms[sd]}], {sd, seeds}];
If[MemberQ[R3, _Missing, Infinity], Print["MISSING in R3!"]; Quit[]];
Print["R3 = ", MatrixForm[Factor[R3]]];
Print["det R3 = ", Factor[Det[R3]]];

testNu[nu0_] := Module[{terms, c0, sumC, va},
  terms = uTerms[nu0];
  c0 = coeff3[nu0];
  sumC = Sum[t[[1]] coeff3[t[[2]]], {t, terms}];
  If[MemberQ[sumC, _Missing, Infinity] || !VectorQ[c0], Print[nu0, " MISSING"]; Return[]];
  va = Together[(c0 /. d -> d - 2) . R3 - sumC];
  Print["target ", nu0, ": holds? ", va === {0, 0, 0},
        If[va =!= {0,0,0}, "  |diff|@d=17/5: " <> ToString[N[Max[Abs[va /. d -> 17/5]]]], ""]]
];
testNu[{1, 0, 1, 0, 1}];    (* master 5 (循环对照) *)
testNu[{1, -1, 1, -1, 1}];  (* master 6 (循环对照) *)
testNu[{1, -2, 1, 0, 1}];
testNu[{1, -3, 1, 0, 1}];
testNu[{1, 0, 1, -3, 1}];
testNu[{1, -2, 1, -1, 1}];
testNu[{1, -1, 1, -2, 1}];
Print["DONE"];
