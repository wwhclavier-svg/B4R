(* test_R3.wl — 自洽小闭环: 修正 U → 3×3 R → 系数恒等式 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
kin = {msq -> 1, s -> 3/2};

(* 1. 新鲜约化 M5 的三个修正伙伴 (rank-0 dot-2) *)
rank0targets = {j["SR212m3",2,0,2,0,1], j["SR212m3",2,0,1,0,2], j["SR212m3",1,0,2,0,2]};
pm = {j["SR212m3",1,0,1,0,0], j["SR212m3",1,0,1,0,1], j["SR212m3",1,-1,1,-1,1]};
res = BladeReduce[Topology["SR212m3", kin], rank0targets, pm, "Numeric" -> kin];
fresh = Association[res["Rules"]];
Print["fresh masters: ", res["Masters"]];

Get["../SR212m3/sr212_3m_isp_rules_v3.mx"]; rules3 = rulesA; Clear[rulesA, mast, targets];
Get["../SR212m3/sr212_3m_isp_rules_v4.mx"]; rules4 = rulesA; Clear[rulesA, mast, targets];
m3 = pm;
coeff3[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], expr},
  Which[KeyExistsQ[rules3, tgt], expr = rules3[tgt],
        KeyExistsQ[rules4, tgt], expr = rules4[tgt],
        KeyExistsQ[fresh, tgt], expr = fresh[tgt],
        True, Return[$Missing[nu]]];
  Table[Together[Coefficient[expr, m]], {m, m3}] /. kin /. $d -> d
];

(* 2. 修正 U (图论 2-森林): 单项式对 *)
ushifts = {{1,0,1,0,0}, {1,0,0,1,0}, {0,1,1,0,0}, {0,1,0,1,0},
           {1,0,0,0,1}, {0,1,0,0,1}, {0,0,1,0,1}, {0,0,0,1,1}};
uTerms[nu0_] := Table[
  kc = Times @@ MapThread[If[#1 > 0, nu0[[#2]], 1] &, {sh, Range[5]}];
  If[kc =!= 0, {kc, nu0 + sh}, Nothing],
  {sh, ushifts}];

(* 3. 建 R3: M_i(d-2) = Σ_j R3[[i,j]] M_j(d) *)
seeds = {{1,0,1,0,0}, {1,0,1,0,1}, {1,-1,1,-1,1}};
R3 = Table[
  Sum[t[[1]] coeff3[t[[2]]], {t, uTerms[sd]}],
  {sd, seeds}];
If[MemberQ[R3, _Missing, Infinity], Print["MISSING data in R3 build"]];
Print["R3 = ", MatrixForm[Factor[R3]]];
Print["det R3 = ", Factor[Det[R3]]];

(* 4. 恒等式检验 *)
testNu[nu0_] := Module[{terms, c0, sumC, va},
  terms = uTerms[nu0];
  c0 = coeff3[nu0];
  sumC = Sum[t[[1]] coeff3[t[[2]]], {t, terms}];
  If[MemberQ[sumC, _Missing, Infinity] || c0 === $Missing[nu0], Print[nu0, " MISSING"]; Return[]];
  va = Together[(c0 /. d -> d - 2) . R3 - sumC];
  Print["target ", nu0, ": identity holds? ", va === {0, 0, 0},
        If[va =!= {0,0,0}, "   max|diff|@d=17/5: " <> ToString[N[Max[Abs[va /. d -> 17/5]]]], ""]]
];
testNu[{1, -2, 1, 0, 1}];
testNu[{1, -3, 1, 0, 1}];
testNu[{1, 0, 1, -3, 1}];
testNu[{1, -2, 1, -1, 1}];
Print["DONE"];
