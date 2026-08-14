(* fidev_drr_check.wl — 用修复后的 FIDev RaisingDRR 重建 R3 并检验恒等式 (⋆) *)
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
kin = {msq -> 1, s -> 3/2};
pm = {j["SR212m3",1,0,1,0,0], j["SR212m3",1,0,1,0,1], j["SR212m3",1,-1,1,-1,1]};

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

(* 从 FIDev RaisingDRR 直接取 shift 规则 *)
pd = {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq};
{pre, shiftRules} = FIDev`FIDRR`RaisingDRR[pd, {l1, l2}, {p}, {p^2 -> s}];
Print["prefactor(d) = ", pre[d]];
(* rule 形式: coeff * n[i].. -> exponents; 在 nu0 处取值 *)
uTerms[nu0_] := Table[
  sh = rule[[2]];
  kc = (rule[[1]] /. FIDev`FIDRR`Private`n[i_] :> nu0[[i]]);
  If[kc =!= 0, {kc, nu0 + sh}, Nothing], {rule, shiftRules}];

seeds = {{1,0,1,0,0}, {1,0,1,0,1}, {1,-1,1,-1,1}};
R3 = Table[Sum[t[[1]] coeff3[t[[2]]], {t, uTerms[sd]}], {sd, seeds}];
If[MemberQ[R3, _Missing, Infinity], Print["MISSING in R3!"]; Quit[]];
Print["det R3 = ", Factor[Det[R3]]];

testNu[nu0_] := Module[{terms, c0, sumC, va},
  terms = uTerms[nu0];
  c0 = coeff3[nu0];
  sumC = Sum[t[[1]] coeff3[t[[2]]], {t, terms}];
  If[MemberQ[sumC, _Missing, Infinity] || !VectorQ[c0], Print[nu0, " MISSING"]; Return[]];
  va = Together[(c0 /. d -> d - 2) . R3 - sumC];
  Print["target ", nu0, ": holds? ", va === {0, 0, 0}]
];
testNu[{1, 0, 1, 0, 1}];
testNu[{1, -1, 1, -1, 1}];
testNu[{1, -2, 1, 0, 1}];
testNu[{1, -3, 1, 0, 1}];
testNu[{1, 0, 1, -3, 1}];
testNu[{1, -2, 1, -1, 1}];
testNu[{1, -1, 1, -2, 1}];
Print["DONE"];
