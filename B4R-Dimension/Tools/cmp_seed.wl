Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
kin = {msq -> 1, s -> 3/2};
Get["../SR212m3/sr212_3m_isp_rules_v3.mx"]; rules3 = rulesA; mast3 = mast; Clear[rulesA, mast, targets];
Get["../SR212m3/sr212_3m_isp_rules_v4.mx"]; rules4 = rulesA; mast4 = mast; Clear[rulesA, mast, targets];
coeff3[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], expr, src},
  Which[KeyExistsQ[rules3, tgt], src = {rules3, mast3},
        KeyExistsQ[rules4, tgt], src = {rules4, mast4},
        True, Return[$Missing[nu]]];
  expr = src[[1]][tgt];
  Table[Together[Coefficient[expr, m]], {m, src[[2]]}] /. kin /. $d -> d
];
(* rank-2 seed 的伙伴 (k, nu): 来自 check_seed3 输出 *)
terms = {{-2, {2,-1,1,0,1}}, {1, {2,-2,1,0,2}}, {-2, {1,-1,2,0,1}}, {-2, {1,-1,1,0,2}}, {1, {1,-2,2,0,2}}};
sumC = Sum[t[[1]] coeff3[t[[2]]], {t, terms}];
drRow = {(-21764 + 26192*d - 7473*d^2)/600, (-7478 + 7831*d - 2025*d^2)/300, ((-4 + 3*d)*(-179 + 83*d))/75};
Print["我的 Σk c_partners: ", Factor[sumC]];
Print["FIDev seed DR 行:   ", Factor[drRow]];
Print["一致? ", Together[sumC - drRow] === {0, 0, 0}];
(* LHS: c_nu(d-2).R(d) 的 {1,5,6} 分量 *)
Get["../SR212m3/sr212_3m_drr8.mx"];
norm = {x_Symbol /; SymbolName[x] === "d" :> d};
R = (CM /. norm); R[[1]] = UnitVector[8, 1] (d-2)^2/(4 msq^2); R = R /. kin;
c0 = ConstantArray[0, 8];
expr = rules3[j["SR212m3", 1, -2, 1, 0, 1]];
Do[pp = {1, 5, 6}[[i]]; c0[[pp]] = Coefficient[expr, mast3[[i]]], {i, 3}];
c0 = c0 /. kin /. $d -> d;
lhs = Together[(c0 /. d -> d - 2) . R][[{1, 5, 6}]];
Print["LHS c(d-2).R(d)|{1,5,6}: ", Factor[lhs]];
Print["LHS == FIDev 行? ", Together[lhs - drRow] === {0, 0, 0}];
Print["DONE"];
