(* test_corrected_U.wl — 用图论修正的 U 测试系数恒等式 *)
(* 正确 U = (x1+x2)(x3+x4) + x5(x1+x2+x3+x4): 单项式对 = {1,3},{1,4},{2,3},{2,4},{1,5},{2,5},{3,5},{4,5} *)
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
Get["../SR212m3/sr212_3m_drr8.mx"];
norm = {x_Symbol /; SymbolName[x] === "d" :> d};
R = (CM /. norm); Clear[CM];
R[[1]] = UnitVector[8, 1] (d-2)^2/(4 msq^2);
R = R /. kin;
m8 = {j["SR212m3",1,0,1,0,0], j["SR212m3",1,1,1,0,0], j["SR212m3",0,1,0,1,1], j["SR212m3",0,1,-1,1,1],
      j["SR212m3",1,0,1,0,1], j["SR212m3",1,-1,1,-1,1], j["SR212m3",1,1,1,1,0], j["SR212m3",1,1,1,1,1]};
posOf[m_] := First[FirstPosition[m8, m, 0]];
coeffVec[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], expr, v = ConstantArray[0, 8], src},
  Which[KeyExistsQ[rules3, tgt], src = {rules3, mast3},
        KeyExistsQ[rules4, tgt], src = {rules4, mast4},
        True, Return[$Missing[nu]]];
  expr = src[[1]][tgt];
  Do[pp = posOf[m]; If[pp > 0, v[[pp]] = Coefficient[expr, m]], {m, src[[2]]}];
  v /. kin /. $d -> d
];

(* 修正 U 的单项式 (系数全 1) *)
correctedShifts = {{1,0,1,0,0}, {1,0,0,1,0}, {0,1,1,0,0}, {0,1,0,1,0},
                   {1,0,0,0,1}, {0,1,0,0,1}, {0,0,1,0,1}, {0,0,0,1,1}};
testNu[nu0_] := Module[{terms, c0, sumC, va},
  terms = Table[
    kc = Times @@ MapThread[If[#1 > 0, nu0[[#2]], 1] &, {sh, Range[5]}];
    If[kc =!= 0, {kc, nu0 + sh}, Nothing],
    {sh, correctedShifts}];
  Print["target ", nu0, " 修正伙伴: ", terms[[All, 2]]];
  c0 = coeffVec[nu0];
  If[c0 === $Missing[nu0], Print["  target missing"]; Return[]];
  sumC = Sum[t[[1]] coeffVec[t[[2]]], {t, terms}];
  If[MemberQ[sumC, _Missing, Infinity], Print["  MISSING partner data"]; Return[]];
  va = Together[(c0 /. d -> d - 2) . R - sumC];
  Print["  identity (corrected U) holds? ", va === ConstantArray[0, 8],
        "   max|diff| @d=17/5: ", N[Max[Abs[va /. d -> 17/5]]]]
];
testNu[{1, -2, 1, 0, 1}];
testNu[{1, -3, 1, 0, 1}];
Print["DONE"];
