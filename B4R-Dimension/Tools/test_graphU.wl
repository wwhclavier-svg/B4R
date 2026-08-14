(* test_graphU.wl — 用 sunrise 图论 U = x1x3+x1x5+x3x5 重建 R3 并检验恒等式 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
kin = {msq -> 1, s -> 3/2};
pm = {j["SR212m3",1,0,1,0,0], j["SR212m3",1,0,1,0,1], j["SR212m3",1,-1,1,-1,1]};

(* 1. 补充约化: 图论 U 移位产生的、不在 v3/v4 的目标 *)
extra = {j["SR212m3",2,0,2,0,0],   (* M1 伙伴 *)
         j["SR212m3",2,0,2,0,1], j["SR212m3",2,0,1,0,2], j["SR212m3",1,0,2,0,2]};  (* M5 伙伴 *)
res = BladeReduce[Topology["SR212m3", kin], extra, pm, "Numeric" -> kin];
fresh = Association[res["Rules"]];
Print["fresh masters = pm? ", res["Masters"] === pm];

Get["../SR212m3/sr212_3m_isp_rules_v3.mx"]; rules3 = rulesA; Clear[rulesA, mast, targets];
Get["../SR212m3/sr212_3m_isp_rules_v4.mx"]; rules4 = rulesA; Clear[rulesA, mast, targets];

(* 主积分自身 -> 单位向量 *)
masterPos[m_] := First[FirstPosition[pm, m, 0]];
coeff3[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], mp, expr},
  mp = masterPos[tgt];
  If[mp > 0, Return[UnitVector[3, mp]]];
  Which[KeyExistsQ[rules3, tgt], expr = rules3[tgt],
        KeyExistsQ[rules4, tgt], expr = rules4[tgt],
        KeyExistsQ[fresh, tgt], expr = fresh[tgt],
        True, Return[$Missing[nu]]];
  Table[Together[Coefficient[expr, m]], {m, pm}] /. kin /. $d -> d
];

(* 2. 图论 U 移位 (prefactor (-1)^L = 1) *)
gshifts = {{1,0,1,0,0}, {1,0,0,0,1}, {0,0,1,0,1}};
gTerms[nu0_] := Table[
  kc = Times @@ MapThread[If[#1 > 0, nu0[[#2]], 1] &, {sh, Range[5]}];
  If[kc =!= 0, {kc, nu0 + sh}, Nothing],
  {sh, gshifts}];

(* 3. 建 R3 *)
seeds = {{1,0,1,0,0}, {1,0,1,0,1}, {1,-1,1,-1,1}};
R3 = Table[Sum[t[[1]] coeff3[t[[2]]], {t, gTerms[sd]}], {sd, seeds}];
If[MemberQ[R3, _Missing, Infinity], Print["MISSING in R3!"]];
Print["R3 = ", MatrixForm[Factor[R3]]];
Print["det R3 = ", Factor[Det[R3]]];

(* 4. 恒等式 *)
testNu[nu0_] := Module[{terms, c0, sumC, va},
  terms = gTerms[nu0];
  c0 = coeff3[nu0];
  sumC = Sum[t[[1]] coeff3[t[[2]]], {t, terms}];
  If[MemberQ[sumC, _Missing, Infinity] || c0 === $Missing[nu0], Print[nu0, " MISSING"]; Return[]];
  va = Together[(c0 /. d -> d - 2) . R3 - sumC];
  Print["target ", nu0, ": holds? ", va === {0, 0, 0},
        If[va =!= {0,0,0}, "  |diff|@d=17/5: " <> ToString[N[Max[Abs[va /. d -> 17/5]]]], ""]]
];
testNu[{1, 0, 1, 0, 1}];    (* master 5 对照 *)
testNu[{1, -1, 1, -1, 1}];  (* master 6 对照 *)
testNu[{1, -2, 1, 0, 1}];   (* rank 2 *)
testNu[{1, -3, 1, 0, 1}];   (* rank 3 极点目标 *)
testNu[{1, 0, 1, -3, 1}];   (* rank 3 极点目标 *)
testNu[{1, -2, 1, -1, 1}];  (* rank 3 极点目标 *)
Print["DONE"];
