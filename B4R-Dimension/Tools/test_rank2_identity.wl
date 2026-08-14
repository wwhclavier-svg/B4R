(* test_rank2_identity.wl — 系数恒等式: nu={1,-2,1,0,1} (rank 2), 伙伴全在 v3 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
top = Topology["SR212m3"];
kin = {msq -> 1, s -> 3/2};
Get["../SR212m3/sr212_3m_isp_rules_v3.mx"];
mast3 = mast;
m8 = {j["SR212m3",1,0,1,0,0], j["SR212m3",1,1,1,0,0], j["SR212m3",0,1,0,1,1], j["SR212m3",0,1,-1,1,1],
      j["SR212m3",1,0,1,0,1], j["SR212m3",1,-1,1,-1,1], j["SR212m3",1,1,1,1,0], j["SR212m3",1,1,1,1,1]};
posOf[m_] := First[FirstPosition[m8, m, 0]];
coeffVec[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], expr, v = ConstantArray[0, 8]},
  If[!KeyExistsQ[rulesA, tgt], Return[$Missing[nu]]];
  expr = rulesA[tgt];
  Do[pp = posOf[m]; If[pp > 0, v[[pp]] = Coefficient[expr, m]], {m, mast3}];
  v /. kin /. $d -> d
];
Get["../SR212m3/sr212_3m_drr8.mx"];
norm = {x_Symbol /; SymbolName[x] === "d" :> d};
R = (CM /. norm); Clear[CM];
R[[1]] = UnitVector[8, 1] (d-2)^2/(4 msq^2);
R = R /. kin;

{prefR, rulesR} = RaisingDRR[top];
testNu[nu0_] := Module[{nSub, terms, c0, sumC, va},
  nSub = Table[Symbol["FIDev`FIDRR`Private`n"][i] -> nu0[[i]], {i, 5}];
  terms = Table[kc = (mon[[1]] /. nSub) /. kin;
    If[kc =!= 0, {kc, nu0 + mon[[2]]}, Nothing], {mon, rulesR}];
  Print["target ", nu0, " partners: ", terms[[All, 2]]];
  c0 = coeffVec[nu0];
  If[c0 === $Missing[nu0], Print["  target not in v3"]; Return[]];
  sumC = Sum[t[[1]] coeffVec[t[[2]]], {t, terms}];
  If[MemberQ[sumC, _Missing, Infinity], Print["  MISSING partner"]; Return[]];
  va = Together[(c0 /. d -> d - 2) . R - sumC];
  Print["  identity holds? ", va === ConstantArray[0, 8], "   max|diff| @d=3: ",
        Max[Abs[va /. d -> 3]] // N]
];
testNu[{1, -2, 1, 0, 1}];
testNu[{1, -1, 1, 0, 1}];
Print["DONE"];
