(* diff_pattern.wl — 恒等式偏差的结构分析 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
top = Topology["SR212m3"];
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
{prefR, rulesR} = RaisingDRR[top];
analyze[nu0_] := Module[{nSub, terms, c0, sumC, va, ratios},
  nSub = Table[Symbol["FIDev`FIDRR`Private`n"][i] -> nu0[[i]], {i, 5}];
  terms = Table[kc = (mon[[1]] /. nSub) /. kin;
    If[kc =!= 0, {kc, nu0 + mon[[2]]}, Nothing], {mon, rulesR}];
  c0 = coeffVec[nu0];
  sumC = Sum[t[[1]] coeffVec[t[[2]]], {t, terms}];
  va = Together[(c0 /. d -> d - 2) . R - sumC];
  Print["target ", nu0, ":"];
  Print["  diff = ", Factor[va]];
  (* 偏差是否正比于 c_nu(d) 或 c_nu(d-2)? *)
  ratios = Table[If[c0[[i]] =!= 0 && va[[i]] =!= 0, Together[va[[i]]/c0[[i]]], "-"], {i, 8}];
  Print["  diff/c_nu(d) ratios: ", ratios];
  ratios2 = Table[If[c0[[i]] =!= 0 && va[[i]] =!= 0, Together[va[[i]]/(c0[[i]] /. d -> d-2)], "-"], {i, 8}];
  Print["  diff/c_nu(d-2) ratios: ", ratios2];
];
analyze[{1, -2, 1, 0, 1}];
analyze[{1, -3, 1, 0, 1}];
Print["DONE"];
