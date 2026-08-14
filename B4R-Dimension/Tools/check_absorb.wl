Off[General::shdw];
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
ushifts = {{1,0,1,0,0}, {1,0,0,1,0}, {0,1,1,0,0}, {0,1,0,1,0},
           {1,0,0,0,1}, {0,1,0,0,1}, {0,0,1,0,1}, {0,0,0,1,1}};
uTerms[nu0_] := Table[
  kc = Times @@ MapThread[If[#1 > 0, nu0[[#2]], 1] &, {sh, Range[5]}];
  If[kc =!= 0, {kc, nu0 + sh}, Nothing], {sh, ushifts}];
seeds = {{1,0,1,0,0}, {1,0,1,0,1}, {1,-1,1,-1,1}};
R3 = Table[Sum[t[[1]] coeff3[t[[2]]], {t, uTerms[sd]}], {sd, seeds}];

(* 极点目标 j[1,-3,1,0,1] 的残量 *)
c0 = coeff3[{1,-3,1,0,1}];
r23 = Together[(d - 2/3) c0] /. d -> 2/3;   (* 2/3 处残量 *)
r0 = Together[d c0] /. d -> 0;              (* 0 处残量 *)
Print["Res(2/3) = ", r23, "   Res(0) = ", r0];
Do[
  Rv = R3 /. d -> dstar;
  Print["d* = ", dstar, ": det = ", Det[Rv],
        "   leftNull = ", NullSpace[Transpose[Rv]],
        "   r(2/3).R(8/3)-check... r23.R(d*) = ", Together[r23 . Rv],
        "   r0.R(d*) = ", Together[r0 . Rv]],
  {dstar, {8/3, 2, 4/3, 3}}];
Print["DONE"];
