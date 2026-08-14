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
w43 = First[NullSpace[Transpose[R3 /. d -> 4/3]]];
w2 = First[NullSpace[Transpose[R3 /. d -> 2]]];
Print["w(4/3) = ", w43, "   w(2) = ", w2];
(* rank-5 目标残量 *)
Do[
  c0 = coeff3[nu];
  r23m = Together[(d + 2/3) c0] /. d -> -2/3;   (* -2/3 处残量 *)
  r2m = Together[(d + 2) c0] /. d -> -2;        (* -2 处残量 *)
  Print[nu, ": Res(-2/3) = ", r23m, "  平行 w(4/3)? ", Together[r23m/w43] // SameQ @@ # &,
        "   Res(-2) = ", r2m, "  平行 w(2)? ", If[Count[r2m, 0] == 2, First[DeleteCases[r2m, 0]] =!= 0 && "check", "?"]],
  {nu, {{1,-5,1,0,1}, {1,-4,1,-1,1}, {1,-3,1,-2,1}}}];
(* 平行性直接判定 *)
Do[
  c0 = coeff3[nu];
  r = Together[(d + 2/3) c0] /. d -> -2/3;
  ratio = Quiet[Together[r/w43]];
  Print[nu, "  Res(-2/3)/w(4/3) = ", ratio, "  平行? ", Length[DeleteDuplicates[ratio]] == 1],
  {nu, {{1,-5,1,0,1}, {1,-4,1,-1,1}, {1,-3,1,-2,1}}}];
Print["DONE"];
