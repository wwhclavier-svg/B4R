(* lowering_full_identity.wl — 决定性: 约化全部 27-shift 伙伴 + 完整恒等式数值验证 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};

pd = {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq};
{pref, shiftRules} = FIDev`FIDRR`LoweringDRR[pd, {l1, l2}, {p}, {p^2 -> s}];
Print["prefactor(d) = ", pref[d], "   #shifts = ", Length[shiftRules]];

Get["../SR212m3/sr212m3_lowering_v2.mx"];
lmk = LM /. kinH;
Get["../SR212m3/sr212_3m_highdotrank.mx"];
hr = rulesA; Clear[rulesA, mast, effM];

nu0 = {4, 0, 1, -3, 1};
(* 全部伙伴: nu0 + shift (shift 有负分量) *)
allPartners = DeleteDuplicates[Table[nu0 + shiftRules[[k, 2]], {k, Length[shiftRules]}]];
missing = Select[allPartners, !KeyExistsQ[hr, j[fam, Sequence @@ #]] &];
Print["partners: ", Length[allPartners], "  missing: ", Length[missing]];
Do[Print["  missing: ", ToString[missing[[k]], InputForm]], {k, Length[missing]}];

If[Length[missing] > 0,
  res = TimeConstrained[BladeReduce[Topology["SR212m3", kinH],
    j[fam, Sequence @@ #] & /@ missing, masters, "Numeric" -> kinH], 5400, $Aborted];
  If[res === $Aborted || !AssociationQ[res] || !KeyExistsQ[res, "Rules"], Print["reduction FAILED"]; Quit[]];
  hr = Join[hr, Association[res["Rules"]]];
  Print["reduced: ", Length[res["Rules"]]]];

coeff[nu_List] := Table[Together[Coefficient[hr[j[fam, Sequence @@ nu]], m]], {m, masters}] /. kinH /. $d -> d;
D0 = 10.0^6;
c8 = coeff[nu0];
lhs = (c8 /. d -> D0 + 2) . (lmk /. d -> D0);
Print["||lhs|| = ", Norm[lhs]];

(* 完整 RHS: 全部 27 项 *)
rhs = Table[0.0, {8}];
Do[
  sh = shiftRules[[k, 2]];
  cc = (shiftRules[[k, 1]] /. kinH);
  nup = nu0 + sh;
  If[!KeyExistsQ[hr, j[fam, Sequence @@ nup]], Print["STILL MISSING ", nup]; Continue[]];
  cp = coeff[nup];
  rhs = rhs + pref[D0]*cc*(cp /. d -> D0),
  {k, Length[shiftRules]}];
Print["||lhs - rhs|| = ", Norm[lhs - rhs], "   (应 ~ 0)"];

(* 首阶项逐一: 各 shift 的数值贡献 + 伙伴 max 度 *)
Print["### per-shift contributions at d = ", D0, " ###"];
Do[
  sh = shiftRules[[k, 2]];
  cc = (shiftRules[[k, 1]] /. kinH);
  nup = nu0 + sh;
  If[!KeyExistsQ[hr, j[fam, Sequence @@ nup]], Continue[]];
  cp = coeff[nup];
  degs = Table[If[cp[[i]] === 0, -Infinity,
    Exponent[Numerator[Together[cp[[i]]]], d] - Exponent[Denominator[Together[cp[[i]]]], d]], {i, 8}];
  maxd = Max[degs];
  val = pref[D0]*cc*(cp /. d -> D0);
  If[maxd >= 3 || Norm[val] > 10^-8*Norm[lhs],
    Print["  shift ", ToString[sh, InputForm], "  b=", Together[cc],
      "  partner ", ToString[nup, InputForm], "  maxdeg=", maxd,
      "  contrib norm=", Norm[val]]],
  {k, Length[shiftRules]}];

Print["DONE"];
