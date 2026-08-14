(* lowering_balance_final.wl — 最终: 重约化缺失伙伴 + 完整首阶平衡 + 逐分量残差 *)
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

Get["../SR212m3/sr212m3_lowering_v2.mx"];
lmk = LM /. kinH;
Get["../SR212m3/sr212_3m_highdotrank.mx"];
hr = rulesA; Clear[rulesA, mast, effM];

L0 = Table[Coefficient[Normal[Series[lmk[[i, j]] /. d -> 1/kap, {kap, 0, 8}]], kap, 2], {i, 8}, {j, 8}];
L0 = N[L0, 30];
pref0 = (4/s) /. kinH;
b0 = ((-(msq/4))*(msq - s)^2) /. kinH;
ispBeta = {{{0, -2, 0, -1, 0}, -1/4}, {{0, -1, 0, -2, 0}, -1/4}, {{0, -1, 0, -1, 0}, (3 msq + s)/4}};
ispBeta = Map[{#[[1]], #[[2]] /. kinH} &, ispBeta];

testTargets = {{2, 0, 2, -4, 2}, {4, 0, 1, -3, 1}, {3, 0, 2, -4, 1}, {5, 0, 1, -3, 1}};
missing = {};
Do[
  Do[
    nup = tg + ispBeta[[k, 1]];
    If[!KeyExistsQ[hr, j[fam, Sequence @@ nup]] && FreeQ[missing, nup], AppendTo[missing, nup]],
    {k, Length[ispBeta]}],
  {tg, testTargets}];
Print["missing partners: ", Length[missing], "  -> ", ToString /@ missing];
If[Length[missing] > 0,
  res = TimeConstrained[BladeReduce[Topology["SR212m3", kinH],
    j[fam, Sequence @@ #] & /@ missing, masters, "Numeric" -> kinH], 3600, $Aborted];
  If[res === $Aborted || !AssociationQ[res] || !KeyExistsQ[res, "Rules"], Print["reduction FAILED"]; Quit[]];
  hr = Join[hr, Association[res["Rules"]]];
  Print["reduced extra: ", Length[res["Rules"]], "; total: ", Length[hr]]];

coeff[nu_List] := Table[Together[Coefficient[hr[j[fam, Sequence @@ nu]], m]], {m, masters}] /. kinH /. $d -> d;
leadVec[nu_List] := Module[{c8, dot},
  c8 = coeff[nu];
  dot = (nu[[1]] - 1) + (nu[[3]] - 1) + (nu[[5]] - 1);
  Table[Limit[c8[[i]]/d^dot, d -> Infinity], {i, 8}]
];

Print["### complete leading-order balance + component residual ###"];
Do[
  nu = tg;
  r = leadVec[nu];
  lhs = r . L0;
  rhs = pref0*b0*r;
  okAll = True;
  Do[
    sh = ispBeta[[k, 1]]; bc = ispBeta[[k, 2]];
    nup = nu + sh;
    If[!KeyExistsQ[hr, j[fam, Sequence @@ nup]], okAll = False; Break[]];
    rhs = rhs + pref0*bc*leadVec[nup],
    {k, Length[ispBeta]}];
  If[okAll,
    resV = lhs - rhs;
    Print["  ", ToString[nu, InputForm], "  ||lhs-rhs|| = ", Norm[resV],
      "  (||lhs|| = ", Norm[lhs], ")  残量分量: ",
      ToString[Table[If[Abs[resV[[i]]] > 10^-9*Norm[lhs], {i, resV[[i]]}, Nothing], {i, 8}], InputForm]],
    Print["  ", ToString[nu, InputForm], "  MISSING partners"]],
  {tg, testTargets}];

Print["DONE"];
