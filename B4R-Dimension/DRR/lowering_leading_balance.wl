(* lowering_leading_balance.wl — 完整首阶平衡验证: r.L0 = pref0 (b0 r + sum_ISP b_beta r_beta) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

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

pref0 = (4/s) /. kinH;              (* lim d^2 pref = 4/s *)
b0 = ((-(msq/4))*(msq - s)^2) /. kinH;  (* B0 系数 *)
pref0b0 = pref0*b0;
Print["pref0 = ", pref0, "  b0 = ", b0, "  pref0*b0 = ", pref0b0];

(* ISP-only shifts: term 13 {0,-2,0,-1,0} b=-1/4; term 16 {0,-1,0,-2,0} b=-1/4; term 18 {0,-1,0,-1,0} b=(3msq+s)/4 *)
ispBeta = {{{0, -2, 0, -1, 0}, -1/4}, {{0, -1, 0, -2, 0}, -1/4}, {{0, -1, 0, -1, 0}, (3 msq + s)/4}};
ispBeta = Map[{#[[1]], #[[2]] /. kinH} &, ispBeta];

leadVec[nu_List] := Module[{c8, dot},
  c8 = Table[Together[Coefficient[hr[j[fam, Sequence @@ nu]], m]], {m, masters}] /. kinH /. $d -> d;
  dot = (nu[[1]] - 1) + (nu[[3]] - 1) + (nu[[5]] - 1);
  Table[Limit[c8[[i]]/d^dot, d -> Infinity], {i, 8}]
];

Print["### 完整首阶平衡: ||r.L0 - pref0 (b0 r + sum b_beta r_beta)|| ###"];
Do[
  nu = tg;
  r = leadVec[nu];
  If[Norm[r] < 10^-8, Print["  ", nu, "  r=0 skip"]; Continue[]];
  lhs = r . L0;
  rhs = pref0*b0*r;
  okAll = True;
  Do[
    sh = ispBeta[[k, 1]]; bc = ispBeta[[k, 2]];
    nup = nu + sh;
    If[!KeyExistsQ[hr, j[fam, Sequence @@ nup]], Print["  MISSING partner ", nup]; okAll = False; Break[]];
    rp = leadVec[nup];
    rhs = rhs + pref0*bc*rp,
    {k, Length[ispBeta]}];
  Print["  ", ToString[nu, InputForm], "  ||lhs - rhs|| = ",
    If[okAll, Norm[lhs - rhs], "N/A (missing partners)"],
    "   ||lhs|| = ", Norm[lhs],
    "   ||r.(L0-pref0 b0 I)|| = ", Norm[r . (L0 - pref0b0*IdentityMatrix[8])]],
  {tg, {{2, 0, 2, -4, 2}, {2, -1, 2, -3, 2}, {3, 0, 2, -4, 1}, {4, 0, 1, -4, 1}}}];

Print["DONE"];
