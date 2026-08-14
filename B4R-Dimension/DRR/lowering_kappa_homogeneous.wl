(* lowering_kappa_homogeneous.wl — 检验: r 是否在 (L0 - pref0 b0 I) 的左零空间中 *)
(* 2026-08-14: 用户论证 — B0 移到 LHS 后, RHS 发散好于 LHS => r.(L0 - pref0 b0 I) = 0 *)
(* pref0 = lim d^2 pref = 4/s;  b0 = term27 coeff = -(msq/4)(msq-s)^2;  kin {1,3/2}: pref0 b0 = -1/6 *)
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

(* L0 = lim d^2 L(d) = 系数 of kap^2 in L(1/kap) *)
L0 = Table[Coefficient[Normal[Series[lmk[[i, j]] /. d -> 1/kap, {kap, 0, 8}]], kap, 2], {i, 8}, {j, 8}];
L0 = N[L0, 30];

pref0b0 = (4/s)*((-(msq/4))*(msq - s)^2) /. kinH;   (* = -1/6 *)
Print["pref0*b0 = ", pref0b0, "   => effective matrix L0 - pref0 b0 I = L0 + ", -pref0b0, " I"];

eff = L0 - pref0b0*IdentityMatrix[8];
Print["eigenvalues of L0: ", Eigenvalues[L0] // N];
Print["nullity(L0 - pref0 b0 I) = ", Length[NullSpace[eff]]];
Print["nullity(L0) = ", Length[NullSpace[L0]]];

leadVec[nu_List] := Module[{c8, dot},
  c8 = Table[Together[Coefficient[hr[j[fam, Sequence @@ nu]], m]], {m, masters}] /. kinH /. $d -> d;
  dot = (nu[[1]] - 1) + (nu[[3]] - 1) + (nu[[5]] - 1);
  Table[Limit[c8[[i]]/d^dot, d -> Infinity], {i, 8}]
];
Print["### r . (L0 - pref0 b0 I) for several targets ###"];
Do[
  nu = tg;
  r = leadVec[nu];
  rEff = r . eff;
  Print["  ", ToString[nu, InputForm], "  r = ", ToString[N[r, 5], InputForm],
    "  ||r.(L0-pref0 b0 I)|| = ", Norm[rEff],
    "  ||r.L0|| = ", Norm[r . L0]],
  {tg, {{4, 0, 1, -3, 1}, {4, -1, 1, -2, 1}, {5, 0, 1, -3, 1}, {2, 0, 2, -4, 2}, {3, -2, 2, -2, 1}}}];

(* 全目标统计: ||r.(L0 - pref0 b0 I)|| 分布 *)
Print["### all targets: ||r.(L0-pref0 b0 I)|| vs ||r.L0|| ###"];
stats = {};
Do[
  nu = Rest[List @@ tg];
  If[!KeyExistsQ[hr, j[fam, Sequence @@ nu]], Continue[]];
  r = leadVec[nu];
  If[Norm[r] < 10^-8, Continue[]];
  AppendTo[stats, {Norm[r . eff]/Norm[r], Norm[r . L0]/Norm[r]}],
  {tg, targets}];
Print["  min/max of ||r.eff||/||r|| : ", MinMax[stats[[All, 1]]]];
Print["  min/max of ||r.L0||/||r||  : ", MinMax[stats[[All, 2]]]];
Print["  count with ||r.eff||/||r|| < 0.01: ", Count[stats[[All, 1]], x_ /; x < 0.01],
  "  of ", Length[stats]];

Print["DONE"];
