(* lowering_infinity_balance.wl — lowering 差分方程在 kappa=0 的首阶平衡 + B0 项检验 *)
(* 2026-08-14: 用户论证 — RHS 有 d^-L 因子 + beta 压低幂次 => RHS 发散好于 LHS =>
   LHS 发散须被 detL 的 kappa-零点吸收 => 对多项式部分加约束 (齐次?) *)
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

(* --- [A] LoweringDRR 的 Baikov 结构: prefactor 与 shiftRules (b_beta) --- *)
Print["### [A] Baikov structure from LoweringDRR ###"];
pd = {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq};
{pref, shiftRules} = FIDev`FIDRR`LoweringDRR[pd, {l1, l2}, {p}, {p^2 -> s}];
Print["  prefactor(d) = ", pref[d]];
Print["  pref0 = lim d^2 pref(d) = ", Limit[d^2*pref[d], d -> Infinity]];
Print["  # shiftRules = ", Length[shiftRules]];
Print["  shiftRules (coeff form, n[i] = index):"];
Do[
  Print["    term ", k, ": coeff = ", shiftRules[[k, 1]], "   shift = ", shiftRules[[k, 2]]],
  {k, Length[shiftRules]}];

(* --- [B] 增长向量与首阶平衡 --- *)
Print["### [B] leading-order balance at kappa=0 (dot=3 target) ###"];
Get["../SR212m3/sr212_3m_highdotrank.mx"];
hr = rulesA; Clear[rulesA, mast, effM];
Get["../SR212m3/sr212m3_lowering_v2.mx"];
lmk = LM /. kinH;
L0num = N[(lmk /. d -> 10.0^9)*10.0^18, 30];

leadVec[nu_List] := Module[{c8, dot},
  c8 = Table[Together[Coefficient[hr[j[fam, Sequence @@ nu]], m]], {m, masters}] /. kinH /. $d -> d;
  dot = (nu[[1]] - 1) + (nu[[3]] - 1) + (nu[[5]] - 1);
  Table[Limit[c8[[i]]/d^dot, d -> Infinity], {i, 8}]
];
nu0 = {4, 0, 1, -3, 1};
r = leadVec[nu0];
Print["  r (target {4,0,1,-3,1}, dot=3) = ", ToString[N[r, 6], InputForm]];

(* beta 项: 评估 shiftRules 的系数在 nu0 处的值 (B_operator 系数) 与增长向量 *)
Print["  beta terms with degree-preserving lowering (ISP-only {2,4}):"];
Do[
  sh = shiftRules[[k, 2]];
  cc = shiftRules[[k, 1]] /. FIDev`FIDRR`Private`n[i_] :> nu0[[i]];
  cc = cc /. kinH;
  nup = nu0 - sh;
  Print["    beta=", sh, "  b_beta(nu0) = ", Together[cc],
    "   partner ", nup, "  in rules? ", KeyExistsQ[hr, j[fam, Sequence @@ nup]]],
  {k, Length[shiftRules]}];

Print["DONE"];
