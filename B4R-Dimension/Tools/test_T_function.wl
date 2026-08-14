(* test_T_function.wl — 函数级检验 Tarasov raising 恒等式 (极点目标) *)
(* J_ν(d-2) = Σ k_α J_{ν+α}(d), ν = {1,-3,1,0,1}, AMFlow 主积分 ε 展开 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
kin = {msq -> 1, s -> 3/2};
Get["../SR212m3/sr212_3m_isp_rules_v3.mx"]; rules3 = rulesA; mast3 = mast; Clear[rulesA, mast, targets];
Get["../SR212m3/sr212_3m_isp_rules_v4.mx"]; rules4 = rulesA; mast4 = mast; Clear[rulesA, mast, targets];
coeff3[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], src, expr},
  Which[KeyExistsQ[rules3, tgt], src = {rules3, mast3},
        KeyExistsQ[rules4, tgt], src = {rules4, mast4},
        True, Return[$Missing[nu]]];
  expr = src[[1]][tgt];
  Table[Together[Coefficient[expr, m]], {m, src[[2]]}] /. kin /. $d -> d
];
Get["../SR212m3/sr212_3m_amflow_cancel.mx"];
(* results[[i]] = {d0, m1, m2, m3, target} *)
mAt[d0_] := Module[{r = Select[results, First[#] == d0 &]},
  If[r === {}, Return[$Missing[d0]]]; Rest[Most[First[r]]]];

nu0 = {1, -3, 1, 0, 1};
terms = {{-3, {2,-2,1,0,1}}, {1, {2,-3,1,0,2}}, {-3, {1,-2,2,0,1}}, {-3, {1,-2,1,0,2}}, {1, {1,-3,2,0,2}}};
c0 = coeff3[nu0];
pc = Table[{t[[1]], coeff3[t[[2]]]}, {t, terms}];

(* d = D - 2 eps *)
seriesC[c_, D0_] := Series[c /. d -> D0 - 2 e, {e, 0, 2}];

Do[
  mUp = mAt[D0];        (* M(D - 2eps) *)
  mDn = mAt[D0 - 2];    (* M(D-2 - 2eps) *)
  Print["=== D = ", D0, " (d-2 = ", D0-2, ") ==="];
  If[mUp === $Missing[D0] || mDn === $Missing[D0-2], Print["missing AMFlow data"]; Continue[]];
  lhs = Sum[seriesC[c0[[i]], D0 - 2] * mDn[[i]], {i, 3}];
  rhs = Sum[t[[1]] * Sum[seriesC[t[[2]][[i]], D0] * mUp[[i]], {i, 3}], {t, pc}];
  lhsS = Series[Normal[lhs], {e, 0, 1}];
  rhsS = Series[Normal[rhs], {e, 0, 1}];
  Print["LHS J_nu(d-2) = ", lhsS];
  Print["RHS Σk J(d)   = ", rhsS];
  diff = Series[Normal[lhsS - rhsS], {e, 0, 1}];
  Print["diff = ", Chop[diff, 10^-8]],
  {D0, {2, 4/3}}];
Print["DONE"];
