(* test_T_amflow.wl — 函数级判决: Tarasov raising 恒等式, AMFlow generic d *)
(* d = 9/2 - 2eps (d-2 = 5/2 - 2eps). 检验 3 个对象: master5, master6, 极点目标 *)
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
Get["../SR212m3/sr212_3m_amflow_generic.mx"];   (* results = {{d0, {m1,m2,m3}}, ...} *)
mUp = First[Select[results, First[#] == 9/2 &]][[2]];
mDn = First[Select[results, First[#] == 5/2 &]][[2]];
Print["M(9/2-2e): ", mUp];
Print["M(5/2-2e): ", mDn];

coeff3[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], src, expr},
  Which[KeyExistsQ[rules3, tgt], src = {rules3, mast3},
        KeyExistsQ[rules4, tgt], src = {rules4, mast4},
        True, Return[$Missing[nu]]];
  expr = src[[1]][tgt];
  Table[Together[Coefficient[expr, m]], {m, src[[2]]}] /. kin /. $d -> d
];

{prefR, rulesR} = RaisingDRR[top];
partners[nu0_] := Module[{nSub},
  nSub = Table[Symbol["FIDev`FIDRR`Private`n"][i] -> nu0[[i]], {i, 5}];
  Table[kc = (mon[[1]] /. nSub) /. kin;
    If[kc =!= 0, {kc, nu0 + mon[[2]]}, Nothing], {mon, rulesR}]
];

testTarget[nu0_, cvec_] := Module[{terms, lhs, rhs, ddd},
  terms = partners[nu0];
  If[AnyTrue[terms, coeff3[#[[2]]] === $Missing[#[[2]]] &], Print[nu0, " missing partners"]; Return[]];
  (* LHS: c(d-2).M(d-2), d = 9/2-2e -> d-2 = 5/2-2e *)
  lhs = Sum[Series[cvec[[i]] /. d -> 5/2 - 2 e, {e, 0, 1}] * mDn[[i]], {i, 3}];
  rhs = Sum[t[[1]] Sum[Series[t2[[i]] /. d -> 9/2 - 2 e, {e, 0, 1}] * mUp[[i]], {i, 3}],
            {t, terms}, {t2, {coeff3[t[[1, 2]]]}}];
  rhs = Sum[terms[[a, 1]] Sum[Series[coeff3[terms[[a, 2]]][[i]] /. d -> 9/2 - 2 e, {e, 0, 1}] * mUp[[i]], {i, 3}], {a, Length[terms]}];
  ddd = Series[Normal[lhs - rhs], {e, 0, 1}];
  Print["target ", nu0, ":"];
  Print["  LHS = ", Series[Normal[lhs], {e, 0, 1}]];
  Print["  RHS = ", Series[Normal[rhs], {e, 0, 1}]];
  Print["  diff = ", Chop[ddd, 10^-6]];
];

testTarget[{1,0,1,0,1}, {1, 0, 0}];    (* master 5: c = e1 *)
testTarget[{1,-1,1,-1,1}, {0, 0, 1}];  (* master 6: c = e3 *)
testTarget[{1,-3,1,0,1}, coeff3[{1,-3,1,0,1}]];  (* 极点目标 *)
Print["DONE"];
