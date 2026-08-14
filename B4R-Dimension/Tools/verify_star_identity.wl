(* verify_star_identity.wl — 直接检验 c_ν(d-2) R(d) = Σ_α k_α(ν) c_{ν+α}(d) *)
(* 目标: j[1,-3,1,0,1] (rank=3, 极点 {0,2/3}); 运动学 msq=1, s=3/2 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s},
  "Top" -> {1, 0, 1, 0, 1}
]];
top = Topology["SR212m3"];
kin = {msq -> 1, s -> 3/2};

(* --- 载入系数规则 (v3: dot<=2 rank<=3 ISP; v4: 扩展) --- *)
Get["../SR212m3/sr212_3m_isp_rules_v3.mx"]; rules3 = rulesA; mast3 = mast; Clear[rulesA, mast, targets];
Get["../SR212m3/sr212_3m_isp_rules_v4.mx"]; rules4 = rulesA; mast4 = mast; Clear[rulesA, mast, targets];

(* --- DRR 矩阵 (8x8, raising: M_i(d-2) = Σ_j R_ij(d) M_j(d)) --- *)
Get["../SR212m3/sr212_3m_drr8.mx"];
norm = {x_Symbol /; SymbolName[x] === "d" :> d};
R = CM /. norm; Clear[CM];
(* patch tadpole^2 row *)
R[[1]] = UnitVector[8, 1] (d-2)^2/(4 msq^2);

(* --- 主积分位置: 8-basis 中 j100→1, j101→5, j-1-11→6 --- *)
m8 = {j["SR212m3",1,0,1,0,0], j["SR212m3",1,1,1,0,0], j["SR212m3",0,1,0,1,1], j["SR212m3",0,1,-1,1,1],
      j["SR212m3",1,0,1,0,1], j["SR212m3",1,-1,1,-1,1], j["SR212m3",1,1,1,1,0], j["SR212m3",1,1,1,1,1]};
posOf[m_] := First[FirstPosition[m8, m, 0]];

(* 从 rules 构造 8 分量系数向量 (d 的函数) *)
coeffVec[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], expr, v = ConstantArray[0, 8], src},
  Which[KeyExistsQ[rules3, tgt], src = {rules3, mast3},
        KeyExistsQ[rules4, tgt], src = {rules4, mast4},
        True, Return[$Missing[nu]]];
  expr = src[[1]][tgt];
  Do[pp = posOf[m]; If[pp > 0, v[[pp]] = Coefficient[expr, m]], {m, src[[2]]}];
  v /. kin /. $d -> d
];

(* --- raising 移位及系数 (含 n_i 因子) --- *)
{prefR, rulesR} = RaisingDRR[top];
nu0 = {1, -3, 1, 0, 1};
nSub = Table[Symbol["FIDev`FIDRR`Private`n"][i] -> nu0[[i]], {i, 5}];
terms = Table[
  kc = (mon[[1]] /. nSub) /. kin;   (* coefficient with n_i substituted *)
  sh = mon[[2]];
  If[kc =!= 0, {kc, nu0 + sh}, Nothing],
  {mon, rulesR}];
Print["非零系数伙伴 (", Length[terms], "):"];
Do[Print["   k=", t[[1]], "  nu+al=", t[[2]]], {t, terms}];

c0 = coeffVec[nu0];
If[c0 === $Missing[nu0], Print["target missing"]; Quit[]];
c0 = c0 /. $d -> d;
Print["c_nu(d) = ", Factor[c0]];

(* --- Check 1: generic 点恒等式 --- *)
lhs[d0_] := (c0 /. d -> d0 - 2) . (R /. kin /. d -> d0);
rhs[d0_] := Sum[t[[1]] * coeffVec[t[[2]]] /. d -> d0, {t, terms}];
Do[
  diff = Together[lhs[d0] - rhs[d0]];
  Print["d=", d0, "  |LHS-RHS| = ", Norm[diff, Infinity] /. x_Rational :> N[x], "  ", diff],
  {d0, {7/3, 11/4, 19/5}}];

(* --- Check 2: d=8/3 处留数比较 --- *)
resC0 = Together[(d - 2/3) c0] /. d -> 2/3;   (* c_nu 在 2/3 的留数 *)
resLHS = resC0 . (R /. kin /. d -> 8/3);      (* LHS 在 d=8/3 的留数 *)
resRHS = Sum[t[[1]] * Together[(d - 8/3) coeffVec[t[[2]]]] /. d -> 8/3, {t, terms}];
Print[""];
Print["Res(c_nu, 2/3) = ", resC0];
Print["Res(LHS, 8/3) = ", resLHS];
Print["Res(RHS, 8/3) = ", resRHS];
Print["一致? ", Together[resLHS - resRHS] === ConstantArray[0, 8]];
Print["DONE"];
