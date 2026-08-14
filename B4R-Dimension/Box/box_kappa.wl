(* box_kappa.wl - R 在 kappa=0 的 Laurent 展开系数矩阵 (B = R_{-1}, A = R_0)
   对约化系数多项式部分 P(d) 系数的逐阶约束验证 (有限点 R_k 的无穷远类比)
   恒等式: C(d)^T c(nu)(d-2) = -Sum_a nu_a c(nu+e_a)(d)
   kappa 形式: (B^T/kappa + A^T) . c(nu)(1/kappa - 2) = -Sum_a nu_a c(nu+e_a)(1/kappa)
   每阶 kappa^s: B^T p(nu,s+1) + A^T p(nu,s) = -Sum_a nu_a p(nu+e_a,s)
   其中 p(nu,m) = c(nu)(1/kappa-2) 的 kappa^m 系数 (由 P(d) 多项式系数 c(nu,k) 线性组合) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["oneloop_Box_drr.mx"];
Get["box_rules.mx"];
If[FileExistsQ["box_rules_drr.mx"],
  Get["box_rules_drr.mx"];
  rulesFamsB = Select[DeleteDuplicates[Cases[rulesB, j[fn_String, ___] :> fn, Infinity]],
    StringMatchQ[#, "FIIBP" ~~ __] &];
  remapB = {j[fn_String, inds__] /; MemberQ[rulesFamsB, fn] :> j[drrFam, inds]};
  rulesA = Join[rulesA, Association[# -> (rulesB[#] /. remapB) & /@ Keys[rulesB]]]];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
LMd = LM /. normD;
n = Length[masters];
drrFam = First[masters][[1]];
rulesFams = Select[DeleteDuplicates[Cases[rulesA, j[fn_String, ___] :> fn, Infinity]],
  StringMatchQ[#, "FIIBP" ~~ __] &];
remap = {j[fn_String, inds__] /; MemberQ[rulesFams, fn] :> j[drrFam, inds]};
rulesA = Association[# -> (rulesA[#] /. remap) & /@ Keys[rulesA]];
coeffVec[t_] := Table[Coefficient[rulesA[t], m] /. normD, {m, masters}];
B1 = D[CMd, d];
A0 = CMd /. d -> 0;
Print["B = R'(d) (kappa^{-1} 系数矩阵),  A = R(0) (kappa^0 系数矩阵),  R(1/kappa) = B/kappa + A 验证: ",
  Simplify[(CMd /. d -> 1/kappa) - (B1/kappa + A0)] === ConstantArray[0, {n, n}]];

(* p(nu,m): c(nu)(1/kappa-2) 的 kappa^m 系数; 由多项式系数 c(nu,k) 构造 *)
polyCoeffs[nu_] := Module[{t = j["BOX", Sequence @@ nu], cv, deg},
  cv = coeffVec[t];
  deg = Max[Table[If[cv[[i]] === 0, 0, Exponent[cv[[i]], d]], {i, n}]];
  Table[If[cv[[i]] === 0, ConstantArray[0, deg + 1],
    CoefficientList[cv[[i]], d]], {i, n}]];
(* pL: c(nu)(1/kappa - 2) 的 kappa^m 系数 (LHS 用, 含 -2 平移) *)
pVecL[cl_, m_] := Module[{dot = Length[cl[[1]]] - 1, v},
  v = Table[0, {n}];
  Do[i = mi;
    Do[k = kk;
      If[k + m >= 0 && k >= -m && k <= dot,
        v[[i]] += cl[[i, k + 1]] * Binomial[k, -m] * (-2)^(k + m)],
      {kk, 0, dot}],
    {mi, 1, n}];
  v];
(* pR: c(nu)(1/kappa) 的 kappa^m 系数 (RHS 伙伴用, 无平移): m<=0 时 = c_{-m}, 否则 0 *)
pVecR[cl_, m_] := Module[{dot = Length[cl[[1]]] - 1, v},
  v = Table[0, {n}];
  If[m > 0, Return[v]];
  Do[i = mi;
    If[-m <= dot, v[[i]] = cl[[i, -m + 1]]],
    {mi, 1, n}];
  v];

Print["=================================================================="];
Print["[1] 逐阶约束验证: B^T pL(nu,s+1) + A^T pL(nu,s) == -Sum_a nu_a pR(nu+e_a,s)"];
Print["    pL 来自 c(nu)(1/kappa-2), pR 来自 c(nu+e_a)(1/kappa);  s = -(dot+1) ... 0 全部阶; 全目标)"];
Print["=================================================================="];
valid = Select[targetsAll,
  (With[{nu = Rest[List @@ #]}, AllTrue[Range[4], KeyExistsQ[rulesA,
    j["BOX", Sequence @@ (nu + UnitVector[4, #])]] &]]) &];
Print["可验证目标: ", Length[valid]];
fails = 0; tests = 0;
Do[t = valid[[k]];
  nu = Rest[List @@ t];
  dot = Max[0, Total[nu] - 4];
  cl = polyCoeffs[nu];
  clp = Table[polyCoeffs[nu + UnitVector[4, a]], {a, 4}];
  Do[s = s0;
    tests++;
    lhs = Transpose[B1] . pVecL[cl, s + 1] + Transpose[A0] . pVecL[cl, s];
    rhs = -Sum[nu[[a]] * pVecR[clp[[a]], s], {a, 4}];
    If[Simplify[Map[Together, lhs - rhs, {1}]] =!= ConstantArray[0, n],
      fails++; If[fails <= 5, Print["  失败: ", t, "  s = ", s]]],
    {s0, Range[-(dot + 1), 0]}],
  {k, Length[valid]}];
Print["检验总数: ", tests, "  失败: ", fails, "  => 全部阶约束成立? ", fails === 0];

Print["\n=================================================================="];
Print("[2] 显式约束形式 (样例 nu = {2,1,1,1}, dot = 1)");
Print["=================================================================="];
nu = {2, 1, 1, 1};
dot = 1;
cl = polyCoeffs[nu];
clp = Table[polyCoeffs[nu + UnitVector[4, a]], {a, 4}];
(* s = -(dot+1) = -2: 仅 B (kappa^{-1} 矩阵) *)
lhs = Transpose[B1] . pVecL[cl, -1];
rhs = -Sum[nu[[a]] * pVecR[clp[[a]], -2], {a, 4}];
Print["阶 kappa^{-2} (主导):  B^T . c(nu,1 次项系数) == -Sum nu_a . c(nu+e_a,2 次项系数)?  ",
  Simplify[Map[Together, lhs - rhs, {1}]] === ConstantArray[0, n]];
Print["   (即 11.5 的领先向量递推: B^T L_nu = -Sum nu_a L_{nu+e_a})"];
(* s = -1: B 与 A 联合 *)
lhs = Transpose[B1] . pVecL[cl, 0] + Transpose[A0] . pVecL[cl, -1];
rhs = -Sum[nu[[a]] * pVecR[clp[[a]], -1], {a, 4}];
Print["阶 kappa^{-1} (次主导):  B^T p(nu,0) + A^T p(nu,-1) == -Sum nu_a p(nu+e_a,-1)?  ",
  Simplify[Map[Together, lhs - rhs, {1}]] === ConstantArray[0, n]];
Print["   pL(nu,-1) = 领先向量 L_nu (kappa^{-1} 系数);  pL(nu,0) = 常数项组合 = c(nu,0) - 2*dot*c(nu,1)"];
Print["   显式: pL(", ToString[nu], ",0) 前 3 分量 = ", Take[pVecL[cl, 0], 3]];
Print["   显式: A^T pL(nu,-1) 前 3 分量 = ", Take[Transpose[A0] . pVecL[cl, -1], 3]];
(* s = 0: 仅 A *)
lhs = Transpose[B1] . pVecL[cl, 1] + Transpose[A0] . pVecL[cl, 0];
rhs = -Sum[nu[[a]] * pVecR[clp[[a]], 0], {a, 4}];
Print["阶 kappa^0 (常数项):  A^T pL(nu,0) == -Sum nu_a pR(nu+e_a,0)  (pL(nu,1)=0)?  ",
  Simplify[Map[Together, lhs - rhs, {1}]] === ConstantArray[0, n]];

Print["\n=================================================================="];
Print("[3] 闭式: c(nu)(d) == L(d)^T . (-Sum_a nu_a c(nu+e_a)(d+2))  (全部阶约束的封闭形式)");
Print["=================================================================="];
fails2 = 0;
Do[t = valid[[k]];
  nu = Rest[List @@ t];
  lhs = coeffVec[t];
  rhs = Transpose[LMd] . (-Sum[nu[[a]] * (coeffVec[j["BOX", Sequence @@ (nu + UnitVector[4, a])]] /. d -> d + 2), {a, 4}]);
  If[Simplify[Map[Together, lhs - rhs, {1}]] =!= ConstantArray[0, n],
    fails2++; If[fails2 <= 5, Print["  失败: ", t]]],
  {k, Length[valid]}];
Print["目标数: ", Length[valid], "  失败: ", fails2, "  => 闭式成立? ", fails2 === 0];
Print["L(1/kappa) 的 kappa 展开: L ~ kappa*B^{-1} - kappa^2*B^{-1}*A*B^{-1} + ...  (B 可逆 => 每阶完全决定, 无核自由度)"];
Print["\n图谱结束"];
