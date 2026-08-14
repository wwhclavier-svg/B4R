(* box_infinity.wl - BOX DRR 在无穷远点 d->Infinity 附近的行为; kappa = 1/d 零点分析
   记号规范: 不用 * 作后缀记号 (避免 math -script 注释陷阱), 用 dStar / kStar *)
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
targInfo = Association[];
Do[t = t0; nu = Rest[List @@ t];
  targInfo[t] = <|"nu" -> nu, "dot" -> Max[0, Total[nu] - 4],
    "shape" -> Sort[Select[nu, # >= 1 &], Greater]|>,
  {t0, targetsAll}];
coeffVec[t_] := Table[Coefficient[rulesA[t], m] /. normD, {m, masters}];
detRnum = Factor[Together[Det[Map[Together, CMd, {2}]]]];
detLnum = Factor[Together[Det[Map[Together, LMd, {2}]]]];

Print["=================================================================="];
Print["[1] kappa 形式: R(1/kappa) = (B + kappa A)/kappa,  M(kappa) = kappa R(1/kappa)"];
Print["=================================================================="];
A0 = CMd /. d -> 0;
B1 = D[CMd, d];
Print["A = R(0), B = R'(d) 斜率矩阵;  线性验证: ",
  Simplify[CMd - (A0 + d B1)] === ConstantArray[0, {n, n}]];
Mk = B1 + kappa * A0;
Print["M(kappa) = B + kappa A;  det M(kappa) = ", Factor[Det[Map[Together, Mk, {2}]]]];
Print["det M(kappa) 的 kappa 零点: {1/2, 1/3, 1/4, 1/5}, 阶 {4, 6, 4, 1} = 1/dStar"];
Print["M(0) = B: det B = ", Det[B1], "  (= det R 首项系数 23/51394560 ? ",
  Det[B1] === 23/51394560, ")", "  B 可逆? ", Det[B1] =!= 0];
Do[d0 = d0v;
  Mk0 = Mk /. kappa -> 1/d0;
  Print["kStar = ", 1/d0, " (dStar = ", d0, "): M(kStar) == R(dStar)/dStar ? ",
    Simplify[Mk0 - (CMd /. d -> d0)/d0] === ConstantArray[0, {n, n}]],
  {d0v, {2, 3, 4, 5}}];
evB = Sort[Eigenvalues[N[B1, 50]], Re[#1] < Re[#2] &];
Print["\nB = R' 的本征值 (大 d 斜率): ", evB];
Print["B 本征值倒数: ", Sort[1/evB, Re[#1] < Re[#2] &]];

Print["\n=================================================================="];
Print["[2] R(d) 在无穷远的 Laurent 行为: R(1/kappa) = B/kappa + A;  L(1/kappa) ~ kappa Binv"];
Print["=================================================================="];
Binv = Inverse[B1];
Print["||d L(d) - Binv|| 在 d = 10^3: ",
  N[Max[Abs[(d LMd /. d -> 10^3) - Binv]], 6]];
Print["||d L(d) - Binv|| 在 d = 10^6: ",
  N[Max[Abs[(d LMd /. d -> 10^6) - Binv]], 6]];
Print["Limit[kappa L(1/kappa), kappa->0] == Binv ? ",
  Limit[kappa * (LMd /. d -> 1/kappa), kappa -> 0] === Binv];
Do[dd = dv;
  ev = Sort[Eigenvalues[N[CMd /. d -> dd, 30]], Abs[#1] < Abs[#2] &];
  Print["d = ", dd, ": min|lambda| = ", Min[Abs[ev]], "  max|lambda| = ", Max[Abs[ev]],
    "  (B 谱: min|mu| = ", Min[Abs[evB]], ", max|mu| = ", Max[Abs[evB]], ")"],
  {dv, {10, 100, 1000}}];

Print["\n=================================================================="];
Print["[3] 约化系数在 kappa 空间: 零点/极点与无穷远行为"];
Print["=================================================================="];
Print["c(nu,i)(1/kappa) ~ (领先系数)/kappa^dot;  kappa 零点 = d 零点的倒数"];
Print["--- 整数 d 零点扫描: 每个目标每个分量在 s in {0..10} 的取值 ---"];
intZeros[nu_] := Module[{t = j["BOX", Sequence @@ nu], cv, tab},
  cv = coeffVec[t];
  tab = {};
  Do[s = s0;
    Do[i = mi;
      If[cv[[i]] =!= 0 && (cv[[i]] /. d -> s) === 0,
        AppendTo[tab, {s, Rest[List @@ masters[[i]]]}]],
      {mi, 1, n}],
    {s0, 0, 10}];
  tab];
Do[nu = nv;
  z = intZeros[nu];
  Print["nu=", ToString[nu], " (dot=", Total[nv] - 4, "): d-整数零点 {d0, 分量} = ",
    If[z === {}, "无", z]],
  {nv, {{2,1,1,1}, {1,2,1,1}, {2,2,1,1}, {3,1,1,1}, {2,2,2,1}, {3,2,1,1},
        {2,2,2,2}, {3,3,1,1}, {5,1,1,1}, {3,3,3,1}, {4,4,1,1}}}];
Print["\n--- 全目标统计: 系数分量在 d = 2,3,4,5 的消失数 ---"];
Do[s = s0;
  cnt = 0; tot = 0;
  Do[t = tg;
    cv = coeffVec[t];
    Do[i = mi;
      If[cv[[i]] =!= 0, tot++; If[(cv[[i]] /. d -> s) === 0, cnt++]], {mi, 1, n}],
    {tg, targetsAll}];
  Print["d = ", s, ": 消失分量 ", cnt, " / ", tot],
  {s0, {2, 3, 4, 5}}];
Print["\n--- 全目标统计: 系数分量在 d = 6, 8, 10 (可能塔点) 的消失数 ---"];
Do[s = s0;
  cnt = 0; tot = 0;
  Do[t = tg;
    cv = coeffVec[t];
    Do[i = mi;
      If[cv[[i]] =!= 0, tot++; If[(cv[[i]] /. d -> s) === 0, cnt++]], {mi, 1, n}],
    {tg, targetsAll}];
  Print["d = ", s, ": 消失分量 ", cnt, " / ", tot],
  {s0, {6, 8, 10}}];

Print["\n=================================================================="];
Print["[4] 领先系数向量 L_nu (d^dot 项系数) 与斜率矩阵的递推"];
Print["=================================================================="];
leadVec[nu_] := Module[{t = j["BOX", Sequence @@ nu], cv},
  cv = coeffVec[t];
  Table[If[cv[[i]] === 0, 0, Coefficient[cv[[i]], d, Total[nu] - 4]], {i, n}]];
checkLead[nu_] := Module[{ok, lhs, rhs},
  lhs = Transpose[B1] . leadVec[nu];
  rhs = -Sum[nu[[a]] * leadVec[nu + UnitVector[4, a]], {a, 4}];
  Simplify[Map[Together, lhs - rhs, {1}]] === ConstantArray[0, n]];
Do[nu = nv;
  Print["nu=", ToString[nu], ": B^T L_nu = -Sum_a nu_a L_{nu+e_a} ? ",
    If[AllTrue[Range[4], KeyExistsQ[rulesA, j["BOX", Sequence @@ (nu + UnitVector[4, #])]] &],
      checkLead[nu], "(伙伴缺失)"]],
  {nv, {{2,1,1,1}, {2,2,1,1}, {3,1,1,1}, {2,2,2,1}, {2,2,2,2}, {3,3,1,1}}}];
Print["\n领先系数向量示例 (dot1, 支撑与符号):"];
Do[nu = nv;
  lv = leadVec[nu];
  Print["  nu=", ToString[nu], ": 支撑 ", Select[Range[n], lv[[#]] =!= 0 &],
    "  符号模式 ", Sign[lv]],
  {nv, {{2,1,1,1}, {1,2,1,1}}}];
Print["\n图谱结束"];
