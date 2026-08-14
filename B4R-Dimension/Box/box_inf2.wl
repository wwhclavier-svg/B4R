(* box_inf2.wl - 精确化: B 特征多项式 / 系数整除定理 / 斜率谱识别 *)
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
n = Length[masters];
drrFam = First[masters][[1]];
rulesFams = Select[DeleteDuplicates[Cases[rulesA, j[fn_String, ___] :> fn, Infinity]],
  StringMatchQ[#, "FIIBP" ~~ __] &];
remap = {j[fn_String, inds__] /; MemberQ[rulesFams, fn] :> j[drrFam, inds]};
rulesA = Association[# -> (rulesA[#] /. remap) & /@ Keys[rulesA]];
coeffVec[t_] := Table[Coefficient[rulesA[t], m] /. normD, {m, masters}];
B1 = D[CMd, d];

Print["=================================================================="];
Print("[A] B = R' 的精确特征多项式与根 (斜率谱)");
Print["=================================================================="];
cp = CharacteristicPolynomial[B1, x];
Print["deg = ", Exponent[cp, x]];
fcp = Factor[cp];
Print["因子化: ", fcp];
Print["特征值 (精确, Root 形式): ", RootReduce /@ Eigenvalues[B1]];
Print["迹 = ", Tr[B1], "  数值: ", N[Tr[B1], 20]];
Print["数值根: ", Sort[N[Root[fcp, #] & /@ Range[15], 20], Re[#1] < Re[#2] &]];

Print["\n=================================================================="];
Print("[B] 系数整除定理: c(nu,i)(d) 含因子 (d - p_i - 1)  对所有目标/分量");
Print["=================================================================="];
mp = Table[Count[List @@ m, 1], {m, masters}];
bad = 0; tested = 0;
Do[t = tg;
  cv = coeffVec[t];
  Do[i = mi;
    If[cv[[i]] =!= 0,
      tested++;
      rem = PolynomialRemainder[cv[[i]], d - (mp[[i]] + 1), d];
      If[rem =!= 0, bad++; If[bad < 6, Print["  反例: ", t, " 分量 ", i]]]],
    {mi, 1, n}],
  {tg, targetsAll}];
Print["验证分量数: ", tested, "  反例数: ", bad, "  => 定理成立? ", bad === 0];
Print["主积分传播子数 p_i: ", mp];
Print["因子 (d - p_i - 1): ", mp + 1];

Print["\n=================================================================="];
Print("[C] 领先系数向量 L_nu 的 d^dot 项 (无穷远约化极限) 与 B 的关系");
Print["=================================================================="];
leadVec[nu_] := Module[{t = j["BOX", Sequence @@ nu], cv},
  cv = coeffVec[t];
  Table[If[cv[[i]] === 0, 0, Coefficient[cv[[i]], d, Total[nu] - 4]], {i, n}]];
(* B L_nu 的符号: 递推 B^T L_nu = -Sum nu_a L_{nu+e_a} 已在 box_infinity 验证 *)
Print["检查: 递推在全部 140 个伙伴齐全目标上成立? "];
valid = Select[targetsAll,
  (With[{nu = Rest[List @@ #]}, AllTrue[Range[4], KeyExistsQ[rulesA,
    j["BOX", Sequence @@ (nu + UnitVector[4, #])]] &]]) &];
fails = 0;
Do[t = valid[[k]];
  nu = Rest[List @@ t];
  lhs = Transpose[B1] . leadVec[nu];
  rhs = -Sum[nu[[a]] * leadVec[nu + UnitVector[4, a]], {a, 4}];
  If[Simplify[Map[Together, lhs - rhs, {1}]] =!= ConstantArray[0, n], fails++],
  {k, Length[valid]}];
Print["  目标数: ", Length[valid], "  失败: ", fails];
Print["\n图谱结束"];
