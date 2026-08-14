(* box_verify.wl — 精确复核: DRR 行构造 + Tarasov 恒等式 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["oneloop_Box_drr.mx"];
Get["box_rules.mx"];
Get["box_rules_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
n = Length[masters];
drrFam = First[masters][[1]];
rulesFams = Select[DeleteDuplicates[Cases[rulesA, j[fn_String, ___] :> fn, Infinity]],
  StringMatchQ[#, "FIIBP" ~~ __] &];
remap = {j[fn_String, inds__] /; MemberQ[rulesFams, fn] :> j[drrFam, inds]};
rulesA = Association[# -> (rulesA[#] /. remap) & /@ Keys[rulesA]];
rulesFamsB = Select[DeleteDuplicates[Cases[rulesB, j[fn_String, ___] :> fn, Infinity]],
  StringMatchQ[#, "FIIBP" ~~ __] &];
remapB = {j[fn_String, inds__] /; MemberQ[rulesFamsB, fn] :> j[drrFam, inds]};
rulesB2 = Association[# -> (rulesB[#] /. remapB) & /@ Keys[rulesB]];
rulesAll = Join[rulesA, rulesB2];
coeffVec[t_] := Table[Coefficient[rulesAll[t], m] /. normD, {m, masters}];
targInfo = Association[];
Do[t = t0; nu = Rest[List @@ t];
  targInfo[t] = <|"nu" -> nu, "dot" -> Max[0, Total[nu] - 4],
    "shape" -> Sort[Select[nu, # >= 1 &], Greater]|>,
  {t0, targetsAll}];
zerosR = {2, 3, 4, 5};
Print["规则总数: ", Length[rulesAll]];

(* === A. DRR 行复核: row_i == prefactor * Sum_a ReductionMatrix[i,a] * c_{shifted[a]}(d) === *)
Get["box_drr_close.mx"];
shifted = drR["AllShiftedIntegrals"];
rm = drR["ReductionMatrix"];
pref = drR["Prefactor"][d] /. (x_Symbol /; StringMatchQ[SymbolName[x], "L$*"]) -> 1;
Print["\n[A] CMatrix 行 vs (Tarasov 组合的约化): prefactor = ", pref];
badRows = 0;
Do[i = mi;
  row = CMd[[i, All]];
  rhs = pref * Sum[rm[[i, a]] * coeffVec[shifted[[a]]], {a, Length[shifted]}];
  ok = Simplify[Map[Together, row - rhs, {1}]] === ConstantArray[0, n];
  If[!ok, badRows++; Print["  row ", i, " FAIL; 差范数 = ",
    N[Norm[N[(row - rhs) /. d -> 3, 40]], 8]]],
  {mi, 1, n}];
Print["  行验证: ", n - badRows, " / ", n, " 通过"];

(* === B. Tarasov 恒等式 (对全部正指标目标, 伙伴齐全时): 
      J(nu,d-2) = pref * Sum_a nu_a J(nu+e_a,d),  pref = -1 === *)
Print["\n[B] 恒等式: C(d)^T c(nu)(d-2) == pref * Sum_a nu_a c(nu+e_a)(d)  (pref=-1)"];
checkIdent[nu_] := Module[{t = j["BOX", Sequence @@ nu], lhs, rhs},
  lhs = Transpose[CMd] . (coeffVec[t] /. d -> d - 2);
  rhs = pref * Sum[nu[[a]] * coeffVec[j["BOX", Sequence @@ (nu + UnitVector[4, a])]], {a, 4}];
  Simplify[Map[Together, lhs - rhs, {1}]] === ConstantArray[0, n]];
valid = Select[targetsAll,
  (With[{nu = targInfo[#]["nu"]}, AllTrue[Range[4], KeyExistsQ[rulesAll,
    j["BOX", Sequence @@ (nu + UnitVector[4, #])]] &]]) &];
fails = Select[valid, (! checkIdent[targInfo[#]["nu"]]) &];
Print["  可验证目标: ", Length[valid], "  失败: ", Length[fails]];
If[fails =!= {}, Print["  失败示例: ", Take[fails, 5]]];

(* === C. 恒等式在 det R 零点处的核约束 (数值复核) === *)
Print["\n[C] 零点处: RHS(d*) 与 ker R(d*)^T 的正交性 (应全 0)"];
Do[d0 = zerosR[[k]];
  M0 = N[CMd /. d -> d0, 40];
  kerB = NullSpace[M0];
  viol = 0; tot = 0;
  Do[t = valid[[i]];
    nu = targInfo[t]["nu"];
    rhs = N[pref * Sum[nu[[a]] * coeffVec[j["BOX", Sequence @@ (nu + UnitVector[4, a])]],
      {a, 4}] /. d -> d0, 40];
    tot++;
    Do[If[Abs[kerB[[b]] . rhs] > 10^-18, viol++], {b, Length[kerB]}],
    {i, Length[valid]}];
  Print["  d*=", d0, ": 违规 = ", viol, " / ", tot * Length[kerB]],
  {k, Length[zerosR]}];
Print["复核结束"];
