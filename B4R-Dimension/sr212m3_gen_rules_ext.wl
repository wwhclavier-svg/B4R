(* sr212m3_gen_rules_ext.wl — 扩展规则集: 覆盖 U 伙伴闭包 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
dataDir = "/home/ykm/work-knowledge/Projects/B4R/B4R-Dimension/data";
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
kin = {s -> 3/2, msq -> 1};
top = Topology["SR212m3"];

Get[FileNameJoin[{dataDir, "sr212m3_masters.mx"}]];  (* 复用 8 masters *)
Print["masters: ", Length[masters]];

(* U 移位项 (与 bootstrap 一致) *)
sm = SymanzikMonomials[top];
uTerms[nu0_] := Module[{out = {}},
  Do[alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];

(* 测试目标 + U 伙伴闭包 (2 层) *)
testNus = {{2, 0, 1, 0, 1}, {1, 0, 1, -1, 1}, {1, 0, 1, -3, 1}, {1, 0, 1, -6, 1}};
allNu = testNus;
Do[newP = Flatten[uTerms[#][[All, 2]] & /@ allNu, 1];
  allNu = DeleteDuplicates[Join[allNu, newP]], {2}];
allNu = DeleteDuplicates[allNu];
targets = Map["j"[fam, Sequence @@ #] &, allNu];
Print["闭包目标数: ", Length[targets]];
Print["目标: ", allNu];

(* 已有规则 (111) 中可直接取用的 *)
(* 注意: 第二次 Get 会覆盖 targets, 故先保存闭包目标 *)
closureTargets = targets;
haveQ = AssociationMap[KeyExistsQ[rulesAssoc, #] &, closureTargets];
Print["已有规则: ", Count[Values[haveQ], True], " / ", Length[closureTargets]];
need = Select[closureTargets, ! KeyExistsQ[rulesAssoc, #] &];
Print["需生成: ", Length[need]];

If[Length[need] > 0,
  t0 = AbsoluteTime[];
  res = TimeConstrained[BladeReduce[top, need, masters, "Numeric" -> kin], 7200, $Aborted];
  If[res === $Aborted || !AssociationQ[res], Print["BladeReduce FAILED"]; Quit[]];
  newRules = Association[(#[[1]] -> #[[2]]) & /@ res["Rules"]];
  Print["新增规则: ", Length[newRules], " (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
  rulesExt = Join[rulesAssoc, newRules],
  rulesExt = rulesAssoc];
Print["总规则数: ", Length[rulesExt]];
DumpSave[FileNameJoin[{dataDir, "sr212m3_rules_ext.mx"}], {masters, targets, rulesExt}];
Print["saved sr212m3_rules_ext.mx"];
Print["DONE"];
Quit[];
