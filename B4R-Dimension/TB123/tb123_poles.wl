(* tb123_poles.wl — TB123 实际 d 极点数据生成 *)
(* 目标: 多目标 BladeReduce -> 提取约化系数实际 d 极点表 *)
(* 输出: tb123_poles.mx (规则+极点表) + 打印汇总 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

fam = "TB123";
top = Topology["TB123"];
jT = j[fam, Sequence @@ #] &;

(* 目标集: corner + dot 提升 + ISP rank 提升 *)
targets = {
  jT[{1,1,1,1,1,1,0}],   (* corner, dot=0, rank=0 *)
  (* dot=1 *)
  jT[{2,1,1,1,1,1,0}], jT[{1,2,1,1,1,1,0}], jT[{1,1,2,1,1,1,0}],
  jT[{1,1,1,2,1,1,0}], jT[{1,1,1,1,2,1,0}], jT[{1,1,1,1,1,2,0}],
  (* dot=2 *)
  jT[{2,2,1,1,1,1,0}], jT[{2,1,2,1,1,1,0}], jT[{1,1,1,1,2,2,0}],
  (* ISP rank=1 *)
  jT[{1,1,1,1,1,1,-1}], jT[{1,1,1,1,1,1,-2}],
  (* dot=1 + rank=1 *)
  jT[{2,1,1,1,1,1,-1}], jT[{1,1,1,1,1,2,-1}],
  (* dot=2 + rank=1 *)
  jT[{2,2,1,1,1,1,-1}]
};

Print["=== targets (", Length[targets], ") ==="];
t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, targets, {}], 3000, $Aborted];
Print["elapsed: ", Round[AbsoluteTime[] - t0], " s"];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res], Print["FAILED"]; Quit[]];

masters = res["Masters"];
rules = res["Rules"];
Print["# masters: ", Length[masters]];

(* 提取每个目标约化系数的 d 极点 *)
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
dPoles[expr_] := Module[{ap, den, fl, roots, fac, sol, root},
  ap = Together[expr /. normD];
  den = Denominator[ap];
  If[den === 1, Return[{}]];
  fl = FactorList[den];
  roots = {};
  Do[fac = fl[[i,1]];
    If[!FreeQ[fac, d] && PolynomialQ[fac, d],
      sol = Quiet[Solve[fac == 0, d]];
      Do[If[NumericQ[d /. sol[[j]]], AppendTo[roots, d /. sol[[j]]]], {j, Length[sol]}]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

poleTable = {};
Do[target = targets[[k]];
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0,
    AppendTo[poleTable, {target, "NO RULE", {}}];
    Continue[]];
  expr = rule[[1, 2]];
  (* 每个 master 系数的极点 *)
  poles = dPoles[expr];
  (* 也记录分子 d 次数 (多项式部分次数界) *)
  num = Numerator[Together[expr /. normD]];
  degD = Exponent[num, d];
  AppendTo[poleTable, {target, poles, degD}],
  {k, Length[targets]}];

Print["=== Actual d-poles per target ==="];
Do[Print[ToString[poleTable[[k,1]]], "  poles=", poleTable[[k,2]],
  "  degD(num)=", poleTable[[k,3]]], {k, Length[poleTable]}];

DumpSave["tb123_poles.mx", {targets, masters, rules, poleTable}];
Print["saved tb123_poles.mx"];
