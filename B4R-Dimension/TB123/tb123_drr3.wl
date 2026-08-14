(* tb123_drr3.wl — 修复版: S = detR零点 ∪ R元素极点; 吸收检查处理极点处 R *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_drr.mx"];
If[FileExistsQ["tb123_poles2.mx"], Get["tb123_poles2.mx"]; poleTable = poleTable2,
  Get["tb123_poles.mx"]];
Print["CM dims: ", Dimensions[CM], "  #targets: ", Length[targets]];

normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
kinNum = {s -> 3, s1 -> 2, s2 -> 4};

(* ── [1] S = det R 零点 ∪ R 元素极点 (d-因子) ── *)
numRoots[poly_, var_] := Module[{fl, roots, fac, sol},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly]; roots = {};
  Do[fac = fl[[i, 1]]; If[FreeQ[fac, var], Continue[]];
    sol = Quiet[Solve[fac == 0, var]];
    Do[If[NumericQ[d /. sol[[j]]], AppendTo[roots, d /. sol[[j]]]], {j, Length[sol]}],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

Print["### [1] S = detR zeros ∪ R element d-poles ###"];
detR = Det[CMd];
detRnum = Together[detR /. kinNum];
Sdet = numRoots[Numerator[detRnum], d];
Print["  det R zeros: ", Sdet];

(* R 元素 d-极点: 扫描 CM 每个元素, 数值化运动学后取分母 d-零点 *)
elemPoles = {};
Do[Do[el = CMd[[i, j]] /. kinNum;
    If[el === 0, Continue[]];
    elT = Together[el];
    pz = numRoots[Denominator[elT], d];
    elemPoles = DeleteDuplicates[Join[elemPoles, pz]],
    {j, Length[CMd[[i]]]}], {i, Length[CMd]}];
Print["  R element d-poles: ", Sort[elemPoles]];
Sfull = DeleteDuplicates[Join[Sdet, elemPoles]];
Print["  S (full): ", Sort[Sfull]];

(* ── [2] 候选集对照 ── *)
depth[nu_] := Max[Total[Max[#, 0] & /@ nu], 1];
candPoles[nu_] := Module[{dep = depth[nu], ps = {}},
  Do[Do[AppendTo[ps, s0 - 2 k], {k, 0, dep}], {s0, Sfull}];
  DeleteDuplicates[ps]];
Print["### [2] Candidate vs Actual poles ###"];
mismatch = 0;
Do[target = targets[[k]];
  act = poleTable[[k, 2]];
  If[act === "NO RULE", Continue[]];
  nu = Rest[List @@ target];
  cand = candPoles[nu];
  miss = Complement[act, cand];
  If[miss =!= {}, mismatch++];
  Print[ToString[target], "  actual=", act, "  cand=", cand,
    "  MISSING=", miss],
  {k, Length[targets]}];
Print["  #mismatches: ", mismatch, "/", Length[targets]];

(* ── [3] 吸收检查 (残量 ∥ ker R(d0+2)^T), 处理 R 在 d0+2 有极点情形 ── *)
Print["### [3] Absorption check ###"];
CheckAbsorb2[target_, d0_] := Module[{rule, expr, coeffs, resvec, Rv, nullsp, v, ratios},
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Return["NO RULE"]];
  expr = rule[[1, 2]];
  coeffs = Coefficient[expr, #] & /@ effR;
  resvec = Table[Quiet[Residue[coeffs[[i]] /. normD, {d, d0}]], {i, Length[effR]}];
  If[AllTrue[resvec, # === 0 &], Return["zero residue"]];
  (* 检查 d0+2 是否 R 极点 → 极点处 R 的核无意义, 记录为特殊 *)
  If[MemberQ[elemPoles, d0 + 2],
    (* 在极点处: 取 R(d) 的 (d-(d0+2)) * R 在极限 d->d0+2 的核 *)
    Rv = (d - (d0 + 2)) * CMd /. d -> (d0 + 2) + 10^-8;
    Rv = N[Rv /. kinNum];
    nullsp = NullSpace[Transpose[Rv]];
    If[Length[nullsp] == 0, Return[{"R pole at d0+2, no stable kernel", resvec}]],
    (* 正则处: 直接求值 *)
    Rv = CMd /. d -> (d0 + 2);
    Rv = N[Rv /. kinNum];
    nullsp = NullSpace[Transpose[Rv]];
    If[Length[nullsp] == 0, Return[{"R invertible at d0+2", resvec}]]];
  Do[v = nullsp[[i]];
    If[Length[resvec] != Length[v], Continue[]];
    ratios = DeleteCases[
      Table[If[v[[j]] == 0, If[resvec[[j]] == 0, Nothing, Indeterminate],
        resvec[[j]]/v[[j]]], {j, Length[v]}], Indeterminate];
    If[Length[ratios] > 0 && Length[DeleteDuplicates[ratios, Abs[#1 - #2] < 10^-4 &]] == 1,
      Return[{"ABSORBED", resvec, v}]],
    {i, Length[nullsp]}];
  Return[{"NOT absorbed", "nullity=", Length[nullsp], "res=", resvec}]];
Do[target = targets[[k]];
  act = poleTable[[k, 2]];
  If[act === "NO RULE", Continue[]];
  Do[d0 = act[[j]];
    If[!NumericQ[d0], Continue[]];
    Print[ToString[target], "  d0=", d0, "  -> ", CheckAbsorb2[target, d0][[1]]],
    {j, Length[act]}],
  {k, Length[targets]}];
