(* tb123_laurent.wl — Laurent 级数吸收检验 *)
(* 机制: d0 处极点被 d0+2 处的矩阵吸收
   - d0+2 ∈ detR 零点: R(d0+2) 奇异 → 检验残量 ∥ ker R(d0+2)^T
   - d0+2 ∈ R 元素极点 (= L 零点): R 有 Laurent 主部 → 检验残量 ∥ ker Res[R, d0+2]^T
   - d0+2 正则可逆: 不吸收 → 向上传播 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_drr.mx"];
If[FileExistsQ["tb123_poles2.mx"], Get["tb123_poles2.mx"]; poleTable = poleTable2,
  Get["tb123_poles.mx"]];

normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
kinNum = {s -> 3, s1 -> 2, s2 -> 4};

numRoots[poly_, var_] := Module[{fl, roots, fac, sol},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly]; roots = {};
  Do[fac = fl[[i, 1]]; If[FreeQ[fac, var], Continue[]];
    sol = Quiet[Solve[fac == 0, var]];
    Do[If[NumericQ[d /. sol[[j]]], AppendTo[roots, d /. sol[[j]]]], {j, Length[sol]}],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

detRnum = Together[Det[CMd] /. kinNum];
Sdet = numRoots[Numerator[detRnum], d];
elemPoles = {};
Do[Do[el = CMd[[i, j]] /. kinNum;
    If[el === 0, Continue[]];
    elemPoles = DeleteDuplicates[Join[elemPoles, numRoots[Denominator[Together[el]], d]]],
    {j, Length[CMd[[i]]]}], {i, Length[CMd]}];
Print["detR zeros: ", Sdet];
Print["R elem poles: ", Sort[elemPoles]];

(* 平行检验: r ∥ v? *)
ParQ[r_, v_] := Module[{ratios},
  ratios = DeleteCases[
    Table[If[v[[j]] == 0, If[r[[j]] == 0, Nothing, Indeterminate], r[[j]]/v[[j]]],
      {j, Length[v]}], Indeterminate];
  Length[ratios] > 0 && Length[DeleteDuplicates[ratios, Abs[#1 - #2] < 10^-4 &]] == 1];

(* 吸收判定 *)
AbsorbInfo[target_, d0_] := Module[{rule, expr, coeffs, resvec, sp, M, nullsp, v, i, r, res},
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Return["NO RULE"]];
  expr = rule[[1, 2]];
  coeffs = Coefficient[expr, #] & /@ effR;
  resvec = Table[Quiet[Residue[coeffs[[i]] /. normD, {d, d0}]], {i, Length[effR]}];
  If[AllTrue[resvec, # === 0 &], Return[{"zero-residue", {}}]];
  sp = d0 + 2;
  res = {};
  If[MemberQ[Sdet, sp],
    (* 情形 A: sp 是 detR 零点, R(sp) 奇异 *)
    M = CMd /. d -> sp; M = N[M /. kinNum];
    nullsp = Quiet[NullSpace[Transpose[M]]];
    res = {"detR-zero at d0+2=" <> ToString[sp], "nullity=", Length[nullsp]};
    If[Length[nullsp] > 0,
      Do[v = nullsp[[i]]; If[ParQ[resvec, v], res = Join[res, {"ABSORBED", v}]], {i, Length[nullsp]}]],
  If[MemberQ[elemPoles, sp],
    (* 情形 B: sp 是 R 元素极点 (= L 零点), 取 Laurent 主部留数矩阵 *)
    M = Quiet[Limit[(d - sp) * CMd, d -> sp]]; M = N[M /. kinNum];
    nullsp = Quiet[NullSpace[Transpose[M]]];
    res = {"R-pole at d0+2=" <> ToString[sp] <> " (L-zero)", "nullity=", Length[nullsp]};
    If[Length[nullsp] > 0,
      Do[v = nullsp[[i]]; If[ParQ[resvec, v], res = Join[res, {"ABSORBED", v}]], {i, Length[nullsp]}]],
    (* 情形 C: sp 正则 *)
    M = CMd /. d -> sp; M = N[M /. kinNum];
    nullsp = Quiet[NullSpace[Transpose[M]]];
    res = {"regular at d0+2=" <> ToString[sp], "nullity=", Length[nullsp]};
    If[Length[nullsp] > 0,
      Do[v = nullsp[[i]]; If[ParQ[resvec, v], res = Join[res, {"ABSORBED", v}]], {i, Length[nullsp]}]]];
  If[Length[res] > 0 && !MemberQ[res, "ABSORBED"], res = Join[res, {"NOT-absorbed -> propagates"}]];
  res];

Print["### Laurent absorption check ###"];
Do[target = targets[[k]];
  act = poleTable[[k, 2]];
  If[act === "NO RULE", Continue[]];
  Do[d0 = act[[j]];
    If[!NumericQ[d0], Continue[]];
    r = AbsorbInfo[target, d0];
    Print[ToString[target], " d0=", d0, " -> ", r],
    {j, Length[act]}],
  {k, Length[targets]}];
