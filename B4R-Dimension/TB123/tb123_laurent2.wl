(* tb123_laurent2.wl — Laurent 吸收检验 (平坦结构, 避开 wolframscript If 解析坑) *)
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

ParQ[r_, v_] := Module[{ratios},
  ratios = DeleteCases[
    Table[If[v[[j]] == 0, If[r[[j]] == 0, Nothing, Indeterminate], r[[j]]/v[[j]]],
      {j, Length[v]}], Indeterminate];
  Length[ratios] > 0 && Length[DeleteDuplicates[ratios, Abs[#1 - #2] < 10^-4 &]] == 1];

ResidueVector[target_, d0_] := Module[{rule, expr, coeffs},
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Return[$Failed]];
  expr = rule[[1, 2]];
  coeffs = Coefficient[expr, #] & /@ effR;
  Table[Quiet[Residue[coeffs[[i]] /. normD, {d, d0}]], {i, Length[effR]}]];

CheckAt[target_, d0_, sp_, M_] := Module[{nullsp, v, i, msg, rv},
  rv = ResidueVector[target, d0];
  If[rv === $Failed, Return["NO RULE"]];
  If[AllTrue[rv, # === 0 &], Return["zero-residue"]];
  M = N[M /. kinNum];
  nullsp = Quiet[NullSpace[Transpose[M]]];
  msg = "sp=" <> ToString[sp] <> " nullity=" <> ToString[Length[nullsp]];
  If[Length[nullsp] == 0, Return[msg <> " | regular, NOT-absorbed -> propagates"]];
  Do[v = nullsp[[i]];
    If[ParQ[rv, v], Return[msg <> " | ABSORBED"]],
    {i, Length[nullsp]}];
  msg <> " | NOT-absorbed -> propagates"];

Print["### Laurent absorption check ###"];
Do[target = targets[[k]];
  act = poleTable[[k, 2]];
  If[act === "NO RULE", Continue[]];
  Do[d0 = act[[j]];
    If[!NumericQ[d0], Continue[]];
    sp = d0 + 2;
    cls = Which[
      MemberQ[Sdet, sp], "detR-zero",
      MemberQ[elemPoles, sp], "R-pole(=L-zero)",
      True, "regular"];
    M = Which[
      MemberQ[Sdet, sp], (CMd /. d -> sp),
      MemberQ[elemPoles, sp], Quiet[Limit[(d - sp)*CMd, d -> sp]],
      True, (CMd /. d -> sp)];
    r = CheckAt[target, d0, sp, M];
    Print[ToString[target], " d0=", d0, " [" <> cls <> "] -> ", r],
    {j, Length[act]}],
  {k, Length[targets]}];
