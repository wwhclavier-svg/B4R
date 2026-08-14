(* tb123_absorb.wl — 紧凑吸收检查 (避免多行 If 作为 Print 参数) *)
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
elemPoles = {};
Do[Do[el = CMd[[i, j]] /. kinNum;
    If[el === 0, Continue[]];
    elemPoles = DeleteDuplicates[Join[elemPoles, numRoots[Denominator[Together[el]], d]]],
    {j, Length[CMd[[i]]]}], {i, Length[CMd]}];

(* 吸收判定: 残量 ∥ ker of leading-order R 在 d0+2 的极限 *)
AbsorbQ[target_, d0_] := Module[{rule, expr, coeffs, resvec, ord, Rlim, nullsp, v, ratios, ok},
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Return["NO RULE"]];
  expr = rule[[1, 2]];
  coeffs = Coefficient[expr, #] & /@ effR;
  resvec = Table[Quiet[Residue[coeffs[[i]] /. normD, {d, d0}]], {i, Length[effR]}];
  If[AllTrue[resvec, # === 0 &], Return["zero residue"]];
  ord = 1;
  While[ord <= 8,
    Rlim = Quiet[Limit[(d - (d0 + 2))^ord * CMd, d -> d0 + 2]];
    If[MatrixQ[Rlim],
      Rlim = Rlim /. kinNum;
      If[MatrixQ[Rlim],
        nullsp = NullSpace[Transpose[N[Rlim]]];
        If[Length[nullsp] > 0,
          ok = False;
          Do[v = nullsp[[i]];
            If[Length[resvec] != Length[v], Continue[]];
            ratios = DeleteCases[
              Table[If[v[[j]] == 0, If[resvec[[j]] == 0, Nothing, Indeterminate],
                resvec[[j]]/v[[j]]], {j, Length[v]}], Indeterminate];
            If[Length[ratios] > 0 && Length[DeleteDuplicates[ratios, Abs[#1 - #2] < 10^-4 &]] == 1,
              ok = True],
            {i, Length[nullsp]}];
          If[ok, Return[{"ABSORBED", "order=", ord}]];
          If[ord == 1, Return[{"NOT-absorbed", "nullity=", Length[nullsp]}]]]]];
    ord++];
  Return[{"? no stable kernel"}]];
Print["### Absorption check (compact) ###"];
Do[target = targets[[k]];
  act = poleTable[[k, 2]];
  If[act === "NO RULE", Continue[]];
  Do[d0 = act[[j]];
    If[!NumericQ[d0], Continue[]];
    r = AbsorbQ[target, d0];
    Print[ToString[target], " d0=", d0, " -> ", r[[1]], If[Length[r] > 1, " " <> ToString[Rest[r]], ""]],
    {j, Length[act]}],
  {k, Length[targets]}];
