(* tb123_drr4.wl — 双向候选集 + 精确吸收检查 (Series 极限) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_drr.mx"];
If[FileExistsQ["tb123_poles2.mx"], Get["tb123_poles2.mx"]; poleTable = poleTable2,
  Get["tb123_poles.mx"]];
Print["CM dims: ", Dimensions[CM]];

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

detR = Det[CMd];
detRnum = Together[detR /. kinNum];
Sdet = numRoots[Numerator[detRnum], d];
elemPoles = {};
Do[Do[el = CMd[[i, j]] /. kinNum;
    If[el === 0, Continue[]];
    elT = Together[el];
    pz = numRoots[Denominator[elT], d];
    elemPoles = DeleteDuplicates[Join[elemPoles, pz]],
    {j, Length[CMd[[i]]]}], {i, Length[CMd]}];
Sfull = DeleteDuplicates[Join[Sdet, elemPoles]];
Print["S (full): ", Sort[Sfull]];

(* ── 双向候选集: d_* = s0 ± 2k ── *)
depth[nu_] := Max[Total[Max[#, 0] & /@ nu], 1];
candPoles2[nu_] := Module[{dep = depth[nu], ps = {}},
  Do[Do[AppendTo[ps, s0 + 2 k]; AppendTo[ps, s0 - 2 k], {k, 0, dep}], {s0, Sfull}];
  DeleteDuplicates[ps]];
Print["### Bidirectional candidate vs actual ###"];
mismatch = 0;
Do[target = targets[[k]];
  act = poleTable[[k, 2]];
  If[act === "NO RULE", Continue[]];
  nu = Rest[List @@ target];
  cand = candPoles2[nu];
  miss = Complement[act, cand];
  If[miss =!= {}, mismatch++];
  Print[ToString[target], "  actual=", act, "  MISSING=", miss],
  {k, Length[targets]}];
Print["  #mismatches: ", mismatch, "/", Length[targets]];

(* ── 精确吸收: 极点处用极限 R*(d-d0-2) 的核 ── *)
Print["### Absorption (exact limit) ###"];
CheckAbsorb3[target_, d0_] := Module[{rule, expr, coeffs, resvec, Rlim, nullsp, v, ratios, ord},
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Return["NO RULE"]];
  expr = rule[[1, 2]];
  coeffs = Coefficient[expr, #] & /@ effR;
  resvec = Table[Quiet[Residue[coeffs[[i]] /. normD, {d, d0}]], {i, Length[effR]}];
  If[AllTrue[resvec, # === 0 &], Return["zero residue"]];
  ord = 1;
  While[ord <= 6,
    (* R 在 d0+2 的 Laurent 主部: lim (d-d0-2)^ord * R *)
    Rlim = (d - (d0 + 2))^ord * CMd;
    Rlim = Quiet[Limit[Rlim, d -> d0 + 2]];
    If[MatrixQ[Rlim] && !FreeQ[Rlim, Indeterminate] === False,
      Rlim = Rlim /. kinNum;
      If[MatrixQ[Rlim],
        nullsp = NullSpace[Transpose[N[Rlim]]];
        If[Length[nullsp] > 0,
          Do[v = nullsp[[i]];
            If[Length[resvec] != Length[v], Continue[]];
            ratios = DeleteCases[
              Table[If[v[[j]] == 0, If[resvec[[j]] == 0, Nothing, Indeterminate],
                resvec[[j]]/v[[j]]], {j, Length[v]}], Indeterminate];
            If[Length[ratios] > 0 && Length[DeleteDuplicates[ratios, Abs[#1 - #2] < 10^-4 &]] == 1,
              Return[{"ABSORBED (order " <> ToString[ord] <> ")", resvec, v}]],
            {i, Length[nullsp]}];
          If[ord == 1, Return[{"NOT absorbed (leading order)", "nullity=", Length[nullsp], "res=", resvec}]]
        ]];
    ord++];
  Return[{"no stable kernel up to order 6"}]];
Do[target = targets[[k]];
  act = poleTable[[k, 2]];
  If[act === "NO RULE", Continue[]];
  Do[d0 = act[[j]];
    If[!NumericQ[d0], Continue[]];
    Print[ToString[target], "  d0=", d0, "  -> ", CheckAbsorb3[target, d0][[1]]],
    {j, Length[act]}],
  {k, Length[targets]}];
