(* TB123 static analysis (no A(s) needed): s-pole profiles + sample span.
   Data: 87 coefficient vectors c_nu(s) in Q(s)^22 (s1=2, s2=4, d=7). *)
Get["/root/sr212_stage0/tb123_coeffs_s.mx"];   (* summ = {{nu, cv}, ...} *)
coeffs = summ[[All, 2]];
nT = Length[coeffs]; r = Length[First[coeffs]];

(* ---- s-divisor product from all coefficient denominators ---- *)
sFacs = DeleteDuplicates[Flatten[
   Table[Select[FactorList[Denominator[Together[coeffs[[k, i]]]]][[All, 1]],
     ! FreeQ[#, s] &], {k, nT}, {i, r}]]];
Print["s-factors appearing: ", sFacs];
Ds = Times @@ sFacs;

(* ---- pole order at each s-factor for every target (q_true) ---- *)
qTrueTab = Table[
  {Table[Max[Table[
     With[{den = Denominator[Together[coeffs[[k, i]]]]},
       If[FreeQ[den, f], 0, Exponent[Factor[den], f]]],
     {i, r}]], {f, sFacs}],
   summ[[k, 1]]},
  {k, nT}];
Print["q_true summary (per factor: #targets with order>0):"];
Do[Print["  ", sFacs[[j]], ": ",
  Count[qTrueTab, {q_, _} /; q[[j]] > 0], " targets  max order ",
  Max[qTrueTab[[All, 1, j]]]], {j, Length[sFacs]}];

(* ---- field rank over Q(s): numeric at generic points ---- *)
pts = {7, 9, 11, 13};    (* non-singular s values *)
fr = Max[Table[MatrixRank[N[coeffs /. s -> p, 50]], {p, pts}]];
Print["field rank (numeric) = ", fr, "  (r = ", r, ")"];

(* ---- sample span saturation: e_j in R-span of the 87 vectors? ---- *)
(* select an independent r-subset numerically *)
sel = {}; V0 = {};
Do[
  cand = N[coeffs[[k]] /. s -> 7, 50];
  If[Length[sel] < r && MatrixRank[Join[V0, {cand}]] == Length[sel] + 1,
    AppendTo[sel, k]; AppendTo[V0, cand]],
  {k, nT}];
Print["independent subset size = ", Length[sel]];
If[Length[sel] < r, Print["rank deficient; no R-span test"]; Quit[]];

VS = Transpose[coeffs[[sel]]];
inR = Table[
  h = Quiet[Check[LinearSolve[VS, UnitVector[r, j]], $Failed, {LinearSolve::nosol}],
            {LinearSolve::nosol}];
  ok = ListQ[h] && AllTrue[h, Function[hh,
     AllTrue[Select[FactorList[Denominator[Together[hh]]][[All, 1]],
              ! FreeQ[#, s] &],
       Function[g, PolynomialRemainder[Ds, g, s] === 0]]]];
  {j, ok},
  {j, r}];
Print["e_j in R-span of the ", Length[sel], "-subset (of 87):"];
Print["  all: ", AllTrue[inR, #[[2]] &], "   ", inR];
