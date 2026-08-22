(* TB123 Stage B (part): fine structure of the 15-dim subspace.
   Project the 87 coefficients onto the 15 used coordinates (nu7=0 masters),
   then test whether the R-span (R = Q[s, s^-1]) equals R^15 or is finer. *)
Get["/root/sr212_stage0/tb123_coeffs_s.mx"];
coeffs = summ[[All, 2]];
used15 = {1, 2, 3, 4, 7, 8, 10, 11, 12, 13, 14, 15, 16, 19, 21};

proj = coeffs[[All, used15]];          (* 87 x 15 over Q(s) *)
Print["projected dims: ", Dimensions[proj]];

(* field rank *)
fr = Max[Table[MatrixRank[N[proj /. s -> p, 50]], {p, {7, 9, 11, 13}}]];
Print["field rank of projected = ", fr, "  (expect 15)"];

(* R = Q[s, D^-1], D = s  (the only s-singular factor observed) *)
Ds = s;
inR[h_] := AllTrue[Select[FactorList[Denominator[Together[h]]][[All, 1]],
     ! FreeQ[#, s] &],
   Function[g, PolynomialRemainder[Ds, g, s] === 0]];

(* pick 15 independent rows numerically *)
ind = {};
Do[
  If[MatrixRank[N[proj[[Join[ind, {k}]]] /. s -> 7, 50]] == Length[ind] + 1,
    AppendTo[ind, k]],
  {k, 87}];
Print["independent rows: ", Length[ind]];

(* symbolically solve e_j (in 15-dim) = Sum h_a proj[a], check h in R *)
VS = Transpose[proj[[ind]]];
resTab = Table[
  h = Quiet[Check[LinearSolve[VS, UnitVector[15, j]], $Failed, {LinearSolve::nosol}],
            {LinearSolve::nosol}];
  ok = ListQ[h] && AllTrue[h, inR];
  {j, ok},
  {j, 15}];
Print["e_j in R-span of 15-subset (R = Q[s,s^-1]): "];
Print["  all: ", AllTrue[resTab, #[[2]] &]];
Print["  per j: ", resTab];
