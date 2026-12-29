(* TB123 v2: theta-cut survivors + nabla-closure -> K[s]-module GB (d=7, s variable).
   A from tb123_A.mx (22x22, d=7 fixed); project onto the 15 used coordinates. *)
Get["/root/sr212_stage0/tb123_A.mx"];        (* {A, Ds, effM22} *)
Get["/root/sr212_stage0/tb123_coeffs_s.mx"]; (* summ = {{nu, cv}} *)
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];

projDir = "/mnt/h/work/Projects/CoefMod";
Get[FileNameJoin[{projDir, "src", "Nabla.m"}]];
Get[FileNameJoin[{projDir, "src", "LatticeGB.m"}]];

A = A /. x_Symbol /; SymbolName[x] === "s" :> s;   (* FIDev`s -> s *)
A = Together[A];

nuOf[m_] := Replace[m, FIDev`FIIBP`j[_, b__] :> {b}];
theta = {1, 1, 1, 1, 1, 1, 0};
keys = Keys[rulesB];
tgtIdx = nuOf /@ keys;
inCut = Select[Range[87], AllTrue[Table[tgtIdx[[#, a]] >= theta[[a]], {a, 7}], TrueQ] &];
Print["theta-cut targets: ", Length[inCut]];

cv = Table[summ[[inCut[[k]], 2]], {k, Length[inCut]}];
used = DeleteDuplicates[Flatten[Table[
   Select[Range[22], Together[cv[[k, #]]] =!= 0 &], {k, Length[cv]}]]];
Print["used coordinates: ", Length[used]];

(* nabla-closure generators (row convention), projected onto used coords *)
orbitGens[v0_, A_, s_, n_] := Module[{vs = {v0}},
  Do[AppendTo[vs, NablaStep[vs[[-1]], A, s]], {n}]; vs];

gens = Join @@ Table[orbitGens[cv[[k]], A, s, 2][[All, used]], {k, Length[cv]}];
Print["nabla-closure generator rows (15-dim): ", Length[gens]];

clear[v_] := Expand[(PolynomialLCM @@ Denominator[v]) v];
W = Select[clear /@ gens, ! AllTrue[#, Together[#] === 0 &] &];
Print["cleared rows: ", Length[W]];

Lb = LatticeBasis[W, s];
Print["row-reduced basis count: ", Length[Lb]];
Print["Forney degrees: ", If[ListQ[Lb], Max[Exponent[#, s] & /@ #] & /@ Lb, Lb]];

satBasis = SaturatedLattice[W, s, s];
Print["saturated basis count: ", Length[satBasis]];
Print["saturated Forney degrees: ",
  If[ListQ[satBasis], Max[Exponent[#, s] & /@ #] & /@ satBasis, satBasis]];

d = Length[used];
inKs = Table[
  sol = Quiet[Check[LinearSolve[Transpose[satBasis], UnitVector[d, j]], $Failed,
                   {LinearSolve::nosol}], {LinearSolve::nosol}];
  ListQ[sol] && AllTrue[sol, FreeQ[Denominator[Together[#]], s] &],
  {j, d}];
Print["= K[s]^", d, " (full lattice in used coords): ", AllTrue[inKs, TrueQ]];
