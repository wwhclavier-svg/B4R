(* TB123: theta-cut targets -> K[s]-module of cleared coefficient rows.
   Q: is the saturated K[s]-module L = C_R ∩ K[s]^22 equal to the full
   polynomial lattice K[s]^22?  Decide via row-reduced basis (LatticeBasis,
   polynomial coefficients only) and unit-vector membership in K[s]-span. *)
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];
Get["/root/sr212_stage0/tb123_coeffs_s.mx"];   (* summ = {{nu, cv}} *)

projDir = "/mnt/h/work/Projects/CoefMod";
Get[FileNameJoin[{projDir, "src", "LatticeGB.m"}]];

nuOf[m_] := Replace[m, FIDev`FIIBP`j[_, b__] :> {b}];
theta = {1, 1, 1, 1, 1, 1, 0};
keys = Keys[rulesB];
tgtIdx = nuOf /@ keys;

(* theta-cut: nu >= theta *)
inCut = Select[Range[87], AllTrue[Table[tgtIdx[[#, a]] >= theta[[a]], {a, 7}], TrueQ] &];
Print["targets in top-sector theta-cut: ", Length[inCut], " of 87"];

cv = Table[summ[[inCut[[k]], 2]], {k, Length[inCut]}];

(* ---- K[s]-module: clear denominators (per-vector lcm), rows in K[s]^22 ---- *)
W = Select[latticeClear /@ cv, ! AllTrue[#, Together[#] === 0 &] &];
Print["cleared rows: ", Length[W], "  in Q[s]^22: ",
  AllTrue[Flatten[W], FreeQ[Denominator[#], s] &]];

(* ---- row-reduced (minimal) basis of <W>_{K[s]} ---- *)
Lb = LatticeBasis[W, s];
Print["row-reduced basis count: ", Length[Lb]];
Print["row degrees (Forney): ", Max[Exponent[#, s] & /@ #] & /@ Lb];
Print["supports: ", Table[Select[Range[22], Together[Lb[[k, #]]] =!= 0 &], {k, Length[Lb]}]];

(* ---- is <W>_{K[s]} = K[s]^22?  check each unit vector in the K[s]-span ---- *)
inKs = Table[
  sol = Quiet[Check[LinearSolve[Transpose[Lb], UnitVector[22, j]], $Failed,
                   {LinearSolve::nosol}], {LinearSolve::nosol}];
  ok = ListQ[sol] && AllTrue[sol, FreeQ[Denominator[Together[#]], s] &];
  {j, ok},
  {j, 22}];
Print["e_j in K[s]-span of row-reduced basis: all = ",
  AllTrue[inKs, #[[2]] &]];
Print["  fails: ", Select[inKs, ! #[[2]] &][[All, 1]]];

(* generic rank = number of basis elements vs 22 *)
Print["generic rank = ", Length[Lb], "   (22 = full)"];

(* if the basis is not full: are the nonzero coordinates the 15 nu7=0 ones? *)
used15 = {1, 2, 3, 4, 7, 8, 10, 11, 12, 13, 14, 15, 16, 19, 21};
Print["basis support union: ",
  Union @@ Table[Select[Range[22], Together[Lb[[k, #]]] =!= 0 &], {k, Length[Lb]}]];
Print["= used15 (nu7=0): ",
  Union @@ Table[Select[Range[22], Together[Lb[[k, #]]] =!= 0 &], {k, Length[Lb]}] === used15];
