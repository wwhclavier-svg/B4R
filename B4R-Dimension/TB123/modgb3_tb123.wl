(* TB123: K[s]-module test of theta-cut coefficient rows.
   1) theta-cut (top sector) -> surviving targets
   2) project coefficients onto the used coordinates
   3) clear denominators -> K[s]^d rows
   4) LatticeBasis (row-reduced) -> Forney degrees, supports
   5) is the saturated module = full K[s]^d?  (unit vectors in K[s]-span) *)
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];
Get["/root/sr212_stage0/tb123_coeffs_s.mx"];

projDir = "/mnt/h/work/Projects/CoefMod";
Get[FileNameJoin[{projDir, "src", "LatticeGB.m"}]];

nuOf[m_] := Replace[m, FIDev`FIIBP`j[_, b__] :> {b}];
theta = {1, 1, 1, 1, 1, 1, 0};
keys = Keys[rulesB];
tgtIdx = nuOf /@ keys;

inCut = Select[Range[87], AllTrue[Table[tgtIdx[[#, a]] >= theta[[a]], {a, 7}], TrueQ] &];
Print["theta-cut targets: ", Length[inCut], " of 87"];

cv = Table[summ[[inCut[[k]], 2]], {k, Length[inCut]}];

(* used coordinates = 15 with nu7=0 *)
used = Select[Range[22], effM22[[#]] /. FIDev`FIIBP`j[_, b__] :> Last[{b}] === 0 &];
used = DeleteDuplicates[Flatten[Table[
   Select[Range[22], Together[cv[[k, #]]] =!= 0 &], {k, Length[cv]}]]];
Print["used coordinates: ", used, "  count = ", Length[used]];

(* project onto used coordinates *)
proj = cv[[All, used]];

(* clear denominators -> K[s]^d *)
clear[v_] := Expand[(PolynomialLCM @@ Denominator[v]) v];
W = Select[clear /@ proj, ! AllTrue[#, Together[#] === 0 &] &];
Print["cleared rows: ", Length[W], "  in Q[s]^", Length[used], ": ",
  AllTrue[Flatten[W], FreeQ[Denominator[#], s] &]];

(* row-reduced basis of <W>_{K[s]} *)
Lb = LatticeBasis[W, s];
Print["row-reduced basis count: ", Length[Lb]];
Print["Forney row degrees: ", Max[Exponent[#, s] & /@ #] & /@ Lb];

(* unit vectors in K[s]-span of the basis?  (= full lattice) *)
d = Length[used];
inKs = Table[
  sol = Quiet[Check[LinearSolve[Transpose[Lb], UnitVector[d, j]], $Failed,
                   {LinearSolve::nosol}], {LinearSolve::nosol}];
  ok = ListQ[sol] && AllTrue[sol, FreeQ[Denominator[Together[#]], s] &];
  {j, ok},
  {j, d}];
Print["e_j in K[s]-span: all = ", AllTrue[inKs, #[[2]] &],
  "   fails: ", Select[inKs, ! #[[2]] &][[All, 1]]];

(* saturation: W : s^Infinity — is the module s-saturated already?
   If some e_j needs s-powers, saturation enlarges; check LatticeBasis of
   the s-saturated module via SaturatedLattice (GB, may be heavy for d=15). *)
Print["--- saturation via SaturatedLattice (d = ", d, ") ---"];
satBasis = SaturatedLattice[proj, s, s];
Print["saturated basis count: ", Length[satBasis]];
Print["saturated Forney degrees: ", Max[Exponent[#, s] & /@ #] & /@ satBasis];
