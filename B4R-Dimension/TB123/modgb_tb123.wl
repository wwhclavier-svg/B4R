(* TB123: theta-cut projection of the target set (top sector theta = {1,1,1,1,1,1,0}),
   then module Groebner basis of the surviving coefficient ROW VECTORS. *)
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];
Get["/root/sr212_stage0/tb123_coeffs_s.mx"];   (* summ = {{nu, cv}}, kinFix applied, s symbolic *)

nuOf[m_] := Replace[m, FIDev`FIIBP`j[_, b__] :> {b}];
theta = {1, 1, 1, 1, 1, 1, 0};

keys = Keys[rulesB];
tgtIdx = nuOf /@ keys;

(* theta-cut: keep nu >= theta (top sector, nu7 >= 0); zero the rest *)
inTheta[k_] := AllTrue[Table[tgtIdx[[k, a]] >= theta[[a]], {a, 7}], TrueQ];
inCut = Select[Range[87], inTheta];
Print["targets in top-sector theta-cut: ", Length[inCut], " of 87"];
Print["  excluded: ", 87 - Length[inCut],
  "  (rank targets nu7<0 and sub-sector targets)"];

(* coefficient rows of the surviving targets *)
cv = Table[summ[[inCut[[k]], 2]], {k, Length[inCut]}];
Print["surviving coefficient matrix dims: ", Dimensions[cv]];

(* ---- module Groebner basis via CoefMod LatticeGB ---- *)
projDir = "/mnt/h/work/Projects/CoefMod";
Get[FileNameJoin[{projDir, "src", "LatticeGB.m"}]];

(* clear denominators -> K[s]^22 row vectors (K = Q, s1=s2=const, d=7) *)
W = Select[latticeClear /@ cv, ! AllTrue[#, Together[#] === 0 &] &];
Print["cleared generator count: ", Length[W]];

(* singular divisor: s (only s-poles observed) *)
Ds = s;
sat = ModuleSaturation[W, Ds, s];
Print["saturation generator count: ", Length[sat]];
If[Length[sat] > 0,
  Lb = LatticeBasis[sat, s];
  Print["row-reduced basis count: ", Length[Lb]];
  Print["row degrees (Forney nu_a): ", Max[Exponent[#, s] & /@ #] & /@ Lb];
  Print["basis support (nonzero coords): ",
    Table[Select[Range[22], Together[Lb[[k, #]]] =!= 0 &], {k, Length[Lb]}]];
  Print["generic rank (basis count): ", Length[Lb], "  (field rank was 15)"];
  Print["full lattice K[s]^22: ",
    Length[Lb] === 22 && AllTrue[Lb, # === UnitVector[22, First[Select[Range[22], #[[#]] =!= 0 &]]] &]];
];
