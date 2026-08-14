(* ::Package:: *)
(* DiagDRRPoles.wl -- physical pole set (CandidateDimPoles) vs DRR recurrence singularities *)
(*
  Question: how is the CandidateDimPoles pole set P (combinatorial subgraph + Gamma
  prefactor analysis, zero IBP cost) related to the poles/zeros of the dimensional
  recurrence DRR:  M(d+2) = pref(d) * C(d) * M(d) ?  Can the FIDRR Blade engine verify it?

  Testable propositions (all checked by this script):
    [1] Inclusion: zeros of CMatrix element denominators = recurrence singularities P_rec.
        In the physical region (d >= 2), P_rec must be covered by P:
            P_rec cap [2, dMax]  subset  P
        (this is the "combinatorial pole set completeness" check, no extra IBP solve).
    [2] Regularity: at every physical pole dstar in P, det C(dstar) != 0 (if det analytic)
        -> physical poles are NOT recurrence singularities; the recurrence is regular/invertible there.
    [3] Non-invertibility: zero set Z_rec of det C(d) (plus its poles = divergent matrix elements),
        report overlap/separation between Z_rec and P.
    [4] Zeros: numerator zeros of CMatrix elements (reduction-coefficient zeros), informative only.

  Run: wolframscript -script DiagDRRPoles.wl
  Deps: FIDev (FIDRR Blade backend), Blade; DimBootstrap.wl (CandidateDimPoles)
*)
Off[General::shdw];
$FIDevRoot = AbsoluteFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "FIDev"}]];
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "DimBootstrap.wl"}]];

pass = 0; fail = 0;
ck[t_, c_] := If[TrueQ[c], pass++; Print["  PASS: ", t], fail++; Print["  FAIL: ", t]];

(* denominator zeros of CMatrix elements (recurrence singularities),
   numerator zeros (reduction-coefficient zeros).
   NOTE: BladeDRR returns CMatrix in terms of the fully-qualified symbol
   FIDev`FIDRR`Private`d; normalize any symbol named "d" to the global d. *)
normD[expr_] := expr /. x_Symbol /; SymbolName[x] === "d" :> d;

DRRPoleData[cm_] := Module[{cmN, nums, dens, nz, dz},
  cmN = normD /@ cm;
  {nums, dens} = Transpose[
    Table[With[{t = Together[cmN[[i, j]]]}, {Numerator[t], Denominator[t]}],
      {i, Length[cmN]}, {j, Length[cmN]}]] // Flatten[#, 1] & // Transpose;
  nz = Union[Flatten[Table[d /. Solve[nums[[k]] == 0, d], {k, Length[nums]}]]];
  dz = Union[Flatten[Table[d /. Solve[dens[[k]] == 0, d], {k, Length[dens]}]]];
  {Select[dz, NumericQ[#] &], Select[nz, NumericQ[#] &], cmN}
];

analyze[top_, fam_, masters_, seeds_, poleInts_, dMax_] := Module[
  {dr, cm, cmN, detC, recPoles, coefZeros, cand, physCand,
   recInRange, extra, detZerosNum, detPolesNum, reg, dd, detVals},
  Print["\n========== ", fam, " =========="];
  Print["  masters: ", masters];
  dr = DimensionalRecurrence[top, fam, masters, seeds, Method -> "Blade"];
  If[!AssociationQ[dr] || !KeyExistsQ[dr, "CMatrix"],
    Print["  !! DimensionalRecurrence[Blade] failed -- cannot verify."]; Return[$Failed]];
  cm = dr["CMatrix"];
  Print["  CMatrix dims: ", Dimensions[cm]];
  Print["  CMatrix (normalized d) = "];
  Do[Print["    ", Together[normD[cm[[i]]]]], {i, Length[cm]}];

  (* ---- [1] recurrence singularities vs physical poles ---- *)
  {recPoles, coefZeros, cmN} = DRRPoleData[cm];
  Print["  CMatrix denominator zeros (P_rec): ", Sort[recPoles]];
  Print["  CMatrix numerator zeros (coeff zeros): ", Sort[coefZeros]];

  (* physical pole set from explicit integral set (Blade path has empty IBPEquations) *)
  cand = CandidateDimPoles[top, poleInts, $d, dMax];
  Print["  CandidateDimPoles (physical P, d>=2): ", cand];

  recInRange = Select[recPoles, # >= 2 && # <= dMax &];
  extra = Complement[recInRange, cand];
  ck[fam <> ": physical-region recurrence poles P_rec cap [2," <> ToString[dMax] <> "] subset P",
     extra === {}];
  If[extra =!= {}, Print["      !! uncovered: ", extra]];

  (* ---- [2]+[3] det C structure ---- *)
  detC = Together[Det[cmN]];
  Print["  det C(d) = ", detC];
  detZerosNum = Sort[Flatten[{d /. Solve[Numerator[detC] == 0, d]}]];
  detPolesNum = Sort[Flatten[{d /. Solve[Denominator[detC] == 0, d]}]];
  Print["  det C zeros (non-invertible Z_rec): ", Select[detZerosNum, NumericQ[#] &]];
  Print["  det C poles (divergent elements): ", Select[detPolesNum, NumericQ[#] &]];

  (* ---- [2] regularity at physical poles: numeric det C(dstar) ---- *)
  physCand = Select[cand, # >= 2 && # <= dMax &];
  detVals = Table[
    dd = physCand[[k]];
    With[{v = Quiet[Det[cmN /. d -> dd]]},
      If[NumericQ[v], v, "non-numeric"]], {k, Length[physCand]}];
  Print["  det C at physical poles: ",
    Table[physCand[[k]] -> detVals[[k]], {k, Length[physCand]}]];
  reg = Table[physCand[[k]] -> (NumericQ[detVals[[k]]] && Abs[detVals[[k]]] > 10^-8),
    {k, Length[physCand]}];
  ck[fam <> ": det C != 0 at physical poles (recurrence regular there)",
     AllTrue[reg, Last]];
  Print["  Z_rec cap P = ", Intersection[Select[detZerosNum, NumericQ[#] && # >= 2 &], physCand],
        "   (empty = physical poles and non-invertibility points fully separated)"];
];

(* ===== bubEqual: 1L bubble m1=m2=1, s=1 ===== *)
topB = Topology["bubEqual", {m1 -> 1, s -> 1}];
analyze[topB, "bubEqual", {j["bubEqual", 1, 1], j["bubEqual", 1, 0]},
  {{1, 1}, {1, 0}}, {j["bubEqual", 1, 1], j["bubEqual", 1, 0], j["bubEqual", 1, 2]}, 6];

(* ===== VC111: 2L vacuum sunrise (unequal masses m = 1,2,3) ===== *)
topV = Topology["VC111", {m1 -> 1, m2 -> 2, m3 -> 3}];
analyze[topV, "VC111", {j["VC111", 1, 1, 1], j["VC111", 1, 1, 0],
   j["VC111", 1, 0, 1], j["VC111", 0, 1, 1]},
  {{1, 1, 1}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}},
  {j["VC111", 1, 1, 1], j["VC111", 1, 1, 0], j["VC111", 1, 0, 1], j["VC111", 0, 1, 1]}, 6];

(* ===== tri0: massless triangle, degenerate kinematics s3=0 ((p1+p2)^2 = 0) =====
   TRI family: propagators {l^2, (l+p1)^2, (l+p1+p2)^2}, Replacements
   {p1^2->M1, p2^2->M2, p1*p2->(M3-M1-M2)/2}; s3 = (p1+p2)^2 = M3.
   Degenerate: M3 -> 0. Masters {j[1,1,1], j[1,1,0], j[1,0,1]} (tadpoles scaleless).
   PhaseSpace track found: with msq=0, s3=0 the tadpole and the (p1+p2)^2=0-leg
   bubble are scaleless; top triangle reducible, 2-master basis. *)
topT = Topology["tri0", {M1 -> 1, M2 -> 1, M3 -> 0}];
analyze[topT, "tri0deg", {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1]},
  {{1, 1, 1}, {1, 1, 0}, {1, 0, 1}},
  {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1], j["tri0", 1, 2, 1]}, 6];

Print["\n===== summary: ", pass, " PASS, ", fail, " FAIL ====="];
If[fail > 0, Exit[1], Exit[0]];
