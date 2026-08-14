(* ASCII driver: SR212 (2-loop, massless 2-point) full bootstrap via Blade
   1) BLFamilyDefine + BLDifferentialEquation -> DE A(s), 2 masters
   2) BootstrapPhaseSpace pipeline at d=4 and d=6 (ansatz + constraints)
   3) BLReduce cross-check of concrete targets vs bounds
*)
Get["/home/ykm/work-knowledge/Projects/blade/Blade.wl"];
Get["/home/ykm/work-knowledge/Projects/B4R/B4R-PhaseSpace/src/BootstrapPhaseSpace.wl"];
Print["[setup] Blade + BootstrapPhaseSpace loaded"];

pd = {l1^2, (l1 + p1)^2, l2^2, (l2 + p1)^2, (l1 + l2 + p1)^2};
lm = {l1, l2}; em = {p1}; cons = {};
sprule = {p1^2 -> s};
sector = {1, 1, 1, 1, 1};
Print["[setup] PD = ", pd];

Blade`BLFamilyDefine[BLFSR212P, 4 - 2 eps, pd, lm, em, cons, sprule, sector, {}];
Print["[setup] family BLFSR212P defined"];

res = TimeConstrained[Blade`BLDifferentialEquation[{s}, "PreferredMI" -> "Dot"], 2700, $Aborted];
If[res === $Aborted, Print["[FAIL] BLDifferentialEquation timeout"]; Abort[]];
{blMasters, invs, diffeq} = res;
Print["[de] Blade masters (N=", Length[blMasters], "): ", blMasters];
Print["[de] invs: ", invs];
Print["[de] diffeq dims: ", Dimensions[diffeq]];

A = diffeq[[1]] /. eps -> (4 - $d)/2;
Print["[A] 2x2 matrix (symbolic $d):"];
Do[Print["   row ", i, ": ", A[[i]]], {i, 2}];

polesSym = CandidateSingularities[A, s];
Print["[Step 1] candidate poles (symbolic d): ", polesSym];

Do[
  dval = dv;
  Print["\n========== SR212 d = ", dval, " =========="];
  Ad = A /. $d -> dval;
  Print["A(d=", dval, ") = "];
  Do[Print["   row ", i, ": ", Together[Ad[[i]]]], {i, 2}];
  resB = BootstrapAnsatz[Ad, s, "Kmax" -> 8, "JetOrder" -> 6];
  BootstrapSummary[resB];
, {dv, {4, 6}}];

(* ---- BLReduce cross-check ---- *)
Print["\n========== SR212: BLReduce cross-check =========="];
Do[
  dval = dv;
  Print["\n--- targets at d = ", dval, " (eps = ", (4 - dval)/2, ") ---"];
  red = TimeConstrained[Blade`BLReduce[
      {Blade`BL[BLFSR212P, {1, 1, 1, 1, 1}], Blade`BL[BLFSR212P, {1, 1, 1, 1, 2}]}],
      2700, $Aborted];
  If[red === $Aborted, Print("[FAIL] BLReduce timeout"); Continue[]];
  termsAll = Flatten[If[Head[#] === Plus, List @@ #, {#}] & /@ red];
  termsAll = DeleteCases[termsAll, _BL];
  Do[
    coeff = If[Head[t] === Times, t /. Blade`BL[__] -> 1, 1];
    mi = Cases[{t}, Blade`BL[__], Infinity];
    If[mi === {}, Continue[]];
    cp = Together[coeff /. eps -> (4 - dval)/2];
    poles = DeleteDuplicates[Quiet[Solve[Denominator[cp] == 0, s]]];
    Print["  c[", mi[[1, 2]], "] = ", cp];
    Print["     poles(s): ", poles,
      "   growth: ", If[FreeQ[Denominator[cp], s], 0,
        Exponent[Expand[Numerator[cp]], s] - Exponent[Expand[Denominator[cp]], s]]];
  , {t, termsAll}];
, {dv, {4, 6}}];

Print["[SR212Bootstrap] ALL DONE"];
