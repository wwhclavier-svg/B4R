(* ASCII-only final driver: Box pedagogical bootstrap, all reductions via Blade
   1) Blade BLFamilyDefine (Blade-native kinematics, t=2, u=1 numeric)
   2) BLDifferentialEquation[{s}, "PreferredMI"->"Dot"] -> {masters, invs, diffeq}
   3) eps -> (4-$d)/2, run bootstrap pipeline at d=4 and d=6
   4) BLReduce cross-check of concrete targets (pole structure vs bounds)
*)
Get["/home/ykm/work-knowledge/Projects/blade/Blade.wl"];
Get["/home/ykm/work-knowledge/Projects/B4R/B4R-PhaseSpace/src/BootstrapPhaseSpace.wl"];
Print["[setup] Blade + BootstrapPhaseSpace loaded"];

pd = {k1^2, (k1 - p1)^2, (k1 - p1 - p2)^2, (k1 + p4)^2};
lm = {k1}; em = {p1, p2, p3, p4}; cons = {p4 -> -p1 - p2 - p3};
sprule = {
    p1^2 -> s, p2^2 -> t, p3^2 -> u,
    p1*p2 -> (-s - t)/2, p2*p3 -> (-t - u)/2, p1*p3 -> (2 t - s - u)/2};
sector = {1, 1, 1, 1};
numeric = {t -> 2, u -> 1};
Print["[setup] kinematics: p1^2=s, p2^2=t, p3^2=u, p4^2 = t-s-u = 1-s  (t=2,u=1)"];

Blade`BLFamilyDefine[BLFBoxP, 4 - 2 eps, pd, lm, em, cons, sprule, sector, numeric];
Print["[setup] family BLFBoxP defined"];

res = TimeConstrained[Blade`BLDifferentialEquation[{s}, "PreferredMI" -> "Dot"], 1800, $Aborted];
If[res === $Aborted, Print("[FAIL] BLDifferentialEquation timeout"); Abort[]];
{blMasters, invs, diffeq} = res;
Print["[de] Blade masters (N=", Length[blMasters], "): ", blMasters];
Print["[de] invs: ", invs];
Print["[de] diffeq dims: ", Dimensions[diffeq]];

(* eps -> (4-$d)/2,  dJ/ds = A J *)
A = diffeq[[1]] /. eps -> (4 - $d)/2;
Print["[A] 5x5 matrix (symbolic $d, t=2, u=1):"];
Do[Print["   row ", i, ": ", A[[i]]], {i, 5}];

(* sanity: bubbles must decouple with exact scaling *)
Print["[check] row1 (p1-bubble) diagonal: ", Together[A[[1, 1]]], "  == (d-4)/(2s) ? ",
      Together[A[[1, 1]] - ($d - 4)/(2 s)] === 0];
Print["[check] row2 (p4-bubble) diagonal: ", Together[A[[2, 2]]], "  == (4-d)/(2(1-s)) ? ",
      Together[A[[2, 2]] - (4 - $d)/(2 (1 - s))] === 0];
Print["[check] rows 3,4 (t,u-bubbles) zero? ", A[[3]] === Table[0, {5}] && A[[4]] === Table[0, {5}]];

polesSym = CandidateSingularities[A, s];
Print["[Step 1] candidate poles (symbolic d): ", polesSym];

Do[
    dval = dv;
    Print["\n========== Box d = ", dval, " =========="];
    Ad = A /. $d -> dval;
    Print["A(d=", dval, ") = "];
    Do[Print["   row ", i, ": ", Together[Ad[[i]]]], {i, 5}];
    resB = BootstrapAnsatz[Ad, s, "Kmax" -> 8, "JetOrder" -> 6];
    BootstrapSummary[resB];
, {dv, {4, 6}}];

(* ---- Step-7 cross-check: BLReduce of concrete targets ---- *)
Print["\n========== Box: BLReduce cross-check =========="];
Do[
    dval = dv;
    Print["\n--- BLReduce targets at d = ", dval, " (eps = ", (4 - dval)/2, ") ---"];
    red = TimeConstrained[Blade`BLReduce[
        {Blade`BL[BLFBoxP, {1, 1, 1, 2}], Blade`BL[BLFBoxP, {2, 1, 1, 1}]}], 1800, $Aborted];
    If[red === $Aborted, Print("[FAIL] BLReduce timeout"); Continue[]];
    (* extract coefficients *)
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

Print["[PedagogBoxBlade] ALL DONE"];
