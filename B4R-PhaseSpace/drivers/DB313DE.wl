(* ASCII: DB313 Blade DE generation (t=3 fixed) to cross-check Landau points
   Candidate poles of A(s) = IBP-determinant zeros = Landau set
*)
Get["/home/ykm/work-knowledge/Projects/blade/Blade.wl"];
Get["/home/ykm/work-knowledge/Projects/B4R/B4R-PhaseSpace/src/BootstrapPhaseSpace.wl"];
Print["[setup] Blade loaded"];

pd = {l1^2, (l1 + p1)^2, (l1 + p1 + p2)^2, (l2 - p1 - p2)^2,
      (l2 + p4)^2, l2^2, (l1 + l2)^2, (l2 + p2)^2, (l1 + p4)^2};
lm = {l1, l2}; em = {p1, p2, p4}; cons = {};
sprule = {p1^2 -> 0, p2^2 -> 0, p4^2 -> 0, p1*p2 -> s/2,
          p2*p4 -> -(s + t)/2, p1*p4 -> t/2};
sector = {1, 1, 1, 1, 1, 1, 1, 0, 0};
numeric = {t -> 3};
Print["[setup] DB313 family, t=3 fixed, DE variable s"];

Blade`BLFamilyDefine[BLFDB313, 4 - 2 eps, pd, lm, em, cons, sprule, sector, numeric];
Print["[setup] family defined"];

res = TimeConstrained[Blade`BLDifferentialEquation[{s}, "PreferredMI" -> "Dot"], 3000, $Aborted];
If[res === $Aborted, Print["[FAIL] BLDifferentialEquation timeout"]; Abort[]];
{blMasters, invs, diffeq} = res;
Print["[de] Blade masters (N=", Length[blMasters], "):"];
Do[Print["   ", m], {m, blMasters}];
Print["[de] invs: ", invs];
Print["[de] diffeq dims: ", Dimensions[diffeq]];

A = diffeq[[1]] /. eps -> (4 - $d)/2;
Print["[de] A(s) d-generic; collecting pole positions from all entries ..."];
poles = {};
Do[
  Do[
    den = Denominator[Together[A[[i, j]]]];
    If[!FreeQ[den, s],
      AppendTo[poles, DeleteDuplicates[Quiet[Solve[den == 0, s]]]]
    ],
    {j, Length[A[[i]]]}],
  {i, Length[A]}];
poles = DeleteDuplicates[Flatten[poles, 2]];
Print["[de] IBP-determinant / Landau candidate poles (t=3):"];
Do[Print["   s = ", p[[2]]], {p, poles}];
Print["[de] numeric: ", N[Last /@ poles, 6]];

Print["[DB313DE] ALL DONE"];
