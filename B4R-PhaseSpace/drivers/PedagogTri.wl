(* ASCII-only driver: Tri pedagogical examples
   1) Full bootstrap pipeline on cached Blade DE  A(s1)=diag((d-4)/(2 s1), 0)
      at d=4 and d=6
   2) j[1,1,1] reduction coefficients (cached BLReduce): pole structure vs
      candidate set {0} -- s1=8 is a Landau-only point (Joint case)
*)
Get["/home/ykm/work-knowledge/Projects/FIDev/FIDev.wl"];
Get["/home/ykm/work-knowledge/Projects/B4R/B4R-PhaseSpace/src/BootstrapPhaseSpace.wl"];
Remove["Global`*"];

(* --- cached Blade DE for Tri: {masters, invs, diffeq} --- *)
masters = {j[Tri, 1, 1, 0], j[Tri, 1, 0, 1]};
Asym[s1_, d_] := {{(d - 4)/(2 s1), 0}, {0, 0}};

Print["================================================================"];
Print["Tri: cached Blade DE  A(s1) = diag((d-4)/(2 s1), 0),  masters = ", masters];
Print["================================================================"];

(* candidate poles from symbolic-d A *)
polesSym = CandidateSingularities[Asym[s1, $d], s1];
Print["[Step 1] candidate poles (symbolic d): ", polesSym];

Do[
  dval = dv;
  Print["\n========== Tri d = ", dval, " =========="];
  A = Asym[s1, dval];
  Print["A = ", MatrixForm[A]];
  (* full pipeline *)
  res = BootstrapAnsatz[A, s1, "Kmax" -> 8, "JetOrder" -> 6];
  BootstrapSummary[res];
, {dv, {4, 6}}];

(* --- j[1,1,1] reduction coefficient analysis (Blade BLReduce, cached) --- *)
Print["\n================================================================"];
Print["Tri: top-triangle reduction coefficients  j[1,1,1] = c1*j[1,1,0] + c2*j[1,0,1]"];
Print["  (Blade BLReduce, degenerate kinematics msq=0, s2=8, s3=0; report section 4)"];
Print["================================================================"];
eps = (4 - $d)/2;
c1 = (1 - 2 eps)/(eps (s1 - 8));
c2 = -(1 - 2 eps)/(eps (s1 - 8));
Print["c1(s1) = ", c1, "   c2(s1) = ", c2];
Print["poles of c1/c2 (d-generic): ", Solve[Denominator[Together[c1]] == 0, s1]];
Print["  -> s1=8: ", "DE pole? ", FreeQ[Solve[Denominator[Together[Asym[s1, $d][[1,1]]]] == 0, s1], s1 -> 8],
      "  (candidate set from A is {0}) -- s1=8 is a Landau-only point, Joint case"];
Print["growth at infinity: deg(num)-deg(den) = ", 
  (Exponent[Expand[Numerator[Together[c1]]], s1] - Exponent[Expand[Denominator[Together[c1]]], s1])];
Print["  d=4 (eps->0): c1 = ", c1 /. $d -> 4, " (eps pole order 1, d-pole only at s1=8)"];
Print["  d=6: c1 = ", c1 /. $d -> 6, "  poles: ", 
  DeleteDuplicates[Solve[Denominator[Together[c1 /. $d -> 6]] == 0, s1]]];
Print["[PedagogTri] ALL DONE"];
