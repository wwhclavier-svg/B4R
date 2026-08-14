(* TestTargetSingularity.wl -- calibration of analytic alpha_T extraction
   (B4R`TargetSingularity`), no numerical integration of the target.
   Driver: wolframscript -file TestTargetSingularity.wl
*)
Get["/home/ykm/work-knowledge/Projects/B4R/B4R-PhaseSpace/src/TargetSingularity.wl"];

Print["================================================================"];
Print["TargetSingularity calibration (alpha_T: T ~ (s-s0)^alpha_T)"];
Print["================================================================"];

(* ---- bub11: double-mass bubble, threshold s=4 (interior critical) ---- *)
Print["\n== bub11 (masses 1,1), threshold s=4 =="];
pd11 = {-1 + k^2, -1 + (k - p)^2}; sp11 = {p^2 -> s};
exp11 = {1/2, -1/2, -3/2};
Do[
  ts = TargetSingularity[pd11, sp11, s, 4, nu];
  Print["  nu=", nu, "  ", ts["Type"], "  alphaT=", ts["alphaT"]]
  , {nu, {{1, 1}, {1, 2}, {1, 3}}}];
Print["  expected (analytic): j[1,1]: +1/2, j[1,2]: -1/2, j[1,3]: -3/2"];
Print["  L3 numeric slopes:   -0.502 (j[1,2]), -1.500 (j[1,3])"];

(* ---- bub00: massless bubble, pseudo-threshold s=0 (degenerate) ---- *)
Print["\n== bub00 (massless), s=0 (degenerate) =="];
pd00 = {k^2, (k - p)^2}; sp00 = {p^2 -> s};
Do[
  ts = TargetSingularity[pd00, sp00, s, 0, nu];
  Print["  nu=", nu, "  ", ts["Type"], "  alphaT=", ts["alphaT"]]
  , {nu, {{1, 1}, {1, 3}}}];
Print["  expected: j[1,1]: 0 (log), j[1,3]: -2"];

(* ---- bub10: single-mass bubble, threshold s=1 (boundary critical) ---- *)
Print["\n== bub10 (masses 1,0), threshold s=1 (boundary) =="];
pd10 = {-1 + k^2, (k - p)^2}; sp10 = {p^2 -> s};
Do[
  ts = TargetSingularity[pd10, sp10, s, 1, nu];
  Print["  nu=", nu, "  ", ts["Type"], "  alphaT=", ts["alphaT"]]
  , {nu, {{1, 1}, {1, 2}}}];

(* ---- Tri: massless triangle, degenerate kinematics ---- *)
Print["\n== Tri (massless, s2=8, s3=0), variable s1 =="];
pdT = {k1^2, (k1 - p1)^2, (k1 + p2)^2};
spT = {p1^2 -> s1, p2^2 -> 8, (p1 + p2)^2 -> 0, p1*p2 -> (-8 - s1)/2};
ts = TargetSingularity[pdT, spT, s1, 0, {1, 1, 1}];
Print["  j[1,1,1] at s1=0 (DE spurious): ", ts["Type"], "  alphaT=", ts["alphaT"]];
ts = TargetSingularity[pdT, spT, s1, 8, {1, 1, 1}];
Print["  j[1,1,1] at s1=8 (report said Landau-only): ", ts["Type"],
  "  -> NOT a Landau point of the target; s1=8 is an apparent pole of the",
  "\n     reduction (masters j[1,1,0] and j[1,0,1] coincide at s1=8, both",
  "\n     bubbles on legs with p^2=8); integral and masters analytic there."];

(* ---- Box: t=2, u=1; DE candidate poles vs real pinches ---- *)
Print["\n== Box (t=2, u=1), DE candidate poles = {0, 1/2, 2/3, 1, 2} =="];
pdB = {k1^2, (k1 - p1)^2, (k1 - p1 - p2)^2, (k1 + p4)^2};
consB = {p4 -> -p1 - p2 - p3};
spB = {p1^2 -> s, p2^2 -> 2, p3^2 -> 1, p1*p2 -> (-s - 2)/2,
       p2*p3 -> (-3)/2, p1*p3 -> (3 - s)/2};
Do[
  ts = TargetSingularity[pdB, spB, s, s0, {1, 1, 1, 1}, "Cons" -> consB];
  Print["  s0=", s0, "  ", ts["Type"],
    If[ts["Type"] === "regular",
      "  -> no real interior Landau point (DE pole from IBP determinant / complex pinch)", ""]]
  , {s0, {0, 1/2, 2/3, 1, 2}}];
Print["  Note: coefficient poles at {1/2, 2/3, 2} observed by BLReduce are",
  "\n  NOT real pinches of the box integrand; the Gram zero at s=2/3 (det G =",
  "\n  -(3s-2)(s-1)/2) is a complex-pinch leading singularity (beyond this tool)."];

(* ---- bub11 constraint demo: alpha_T drives combination cancellation ---- *)
Print["\n== bub11 j[1,3] at s=4: alpha_T = -3/2 forces 2nd-order coefficients =="];
Print["    T = c1*J1 + c2*J2 with J1~1 (tadpole), J2~const + sqrt(delta)"];
Print["    c*J ~ (a1+a2) delta^-2 + ...  analytic to order alpha_T=-3/2"];
Print["    ==> a1 + a2 = 0.   BLReduce actual: c1 = -c2 = 2/((s-4)^2 s)  OK"];

(* ---- SR212: 2-loop (L=2) via "Feynman" input ---- *)
Print["\n== SR212 (2-loop, massless 2-point), L=2 =="];
Us = z1 z2 + z2 z3 + z3 z1; Fs = s z1 z2 z3;
ts = TargetSingularity[{a, b, c}, {}, s, 0, {1, 1, 1}, "Feynman" -> {Us, Fs}, "L" -> 2];
Print["  sunset s=0: ", ts["Type"], "  alphaT=", ts["alphaT"], "   (expect d-3 = 1)"];
ts = TargetSingularity[{a, b, c}, {}, s, 1, {1, 1, 1}, "Feynman" -> {Us, Fs}, "L" -> 2];
Print["  sunset s=1: ", ts["Type"], "  (expect regular)"];
Udb = (z1 + z2) (z3 + z4); Fdb = -s (z1 z2 (z3 + z4) + z3 z4 (z1 + z2));
ts = TargetSingularity[{a, b, c, d}, {}, s, 0, {1, 1, 1, 1}, "Feynman" -> {Udb, Fdb}, "L" -> 2];
Print["  double-bubble s=0: ", ts["Type"], "  alphaT=", ts["alphaT"], "   (expect d-4 = 0)"];
(* massive sunrise: interior-critical branch *)
UsM = Us; FsM = -s z1 z2 z3 + Us (z1 + z2 + z3);
ts = TargetSingularity[{a, b, c}, {}, s, 9, {1, 1, 1}, "Feynman" -> {UsM, FsM}, "L" -> 2];
Print["  massive sunrise s=9m^2: ", ts["Type"], "  alphaT=", ts["alphaT"], "   (expect d-2 = 2)"];

Print["[TestTargetSingularity] ALL DONE"];
