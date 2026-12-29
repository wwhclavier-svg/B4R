(* TB123: sector support of effMasters and targets; theta-cut projection.
   theta = {1,1,1,1,1,1,0} (top sector, 6 propagators, 7th = ISP slot).
   P_theta(J(nu)) = 0 if exists a: nu_a < theta_a. *)
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];

nuOf[m_] := Replace[m, FIDev`FIIBP`j[_, b__] :> {b}];
theta = {1, 1, 1, 1, 1, 1, 0};

(* 22 effMasters: index vectors + sector supports *)
effIdx = nuOf /@ effM22;
Print["=== 22 effMasters sector supports (nu1..nu6 >= 1 positions) ==="];
Do[Print["  master ", k, ": nu = ", effIdx[[k]],
  "   support = ", Select[Range[6], effIdx[[k, #]] >= 1 &],
  "   nu7 = ", effIdx[[k, 7]],
  "   in theta-cut (nu>=theta): ", AllTrue[Range[7], effIdx[[k, #]] >= theta[[#]] &]],
  {k, 22}];

Print[""];
Print["=== 87 targets: split by theta-cut ==="];
keys = Keys[rulesB];
tgtIdx = nuOf /@ keys;
inCut = Select[Range[87],
  AllTrue[Range[7], tgtIdx[[#1, #2]] >= theta[[#2]] &] &];
Print["targets satisfying nu >= theta (top-sector cut, nu7>=0): ",
  Length[inCut], " of 87"];
Print["  their nu: ", tgtIdx[[inCut]]];
Print["excluded (nu7 < 0 = rank, or missing propagator): ",
  Complement[Range[87], inCut] // Length, " targets"];
Print["  sample excluded: ",
  Take[tgtIdx[[Complement[Range[87], inCut]]], 8]];
