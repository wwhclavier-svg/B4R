(* TB123: which effMaster directions are actually used by the 87 coefficients? *)
Get["/root/sr212_stage0/tb123_coeffs_s.mx"];
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];

coeffs = summ[[All, 2]];
nzSupport = Table[Select[Range[22], Together[coeffs[[k, #]]] =!= 0 &], {k, Length[summ]}];
union = Union @@ nzSupport;
Print["nonzero-coordinate union = ", union, "  (count ", Length[union], ")"];
Print["never-used coordinates = ", Complement[Range[22], union]];

Print[""];
Print["per-coordinate usage counts:"];
cnt = Count[Flatten[nzSupport], #] & /@ Range[22];
Do[Print["  coord ", j, ": ", cnt[[j]], " targets  ", effM22[[j]]], {j, 22}];

Print[""];
Print["per-target support size (histogram):"];
hist = Tally[Length /@ nzSupport];
Print["  ", Sort[hist]];
