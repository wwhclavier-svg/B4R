(* Verify corner coefficient denominators vs TB123.md III.8 *)
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];
kinNum = {s -> 3, s1 -> 2, s2 -> 4};

keys = Keys[rulesB];
cornerKey = keys[[1]];

(* index vector extraction under Hold to prevent evaluation of j *)
nuOf[k_] := First[Cases[HoldComplete[k], HoldComplete[FIDev`FIIBP`j[_, b__]] :> {b}]];
Print["corner nu = ", nuOf[cornerKey]];

cv = Table[Together[Coefficient[rulesB[cornerKey], m] /. kinNum], {m, effM22}];
nzIdx = Select[Range[Length[cv]], Together[cv[[#]]] =!= 0 &];
Print["corner nonzero comps = ", Length[nzIdx], "  (TB123.md says 11)"];

i = nzIdx[[1]];
Print["first nonzero component master idx = ", i];
Print["component value: ", cv[[i]]];
d0 = Factor[Denominator[Together[cv[[i]]]]];
Print["denominator: ", d0];
Print["factorization: ", FactorList[d0]];
