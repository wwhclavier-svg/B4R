(* TB123: re-extract coefficients with context-robust kinematics.
   Blade rules use FIDev`FIFam`-context symbols; match by SymbolName. *)
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];

kinFix = {
  x_Symbol /; SymbolName[x] === "s1" :> 2,
  x_Symbol /; SymbolName[x] === "s2" :> 4,
  x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> 7,
  x_Symbol /; SymbolName[x] === "s" :> s
};

keys = Keys[rulesB];
nuOf[k_] := Replace[k, FIDev`FIIBP`j[_, b__] :> {b}];

coeffBlade[tgt_] := Module[{raw},
  raw = Table[Coefficient[rulesB[tgt], m], {m, effM22}];
  Together[raw /. kinFix]];

summ = Table[{nuOf[keys[[k]]], coeffBlade[keys[[k]]]}, {k, Length[keys]}];
DumpSave["/root/sr212_stage0/tb123_coeffs_s.mx", summ];
Print["saved tb123_coeffs_s.mx: ", Length[summ], " targets"];

(* verify: corner denominators, s factors *)
corner = summ[[1, 2]];
i = Select[Range[22], Together[corner[[#]]] =!= 0 &][[1]];
Print["corner nz = ", Count[corner, _?(Together[#] =!= 0 &)]];
Print["corner comp ", i, " = ", corner[[i]]];
Print["corner comp ", i, " denom factors: ",
  FactorList[Denominator[Together[corner[[i]]]]]];
