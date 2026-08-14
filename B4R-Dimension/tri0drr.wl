Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

topT = Topology["tri0", {M1 -> 1, M2 -> 2, M3 -> 0}];
masters = {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1]};
seeds = {{1, 1, 1}, {1, 1, 0}, {1, 0, 1}};
dr = DimensionalRecurrence[topT, "tri0", masters, seeds, Method -> "Blade"];
If[AssociationQ[dr] && KeyExistsQ[dr, "CMatrix"],
  cm = dr["CMatrix"];
  cmN = cm /. x_Symbol /; SymbolName[x] === "d" :> d;
  Print["CMatrix (M1=1, M2=2, M3=0):"];
  Do[Print["  row ", i, ": ", Together[cmN[[i]]]], {i, Length[cmN]}];
  Print["det C = ", Together[Det[cmN]]];
  Print["V_ext = ", (M1 M2 - ((M3 - M1 - M2)/2)^2) /. {M1 -> 1, M2 -> 2, M3 -> 0}],
  Print["DRR failed: ", dr]];
