If[KeyExistsQ["ParallelOptions"/.SystemOptions["ParallelOptions"],#],SetSystemOptions["ParallelOptions"->#->1]]&/@{"ParallelThreadNumber","MKLThreadNumber"};
SetDim[4 - 2*eps];
Internal = {k1};
External = {p1, p2, p3, p4};
MomentumConservation = {p4 -> -p1 - p2 - p3};
Replacements = {p1^2 -> s, p1*p2 -> (-s - t)/2, p1*p3 -> (-s + 2*t - u)/2, p2^2 -> t, p2*p3 -> (-t - u)/2, p3^2 -> u};
Propagators = {k1^2, (k1 - p1)^2, (k1 - p1 - p2)^2, (k1 + p4)^2}/. MomentumConservation//Expand;
NewBasis[BLFBoxP,Propagators,Internal, External, MomentumConservation, Replacements,"ExtraIntDeriv"->{{{0}, {0}, {0}, {0}}}];
AnalyzeSectors[BLFBoxP,{1, 1, 1, 1},"CutDs"->{0, 0, 0, 0},"Prescription"->{1, 1, 1, 1},"CloseSyms"->False,"ExtSyms"->True];
