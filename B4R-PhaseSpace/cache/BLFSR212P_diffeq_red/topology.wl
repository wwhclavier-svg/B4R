If[KeyExistsQ["ParallelOptions"/.SystemOptions["ParallelOptions"],#],SetSystemOptions["ParallelOptions"->#->1]]&/@{"ParallelThreadNumber","MKLThreadNumber"};
SetDim[4 - 2*eps];
Internal = {l1, l2};
External = {p1};
MomentumConservation = {};
Replacements = {p1^2 -> s};
Propagators = {l1^2, (l1 + p1)^2, l2^2, (l2 + p1)^2, (l1 + l2 + p1)^2}/. MomentumConservation//Expand;
NewBasis[BLFSR212P,Propagators,Internal, External, MomentumConservation, Replacements,"ExtraIntDeriv"->{{{0}, {0}, {0}, {0}, {0}}}];
AnalyzeSectors[BLFSR212P,{1, 1, 1, 1, 1},"CutDs"->{0, 0, 0, 0, 0},"Prescription"->{1, 1, 1, 1, 1},"CloseSyms"->False,"ExtSyms"->True];
