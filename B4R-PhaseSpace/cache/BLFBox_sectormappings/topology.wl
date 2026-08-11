If[KeyExistsQ["ParallelOptions"/.SystemOptions["ParallelOptions"],#],SetSystemOptions["ParallelOptions"->#->1]]&/@{"ParallelThreadNumber","MKLThreadNumber"};
SetDim[4 - 2*eps];
Internal = {k1};
External = {p1, p2, p3};
MomentumConservation = {};
Replacements = {}[[1]];
Propagators = {k1^2, (k1 - p1)^2, (k1 - p1 - p2)^2, (k1 - p1 - p2 - p3)^2}/. MomentumConservation//Expand;
NewBasis[BLFBox,Propagators,Internal, External, MomentumConservation, Replacements,"ExtraIntDeriv"->{{{0}, {0}, {0}, {0}}}];
AnalyzeSectors[BLFBox,{1, 1, 1, 1},"CutDs"->{0, 0, 0, 0},"Prescription"->{1, 1, 1, 1},"CloseSyms"->False,"ExtSyms"->True,"SubgraphSyms"->False];
