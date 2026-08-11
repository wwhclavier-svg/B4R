If[KeyExistsQ["ParallelOptions"/.SystemOptions["ParallelOptions"],#],SetSystemOptions["ParallelOptions"->#->1]]&/@{"ParallelThreadNumber","MKLThreadNumber"};
SetDim[4 - 2*eps];
Internal = {k1};
External = {p1};
MomentumConservation = {};
Replacements = {p1^2 -> s};
Propagators = {-1 + k1^2, (k1 - p1)^2}/. MomentumConservation//Expand;
NewBasis[BLFbub10,Propagators,Internal, External, MomentumConservation, Replacements,"ExtraIntDeriv"->{{{0}, {0}}}];
AnalyzeSectors[BLFbub10,{1, 1},"CutDs"->{0, 0},"Prescription"->{1, 1},"CloseSyms"->False,"ExtSyms"->True,"SubgraphSyms"->False];
