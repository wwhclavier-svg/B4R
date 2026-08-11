If[KeyExistsQ["ParallelOptions"/.SystemOptions["ParallelOptions"],#],SetSystemOptions["ParallelOptions"->#->1]]&/@{"ParallelThreadNumber","MKLThreadNumber"};
SetDim[4 - 2*eps];
Internal = {l};
External = {p1};
MomentumConservation = {p2 -> -p1};
Replacements = {p1^2 -> s};
Propagators = {-1 + l^2, (l + p1)^2}/. MomentumConservation//Expand;
NewBasis[BLFbub1,Propagators,Internal, External, MomentumConservation, Replacements,"ExtraIntDeriv"->{{{0}, {0}}}];
AnalyzeSectors[BLFbub1,{1, 1},"CutDs"->{0, 0},"Prescription"->{1, 1},"CloseSyms"->False,"ExtSyms"->True,"SubgraphSyms"->False];
