If[KeyExistsQ["ParallelOptions"/.SystemOptions["ParallelOptions"],#],SetSystemOptions["ParallelOptions"->#->1]]&/@{"ParallelThreadNumber","MKLThreadNumber"};
SetDim[4 - 2*eps];
Internal = {l1, l2};
External = {p};
MomentumConservation = {};
Replacements = {p^2 -> s};
Propagators = {l1^2, (l1 + p)^2, l2^2, (l2 + p)^2, (l1 + l2 + p)^2}/. MomentumConservation//Expand;
NewBasis[BLFSR212,Propagators,Internal, External, MomentumConservation, Replacements,"ExtraIntDeriv"->{{{0}, {0}, {0}, {0}, {0}}}];
AnalyzeSectors[BLFSR212,{1, 1, 1, 1, 1},"CutDs"->{0, 0, 0, 0, 0},"Prescription"->{1, 1, 1, 1, 1},"CloseSyms"->False,"ExtSyms"->True,"SubgraphSyms"->False];
