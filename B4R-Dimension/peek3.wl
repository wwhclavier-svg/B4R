Off[General::shdw];
Get["sr212_3m_amflow_cancel.mx"];
Print["Head: ", Head[results]];
If[AssociationQ[results], Print["keys: ", Keys[results]]];
If[ListQ[results], Print["length: ", Length[results], "  first: ", Short[results[[1]], 3]]];
