$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Print["FamilyDatabase names: ", Names["*FamilyDatabase"]];
db = Evaluate[ToExpression["FIDev`FIFam`$FamilyDatabase"]];
Print["db head = ", Head[db], " length = ", Length[db]];
Print["SR212 in db? ", KeyExistsQ[db, "SR212"]];
Print["SR212-3m in db? ", KeyExistsQ[db, "SR212-3m"]];
Print["SR212-5m in db? ", KeyExistsQ[db, "SR212-5m"]];
