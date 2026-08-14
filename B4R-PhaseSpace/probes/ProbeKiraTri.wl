(* ProbeKiraTri.wl — Kira 确认 Tri 族 masters 数 (2026-08-11) *)
Get["/home/ykm/work-knowledge/Projects/FIDev/FIDev.wl"];
RegisterAllFamilies[];
top = Topology["Tri", {msq -> 0, s2 -> 8, s3 -> 0}];
fam = FindTopologyName[top];
Print["fam name: ", fam];
If[fam === None,
    SetTopology["TriNum", top[[1]]]; top = Topology["TriNum"]; fam = "TriNum"];
targets = {j[fam, 1, 1, 1], j[fam, 1, 1, 2], j[fam, 1, 2, 1], j[fam, 2, 1, 1]};
res = KiraReduce[top, targets, "RM" -> 4, "SM" -> 1, "IntegralFile" -> "probe_tri",
    Verbose -> True, "Cache" -> False];
Print["=== KiraReduce result ==="];
If[AssociationQ[res],
  Print["masters: ", res["Masters"]];
  Print["rules: ", res["Rules"]];
,
  Print["FAILED: ", res]];
Print["[probe] DONE"];
