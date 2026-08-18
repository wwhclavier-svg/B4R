(* ProbeKiraSR212.wl — Kira 独立确认 SR212 (2-loop 无质量 sunrise) masters
   2026-08-11, P2。Blade 给出 2 masters 且 top corner 可约化, 需独立确认。 *)
Get["/mnt/h/work/Projects/FIDev/FIDev.wl"];
RegisterAllFamilies[];
top = Topology["SR212", {}];
fam = FindTopologyName[top];
Print["fam name: ", fam];
If[fam === None,
    SetTopology["SR212Num", top[[1]]]; top = Topology["SR212Num"]; fam = "SR212Num"];

targets = {"j"[fam, 1, 1, 1, 1, 1], "j"[fam, 2, 1, 1, 1, 1], "j"[fam, 1, 1, 1, 1, 2],
    "j"[fam, 0, 1, 1, 1, 1], "j"[fam, 1, 0, 1, 1, 1], "j"[fam, 1, 1, 0, 1, 1],
    "j"[fam, 1, 1, 1, 0, 1], "j"[fam, 1, 1, 1, 1, 0]};
res = KiraReduce[top, targets, "RMax" -> 5, "SMax" -> 2, "IntegralFile" -> "probe_sr212c",
    Verbose -> True, "Cache" -> False];
Print["=== KiraReduce result ==="];
If[AssociationQ[res],
  Print["masters: ", res["Masters"]];
  Print["n masters: ", Length[res["Masters"]]];
  Print["rules: ", res["Rules"]];
,
  Print["FAILED: ", res]];
Print["[probe] DONE"];
