(* ProbeKiraBox.wl — Kira 判定无质量 Box 族 masters (2026-08-11, P2)
   FIDev 手装后端上界 11; 扇区间对称后预期 ~6。
   运动学数值点: FIDev Box "Numeric" {s->3, t->2, u->-5}。
*)
Get["/mnt/h/work/Projects/FIDev/FIDev.wl"];
RegisterAllFamilies[];
top = Topology["Box", {msq -> 0}];
fam = FindTopologyName[top];
Print["fam name: ", fam];
If[fam === None,
    SetTopology["BoxNum", top[[1]]]; top = Topology["BoxNum"]; fam = "BoxNum"];

targets = {"j"[fam, 1, 1, 1, 1], "j"[fam, 2, 1, 1, 1], "j"[fam, 1, 1, 1, 2],
    "j"[fam, 0, 1, 1, 1], "j"[fam, 1, 0, 1, 1], "j"[fam, 1, 1, 0, 1], "j"[fam, 1, 1, 1, 0],
    "j"[fam, 1, 0, 1, 0], "j"[fam, 0, 1, 0, 1]};
res = KiraReduce[top, targets, "RM" -> 4, "SM" -> 1, "IntegralFile" -> "probe_box",
    Verbose -> True, "Cache" -> False];
Print["=== KiraReduce result ==="];
If[AssociationQ[res],
  Print["masters: ", res["Masters"]];
  Print["n masters: ", Length[res["Masters"]]];
  Print["rules: ", res["Rules"]];
,
  Print["FAILED: ", res]];
Print["[probe] DONE"];
