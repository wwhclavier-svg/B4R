(* SR212m3 sunrise — 更高 rank ISP 目标的约化 (rank 至 6, dot 至 2) *)
Get["Common.wl"];



masters = {"j"[fam,1,0,1,0,0], "j"[fam,1,1,1,0,0], "j"[fam,0,1,0,1,1], "j"[fam,0,1,-1,1,1],
  "j"[fam,1,0,1,0,1], "j"[fam,1,-1,1,-1,1], "j"[fam,1,1,1,1,0], "j"[fam,1,1,1,1,1]};

targets = {};
(* dot=0: rank 1..6, n2=-a, n4=-(r-a) *)
Do[
  Do[AppendTo[targets, "j"[fam, 1, -a, 1, -(r-a), 1]], {a, 0, r}],
  {r, 1, 6}];
(* dot=1: rank 1..4, dot 在 n1 / n3 / n5 *)
Do[
  Do[AppendTo[targets, "j"[fam, 2, -a, 1, -(r-a), 1]], {a, 0, r}];
  Do[AppendTo[targets, "j"[fam, 1, -a, 2, -(r-a), 1]], {a, 0, r}];
  Do[AppendTo[targets, "j"[fam, 1, -a, 1, -(r-a), 2]], {a, 0, r}],
  {r, 1, 4}];
(* dot=2: rank 1..3, 六种 dot 位置 *)
Do[
  Do[AppendTo[targets, "j"[fam, 3, -a, 1, -(r-a), 1]], {a, 0, r}];
  Do[AppendTo[targets, "j"[fam, 1, -a, 3, -(r-a), 1]], {a, 0, r}];
  Do[AppendTo[targets, "j"[fam, 1, -a, 1, -(r-a), 3]], {a, 0, r}];
  Do[AppendTo[targets, "j"[fam, 2, -a, 2, -(r-a), 1]], {a, 0, r}];
  Do[AppendTo[targets, "j"[fam, 2, -a, 1, -(r-a), 2]], {a, 0, r}];
  Do[AppendTo[targets, "j"[fam, 1, -a, 2, -(r-a), 2]], {a, 0, r}],
  {r, 1, 3}];
targets = DeleteDuplicates[targets];
Print["Targets: ", Length[targets]];


res = TimeConstrained[
  BladeReduce[Topology["SR212m3", numericRules], targets, masters, "Numeric" -> numericRules],
  7200, $Aborted];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res] || !KeyExistsQ[res,"Rules"], Print["Failed: ", res]; Quit[]];
rulesA = Association[res["Rules"]];
effM = res["Masters"];
Print["Effective masters: ", Length[effM]];
DumpSave["sr212_3m_highrank.mx", {rulesA, masters, targets, effM}];
Print["Saved sr212_3m_highrank.mx"];
Print["DONE"];
