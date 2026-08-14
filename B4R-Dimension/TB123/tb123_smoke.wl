(* tb123_smoke.wl — TB123 (2L3P Tri-Box) 冒烟测试 *)
(* 目标: 验证 BladeReduce 对 TB123 族可用, 提取约化系数的实际 d 极点 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

Print["=== TB123 topology ==="];
Print[Topology["TB123"]];
Print["Top: ", TopSector[Topology["TB123"]]];

fam = "TB123";
Print["=== Smoke: BladeReduce on corner + dotted targets ==="];
targets = {
  j[fam, 1, 1, 1, 1, 1, 1, 0],   (* corner *)
  j[fam, 2, 1, 1, 1, 1, 1, 0],   (* dot=1 *)
  j[fam, 1, 1, 1, 1, 1, 1, -1]   (* rank=1 ISP *)
};
t0 = AbsoluteTime[];
res = TimeConstrained[
  BladeReduce[Topology["TB123"], targets, {}],
  600, $Aborted];
Print["elapsed: ", Round[AbsoluteTime[] - t0], " s"];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res], Print["FAILED: ", res]; Quit[]];
Print["Keys: ", Keys[res]];
Print["Masters: ", res["Masters"]];
Print["Rules head: ", Head[res["Rules"]]];
Print["Rules: ", res["Rules"] // Shallow];
