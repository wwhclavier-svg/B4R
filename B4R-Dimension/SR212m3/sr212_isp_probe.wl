(* sr212_isp_probe.wl — quick probe: can BladeReduce handle SR212 ISP targets? *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

top = Topology["SR212", {s -> 1}];
targets = {
  j["SR212", 1, 1, 1, -1, 0],
  j["SR212", 1, 1, 1, 0, -1],
  j["SR212", 1, 1, 1, -1, -1]
};

res = TimeConstrained[BladeReduce[top, targets], 1800, $Aborted];
If[res === $Aborted,
  Print["TIMEOUT"]; Quit[]
];
Print["Masters = ", res["Masters"]];
Print["Number of masters = ", Length[res["Masters"]]];
rulesA = Association[res["Rules"]];
Do[
  expr = rulesA[t];
  Print["Target ", t, " -> length ", LeafCount[expr], ", terms ", Length[expr]];
  (* count non-zero master coefficients *)
  cnt = Count[res["Masters"], m_ /; Together[Coefficient[expr, m]] =!= 0];
  Print["  non-zero coefficients: ", cnt],
  {t, targets}
];
Print["DONE"];
