(* sr212_sunrise_isp_probe.wl — probe SR212 sunrise-subsector ISP targets *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

top = Topology["SR212", {s -> 1}];
(* sunrise subsector: props {1,3,5}; ISPs relative to it: positions 2,4 *)
targets = {
  j["SR212", 1, -1, 1, 0, 1],
  j["SR212", 1, 0, 1, -1, 1],
  j["SR212", 1, -1, 1, -1, 1],
  j["SR212", 2, -1, 1, 0, 1],
  j["SR212", 1, -2, 1, 0, 1]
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
  cnt = Count[res["Masters"], m_ /; Together[Coefficient[expr, m]] =!= 0];
  Print["  non-zero coefficients: ", cnt],
  {t, targets}
];
Print["DONE"];
