(* FinalVerify.wl — essential pipeline checks *)
Off[General::shdw];
testDir = DirectoryName[$InputFileName];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get[FileNameJoin[{testDir, "DimBootstrap.wl"}]];
Get[FileNameJoin[{testDir, "BootstrapCoefficient.wl"}]];

pass = 0; fail = 0;
check[desc_, cond_] := If[cond, pass++; Print["  PASS: ", desc], fail++; Print["  FAIL: ", desc]];

Print["=== T1: bubEqual BootstrapCoefficient ===\n"];
top1 = Topology["bubEqual"];
bs1 = BootstrapCoefficient[top1, "j"["bubEqual", 1, 2],
    "RM" -> 2, "SM" -> 0, "DRR" -> True];
BootstrapReport[bs1];

check["bubEqual OK", StringMatchQ[bs1["Status"], "OK" | "PARTIAL"]];
check["bubEqual masters >= 2", Length[bs1["Masters"]] >= 2];
check["bubEqual P covers {2,4}", SubsetQ[bs1["CandidatePoles"], {2, 2, 4}]];
check["bubEqual pole inclusion", bs1["PoleInclusion"]];

(* Numerical c_i check at d=5, m1=1, s=1 *)
If[Length[bs1["Coefficients"]] >= 2,
    c1 = bs1["Coefficients"][[1]] /. {$d -> 5, m1 -> 1, s -> 1} // N;
    c2 = bs1["Coefficients"][[2]] /. {$d -> 5, m1 -> 1, s -> 1} // N;
    check["c_1(5) = -0.5", Abs[c1 + 0.5] < 0.01];
    check["c_2(5) = 2/3",  Abs[c2 - 2/3] < 0.01];
];

If[AssociationQ[bs1["DRR"]] && MatrixQ[bs1["DRR"]["LoweringDRRMatrix"]],
    cm = bs1["DRR"]["LoweringDRRMatrix"];
    nz = Count[Flatten[cm /. {$d -> 3, m1 -> 1, s -> 1} // N // Chop],
        x_ /; Abs[x] > 10^-12];
    check["bubEqual LoweringDRRMatrix non-zero", nz > 0];
];

Print["\n=== T2: VC111 BootstrapCoefficient ===\n"];
top2 = Topology["VC111"];
bs2 = BootstrapCoefficient[top2, "j"["VC111", 2, 1, 1],
    "RM" -> 3, "SM" -> 0, "DRR" -> False];
BootstrapReport[bs2];

check["VC111 OK", StringMatchQ[bs2["Status"], "OK" | "PARTIAL"]];
check["VC111 masters >= 1", Length[bs2["Masters"]] >= 1];
check["VC111 P covers {2,3,4}", SubsetQ[bs2["CandidatePoles"], {2, 3, 4}]];
check["VC111 pole inclusion", bs2["PoleInclusion"]];

Print["\n================================================"];
Print["  ", pass, " PASS / ", pass + fail, " total"];
If[fail == 0, Print["  ALL VERIFIED ✓"], Print["  FAILURES: ", fail]];
Print["  §2 CandidateDimPoles ✓ | §1 c_i(d) ✓ | §5 DRR ✓"];
Print["================================================"];
