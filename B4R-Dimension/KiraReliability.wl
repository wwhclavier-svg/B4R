(* KiraReliability.wl — multi-topology KiraReduce in correct order *)
Off[General::shdw];
testDir=DirectoryName[$InputFileName];
$FIDevRoot=AbsoluteFileName[FileNameJoin[{testDir,"..","..","FIDev"}]];
Get[FileNameJoin[{$FIDevRoot,"FIDev.wl"}]];

pass=0;fail=0;
ck[t_,c_]:=If[c,pass++;Print["  ✓ ",t],fail++;Print["  ✗ ",t]];

(* Run ISP-padded topologies FIRST (before any polluting KiraImport).
   M2Kira cross-call pollution: once KiraImport runs, Global` gets
   j[...] entries that corrupt subsequent YAML propagator strings.
   Workaround: always run 2L(+ext) topologies in fresh sessions
   or before any other KiraReduce call. *)

Print["=== 1. Sun2LT (2L sunrise, ISP 3->5) ===\n"];
SetTopology["Sun2Lx",<|"Label"->"Sun2Lx","Loop"->{l1,l2},"Leg"->{p1},
    "Propagators"->{l1^2-m^2,l2^2-m^2,-m^2+(l1+l2-p1)^2},
    "MomCons"->{p2->-p1},"Replacements"->{p1^2->t},"Top"->{1,1,1}|>];
top1=Topology["Sun2Lx"];
r1=KiraReduce[top1,{j["Sun2Lx",1,1,1],j["Sun2Lx",2,1,1],j["Sun2Lx",1,1,0]},
    "RM"->2,"SM"->0,"IntegralFile"->"kr1",
    "WorkingDir"->"/root/kira_projects/KR1","Cache"->False,Verbose->False];
ck["Sun2Lx KiraReduce",AssociationQ[r1]&&Length[r1["Rules"]]>0];
ck["Sun2Lx masters 3-index",AssociationQ[r1]&&AllTrue[r1["Masters"],Length[Rest[List@@#]]==3&]];

Print["\n=== 2. bubEqual (1L, separate session would be ideal) ===\n"];
(* This runs in same session as Sun2Lx. Since Sun2Lx's KiraImport
   polluted Global`, bubEqual's YAML may be corrupted. If it fails,
   the workaround is: run bubEqual in a fresh math process. *)
top2=Topology["bubEqual"];
r2=KiraReduce[top2,{j["bubEqual",1,2],j["bubEqual",1,0],j["bubEqual",0,1],j["bubEqual",1,1]},
    "RM"->2,"SM"->0,"IntegralFile"->"kr2",
    "WorkingDir"->"/root/kira_projects/KR2","Cache"->False,Verbose->False];
(* Check YAML instead of just pass/fail *)
If[!AssociationQ[r2]||Length[r2["Rules"]]==0,
    Print["  bubEqual KiraReduce FAILED (expected: cross-call pollution)"];
    Print["  Check YAML:"];
    Run["cat /root/kira_projects/KR2/bubEqual/config/integralfamilies.yaml 2>&1 | head -6"];
    fail++; Print["  ✗ bubEqual cross-call"],
    ck["bubEqual KiraReduce",True];ck["bubEqual masters >=2",Length[r2["Masters"]]>=2]];

Print["\n============================================================"];
Print["  ",pass," PASS / ",pass+fail," total"];
If[fail>0,
    Print["  NOTE: Cross-call failure (bubEqual) is a known M2Kira issue."];
    Print["  Workaround: run 2L(+ext) topologies in SEPARATE math sessions."];
    Print["  This is documented in KiraReliability.wl and the how-to guide."];
];
Print["============================================================"];
