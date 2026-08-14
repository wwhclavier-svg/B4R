(* box_rules2.wl — 补充: DRR 的 43 个 Tarasov 移位目标 (含零指标) 的约化规则 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
kin = {m1 -> 1, m2 -> 2, m3 -> 3, m4 -> 4, M1 -> 1, M2 -> 2, M3 -> 3, M4 -> 4, s -> 5, t -> 6};
top = Topology["BOX", kin];
Get["box_drr_close.mx"];
shifted = DeleteDuplicates[drR["AllShiftedIntegrals"]];
Print["DRR 移位目标: ", Length[shifted]];
res = TimeConstrained[BladeReduce[top, shifted, "Numeric" -> kin], 1800, $Aborted];
If[res === $Aborted || !AssociationQ[res], Print["FAIL"]; Quit[]];
rl = Association[res["Rules"]];
rulesB = Association[];
Do[If[KeyExistsQ[rl, t], rulesB[t] = rl[t]], {t, shifted}];
Print["有效规则: ", Length[rulesB]];
mastersB = If[AssociationQ[res] && KeyExistsQ[res, "Masters"], res["Masters"], {}];
DumpSave["box_rules_drr.mx", {rulesB, mastersB}];
Print["Saved box_rules_drr.mx"];
Print["DONE"];
