(* amflow_sr212m0.wl — 无质量 SR212 (2L1P sunrise) 主积分 AMFlow 数值 *)
(* 目标: J[1,1,1,1,1](d0) 在多个 d0 (间隔 2), 由比值重建 1x1 DRR r(d) *)
Off[General::shdw];
current = DirectoryName[$InputFileName];
$AMFlowRoot = AbsoluteFileName[FileNameJoin[{current, "..", "..", "amflow"}]];
Get[FileNameJoin[{$AMFlowRoot, "AMFlow.m"}]];
SetReductionOptions["IBPReducer" -> "Blade"];

AMFlowInfo["Family"] = sr212m0f;
AMFlowInfo["Loop"] = {l1, l2};
AMFlowInfo["Leg"] = {p};
AMFlowInfo["Conservation"] = {};
AMFlowInfo["Replacement"] = {p^2 -> s};
AMFlowInfo["Propagator"] = {l1^2, (l1 + p)^2, l2^2, (l2 + p)^2, (l1 + l2 + p)^2};
AMFlowInfo["Numeric"] = {s -> 3/2};
AMFlowInfo["NThread"] = 4;

masters = {j[sr212m0f, 1, 1, 1, 1, 1]};

results = {};
Do[
  SetAMFOptions["D0" -> d0];
  sol = SolveIntegrals[masters, 30, 2];
  vals = masters /. sol;
  Print["d0 = ", d0, ": ", vals];
  AppendTo[results, {d0, vals}],
  {d0, {9/2, 7/2, 5/2, 3/2}}];
DumpSave["amflow_sr212m0.mx", results];
Print["DONE"];
