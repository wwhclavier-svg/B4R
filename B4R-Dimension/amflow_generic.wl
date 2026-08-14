(* amflow_generic.wl — AMFlow 主积分在 generic d0 = 9/2, 5/2 的 ε 展开 *)
Off[General::shdw];
current = DirectoryName[$InputFileName];
$AMFlowRoot = AbsoluteFileName[FileNameJoin[{current, "..", "..", "amflow"}]];
Get[FileNameJoin[{$AMFlowRoot, "AMFlow.m"}]];
SetReductionOptions["IBPReducer" -> "Blade"];

AMFlowInfo["Family"] = sr212m3g;
AMFlowInfo["Loop"] = {l1, l2};
AMFlowInfo["Leg"] = {p};
AMFlowInfo["Conservation"] = {};
AMFlowInfo["Replacement"] = {p^2 -> s};
AMFlowInfo["Propagator"] = {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq};
AMFlowInfo["Numeric"] = {msq -> 1, s -> 3/2};
AMFlowInfo["NThread"] = 4;

masters = {j[sr212m3g,1,0,1,0,0], j[sr212m3g,1,0,1,0,1], j[sr212m3g,1,-1,1,-1,1]};

results = {};
Do[
  SetAMFOptions["D0" -> d0];
  sol = SolveIntegrals[masters, 30, 2];
  vals = masters /. sol;
  Print["d0 = ", d0, ": ", vals];
  AppendTo[results, {d0, vals}],
  {d0, {9/2, 5/2}}];
DumpSave["sr212_3m_amflow_generic.mx", results];
Print["DONE"];
