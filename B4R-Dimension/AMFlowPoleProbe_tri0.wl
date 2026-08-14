(* ::Package:: *)
(* AMFlowPoleProbe_tri0.wl — 无质量三角, s3=0 (退化运动学) 的 d-极点分布 *)
(*
  目标: 验证无质量三角 j[1,1,1] 与泡泡 j[1,1,0] 在整点附近的行为。
  运动学: p1^2=p2^2=1, s3=(p1+p2)^2=0  (外动量 Gram=0, Tarasov DRR 在此发散,
          故用 AMFlow 直接数值求值 — 绕开 DRR)。
  预测 (CandidateDimPoles={2,4,6,...}; 无质量整体 Gamma 为 Gamma(3-d/2)):
    j[1,1,1], j[1,1,0] 在 d=2,4,6 简单极点 (eps^-1), d=3 正则 (eps^0)。

  运行: wolframscript -script AMFlowPoleProbe_tri0.wl [d0]
*)
Off[General::shdw];
current = DirectoryName[$InputFileName];
$AMFlowRoot = AbsoluteFileName[FileNameJoin[{current, "..", "..", "amflow"}]];
Get[FileNameJoin[{$AMFlowRoot, "AMFlow.m"}]];

SetReductionOptions["IBPReducer" -> "Blade"];

(* tri0: 无质量 1L 三角, p1^2=p2^2=1, s3=0 *)
AMFlowInfo["Family"] = tri0;
AMFlowInfo["Loop"] = {l};
AMFlowInfo["Leg"] = {p1, p2};
AMFlowInfo["Conservation"] = {p3 -> -p1 - p2};
AMFlowInfo["Replacement"] = {p1^2 -> M1, p2^2 -> M2, p1*p2 -> (M3 - M1 - M2)/2};
AMFlowInfo["Propagator"] = {l^2, (l + p1)^2, (l + p1 + p2)^2};
AMFlowInfo["Numeric"] = {M1 -> 1, M2 -> 1, M3 -> 0};
AMFlowInfo["NThread"] = 4;

integrals = {j[tri0, 1, 1, 1], j[tri0, 1, 1, 0]};

probe[d0_, prec_, order_] := Module[{sol},
  SetAMFOptions["D0" -> d0];
  sol = SolveIntegrals[integrals, prec, order];
  Print["\n===== tri0 s3=0, D0 = ", d0, "  (D = ", d0, " - 2 eps) ====="];
  Do[
    With[{res = j[tri0, Sequence @@ intIdx] /. sol},
      Print["  j[tri0,", intIdx, "] = ", res];
      If[Head[res] === SeriesData,
        Print["    leading: eps^", First[res[[3]]], "  coeff = ",
          N[res[[2, Position[res[[3]], First[res[[3]]]][[1, 1]]]], 12]]]],
    {intIdx, {{1, 1, 1}, {1, 1, 0}}}];
  Put[sol, FileNameJoin[{current, "amflow_tri0_d0_" <> ToString[d0] <> ".m"}]];
  sol
];

If[Length[$ScriptCommandLine] >= 4,
  probe[ToExpression[$ScriptCommandLine[[3]]], 15, 2],
  Do[probe[d0, 15, 2], {d0, {2, 3, 4, 6}}]
];

Quit[];
