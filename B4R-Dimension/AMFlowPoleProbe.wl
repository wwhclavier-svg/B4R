(* ::Package:: *)
(* AMFlowPoleProbe.wl — 用 AMFlow 在整点附近验证 VC111 主积分的极点分布 *)
(*
  目标: 对 d0 in {-2,-1,0,1,2,3,4,5,6}, 用 AMFlow 求
        M(d0 - 2 eps) 的 eps-展开 (M = sunset j[1,1,1] 与 product j[1,1,0]),
        读取主导 eps 幂次, 与极点分布预测对比:
          - sunset  j[1,1,1]: 子图/整体 Gamma 极点 -> 简单极点 at d=2 (单传播子子图),
            d=3 (整体 Gamma(3-d)), d=4 (双传播子子图 + Gamma), d=5,6,... (Gamma 序列);
            d=0,1,-1,-2 正则 (递推奇点 d=0,1 不是主积分奇点)。
          - product j[1,1,0] = T(m1)*T(m2) ~ Gamma(1-d/2)^2: 简单极点 at d=2,4,6,...,
            正则 at d=3,5 与 d<=1。
  留数对比 (等质量 m=1, 文档 HANDOVER 值): sunset d=2: -3.627, d=3: 3*Pi, d=4: -3/2。

  运行: wolframscript -script AMFlowPoleProbe.wl
  依赖: AMFlow.m (Projects/amflow), Blade (ibp_interface 已配置)
*)
Off[General::shdw];
current = DirectoryName[$InputFileName];
$AMFlowRoot = AbsoluteFileName[FileNameJoin[{current, "..", "..", "amflow"}]];
Get[FileNameJoin[{$AMFlowRoot, "AMFlow.m"}]];

SetReductionOptions["IBPReducer" -> "Blade"];

(* VC111: 2L 真空。质量模式: "equal" -> 全 1; 默认不等质量 m=1,2,3
   (等质量下 3 个 product masters 简并, AMFlow 辅助族退化给出 0) *)
massMode = If[Length[$ScriptCommandLine] >= 3 && ToLowerCase[$ScriptCommandLine[[2]]] === "equal",
  {l1^2 - 1, l2^2 - 1, (l1 + l2)^2 - 1},
  {l1^2 - 1, l2^2 - 4, (l1 + l2)^2 - 9}];
Print["[mass mode] ", massMode];
AMFlowInfo["Family"] = vc111;
AMFlowInfo["Loop"] = {l1, l2};
AMFlowInfo["Leg"] = {};
AMFlowInfo["Conservation"] = {};
AMFlowInfo["Replacement"] = {};
AMFlowInfo["Propagator"] = massMode;
AMFlowInfo["Numeric"] = {};
AMFlowInfo["NThread"] = 4;

integrals = {j[vc111, 1, 1, 1], j[vc111, 1, 1, 0]};

(* 单个 d0 的求值 *)
probe[d0_, prec_, order_] := Module[{sol, res, leadPow, leadCoeff},
  SetAMFOptions["D0" -> d0];
  sol = SolveIntegrals[integrals, prec, order];
  Print["\n===== D0 = ", d0, "  (D = ", d0, " - 2 eps) ====="];
  Do[
    res = j[vc111, Sequence @@ intIdx] /. sol;
    Print["  j[vc111,", intIdx, "] = ", res];
    If[Head[res] === SeriesData,
      (* SeriesData: 1=x, 2=x0, 3=coeffs, 4=nmin, 5=nmax, 6=den *)
      leadPow = res[[4]]/res[[6]];
      leadCoeff = res[[3, 1]];
      Print["    leading: eps^", leadPow, "  coeff = ", N[leadCoeff, 12]],
      Print["    (not a series; result as given)"]],
    {intIdx, {{1, 1, 1}, {1, 1, 0}}}];
  Put[sol, FileNameJoin[{current, "amflow_d0_" <> ToString[d0] <> ".m"}]];
  sol
];

If[Length[$ScriptCommandLine] >= 3 && ToLowerCase[$ScriptCommandLine[[2]]] === "equal",
  (* equal-mass 单点: 第三个参数为 D0 *)
  probe[ToExpression[$ScriptCommandLine[[3]]], 15, 2],
  If[Length[$ScriptCommandLine] >= 3,
    (* 不等质量单点: 第二个参数为 D0 *)
    probe[ToExpression[$ScriptCommandLine[[2]]], 15, 2],
    (* 默认: 不等质量, 半整数扫点 -2 .. 6, Δ=1/2 *)
    Do[probe[d0, 15, 2], {d0, {-2, -3/2, -1, -1/2, 0, 1/2, 1, 3/2, 2, 5/2, 3, 7/2, 4, 9/2, 5, 11/2, 6}}]
  ]
];

Quit[];
