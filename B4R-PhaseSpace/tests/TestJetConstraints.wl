(* TestJetConstraints.wl — jet 消去矩阵 + 共振分类的合成测试 (2026-08-11)
   每个用例的期望结果由直接求解 dJ/ds = A·J 独立得出:

   T1: A = diag(1,0)/s        → spurious, K_a=1, dim V=1   (J = diag(s,1))
   T2: A = {{1/s,1},{0,0}}    → physical (j1 = s(C + c2 ln s), 共振 log)
   T3: A = {{1/s,1/s},{0,0}}  → spurious, K_a=1, V = span{(c11,c21)=(1,1)}
                                (J = [[s,s-1],[0,1]]; 旧逐分量界给出错误空间
                                 {(a/s, 0)}, jet 版给出正确的 {(a/s, a/s)})
   T4: A = {{0,1/s},{0,0}}    → physical (R Jordan ⟹ j1 含 ln s)
   T5: bub10 d=6 真实 A        → s=1 spurious (d=6 主积分基解析, K_a=1;
                                 target 尾隶属 V_a; Landau 奇异性经系数体现,
                                 属纲领 "Joint" 情形), s=0 physical (λ={-2,0})
   T6: A = 1/s (N=1)          → spurious, K_a=1, dim V=1

   用法: wsl bash -c "wolframscript -file TestJetConstraints.wl"
*)

$TestsDir  = DirectoryName[$InputFileName];
$FIDevFile = FileNameJoin[{$TestsDir, "..", "..", "..", "FIDev", "FIDev.wl"}];
$B4RDir    = FileNameJoin[{$TestsDir, ".."}];

Get[$FIDevFile];
Get[FileNameJoin[{$B4RDir, "src", "BootstrapPhaseSpace.wl"}]];

(* 清除 Global` 遮蔽符号 (同 TestMoreFamilies.wl) *)
Scan[
    Function[nm,
        If[Names["FIDev`*`" <> nm] =!= {} &&
           Quiet[Check[Context[Symbol[nm]], ""]] === "Global`",
            Remove["Global`" <> nm]]
    ],
    Names["Global`*"]
];

ClearAll[pass, fail, check];
pass = 0; fail = 0;
check[name_, cond_] := If[TrueQ[cond],
    pass++; Print["PASS  ", name],
    fail++; Print["FAIL  ", name]];

s = Symbol["s"];

(* ---- T1: 对角 spurious ---- *)
A1 = {{1/s, 0}, {0, 0}};
t1 = Quiet[AdmissibleTailSpace[A1, s, 0, "Kmax" -> 6]];
check["T1 spurious type", StringMatchQ[t1["Type"], "spurious" ~~ ___]];
check["T1 K_a == 1", t1["K_a"] === 1];
check["T1 dim V == 1", MatrixQ[t1["AdmissibleSpace"]] &&
    Length[t1["AdmissibleSpace"]] == 1];

(* ---- T2: 共振 log → physical ---- *)
A2 = {{1/s, 1}, {0, 0}};
t2 = Quiet[AdmissibleTailSpace[A2, s, 0, "Kmax" -> 6]];
check["T2 physical (resonant log)", t2["Type"] === "physical"];
check["T2 jet failed", Quiet[FundamentalJet[A2, s, 0, 2]] === $Failed];

(* ---- T3: 非对角 R, jet 空间 ≠ 旧逐分量界 ---- *)
A3 = {{1/s, 1/s}, {0, 0}};
(* 直接解: J = {{s, s-1},{0,1}}, 验证 *)
J3 = {{s, s - 1}, {0, 1}};
check["T3 direct solution solves DE",
    Simplify[D[J3, s] - A3 . J3] === {{0, 0}, {0, 0}}];
t3 = Quiet[AdmissibleTailSpace[A3, s, 0, "Kmax" -> 6]];
check["T3 spurious type", StringMatchQ[t3["Type"], "spurious" ~~ ___]];
check["T3 K_a == 1", t3["K_a"] === 1];
check["T3 dim V == 1", MatrixQ[t3["AdmissibleSpace"]] &&
    Length[t3["AdmissibleSpace"]] == 1];
(* V 向量 (K=2 稳定, 变量序 (c11,c12,c21,c22)): c11 == c21 ≠ 0 *)
check["T3 V has c11 == c21 (jet mixing)", Module[{v},
    MatrixQ[t3["AdmissibleSpace"]] &&
    (v = t3["AdmissibleSpace"][[1]];
     Length[v] >= 3 && v[[1]] =!= 0 && Simplify[v[[1]] == v[[3]]])
]];

(* ---- T4: Jordan R → physical ---- *)
A4 = {{0, 1/s}, {0, 0}};
t4 = Quiet[AdmissibleTailSpace[A4, s, 0, "Kmax" -> 6]];
check["T4 physical (Jordan log)", t4["Type"] === "physical"];

(* ---- T5: bub10 d=6 真实 A ----
   d=6 时主积分基 {j[1,1], j[1,2]} 在 s=1 均解析 (j[1,1] 为 s 多项式,
   j[1,2] 常数), Frobenius 递推无共振障碍 ⟹ D-module 意义下 s=1 是
   spurious, K_a=1, V = span{(-3/2, 0, 1, 0)} (变量序 (c11,c12,c21,c22))。
   注意: s=1 是族的 Landau 阈值, 高指标 target (如 j[1,3] ~ Γ(0)·(s-1)^2 log)
   的奇异性经系数体现 — 纲领 §1 "Landau + pole = Joint" 情形, 纯 D-module
   界不适用。正向检验: target j[2,2] 的 d=6 尾 (3/2, 0, -1, 0) ∈ V。 *)
A5 = {{-1/(2 s), (1 - s)/(2 s)},
      {-3/(2 (-1 + s) s), (3 - s)/(2 (-1 + s) s)}};
t5a = Quiet[AdmissibleTailSpace[A5, s, 1, "Kmax" -> 6]];
t5b = Quiet[AdmissibleTailSpace[A5, s, 0, "Kmax" -> 6]];
check["T5 bub10 d=6 s=1 spurious (masters analytic)", t5a["Type"] === "spurious"];
check["T5 K_a == 1", t5a["K_a"] === 1];
check["T5 j[2,2] d=6 tail in V_a", Module[{v},
    MatrixQ[t5a["AdmissibleSpace"]] &&
    (v = t5a["AdmissibleSpace"][[1]];
     Simplify[v[[1]]/v[[3]] == (3/2)/(-1) &&
       v[[2]] == 0 && v[[4]] == 0])
]];
check["T5 bub10 d=6 s=0 physical (λ={-2,0})", t5b["Type"] === "physical"];

(* ---- T6: N=1 spurious (常数 jet 边界情形) ---- *)
A6 = {{1/s}};
t6 = Quiet[AdmissibleTailSpace[A6, s, 0, "Kmax" -> 6]];
check["T6 N=1 spurious", StringMatchQ[t6["Type"], "spurious" ~~ ___]];
check["T6 K_a == 1", t6["K_a"] === 1];
check["T6 dim V == 1", MatrixQ[t6["AdmissibleSpace"]] &&
    Length[t6["AdmissibleSpace"]] == 1];

Print["\n==== ", pass, " passed, ", fail, " failed ===="];
If[fail > 0, Exit[1]];
