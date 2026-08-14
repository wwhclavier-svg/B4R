(* VerifyTriClosure.wl — Tri 封口验证 (2026-08-11)
   用 ProbeKiraTri 的 Kira 约化规则, 检验 bootstrap 预言:
   (a) 系数极点 ⊆ A 极点 {0} ∪ Landau 点 {8}  (s1=8: masters 解析,
       纲领 "Landau only" 情形, 不出现在 A 中)
   (b) spurious 点 s1=0 处极点阶 ≤ K_a = 1 (d=6)
   规则从 ProbeKiraTri.log 抄录并化简 (s2=8, s3=0);
   每个 target 两个系数分别乘 master j[1,0,1] 与 j[1,1,0]。
*)

coeffs = {
  (* j[1,1,1] *)
  (2 d - 6)/((d - 4) (s1 - 8)), -(2 d - 6)/((d - 4) (s1 - 8)),
  (* j[1,1,2] *)
  (144 - 72 d + 8 d^2 + (-12 + 7 d - d^2) s1)/(4 (d - 6) (s1 - 8)^2),
  (-12 + 4 d)/((d - 6) (s1 - 8)^2),
  (* j[1,2,1] *)
  (-12 + 4 d)/((d - 6) (s1 - 8)^2),
  (-192 + 112 d - 16 d^2 + (36 - 18 d + 2 d^2) s1)/((d - 6) s1 (s1 - 8)^2),
  (* j[2,1,1] *)
  (3 - d)/(4 (s1 - 8)),
  (2 d - 6)/(s1 (s1 - 8))
};

(* 化简一致性: 与 Kira 原始分母对照 *)
Print["[check] j[1,1,1] 分母化简: ",
  Simplify[(d - 4) (s1 - 8) == -(32 - 8 d + (-4 + d) s1)]];
Print["[check] j[1,1,2] 分母1化简: ",
  Simplify[4 (d - 6) (s1 - 8)^2 == -(-1536 + 256 d + (384 - 64 d) s1 + (-24 + 4 d) s1^2)]];

(* (a) 极点并集 (只保留不含 d 的数值极点) *)
poleList[c_] := Module[{den, fl},
  den = Denominator[Together[c]];
  fl = Select[FactorList[den], !FreeQ[#[[1]], s1] &];
  Flatten[Table[
    Module[{roots = s1 /. Solve[f[[1]] == 0, s1]},
      {#, f[[2]]} & /@ Select[roots, FreeQ[#, d] &]],
    {f, fl}], 1]
];
allPoles = Union[Flatten[poleList /@ coeffs, 1]];
Print["\n[结果] 全部系数极点 (位置, 阶): ", allPoles];
Print["(a) 极点位置 ⊆ {0, 8}: ", SubsetQ[{0, 8}, Union[allPoles[[All, 1]]]]];

(* (b)(c) d=6: 只检查在 d=6 正规的系数; (d-6) 奇异的 (j[1,1,2], j[1,2,1])
   属 d-dependent masters 现象 (d=6 时这些 dotted target 不约化到 2 bubbles),
   单独列出 *)
regularQ[c_] := Module[{cc = Together[c]},
  FreeQ[Denominator[cc], d] || (Denominator[cc] /. d -> 6) =!= 0];
reg = Select[coeffs, regularQ];
skipped = Select[coeffs, !regularQ[#] &];
Print["[注] d=6 奇异 (1/(d-6)) 跳过的系数数: ", Length[skipped],
  " (d-dependent masters: 这些 target 在 d=6 不约化到 2 bubbles)"];

orders0 = Table[
  Module[{c6 = Together[c /. d -> 6], den, k},
    den = Denominator[c6];
    k = Cases[FactorList[den], {s1, m_} :> m];
    If[k === {}, 0, Max[k]]
  ], {c, reg}];
Print["(b) d=6 正规系数 s1=0 极点阶: ", orders0, ", max = ", Max[orders0],
  " ≤ K_a=1: ", Max[orders0] <= 1];

growths = Table[
  Module[{c6 = Together[c /. d -> 6]},
    Exponent[Numerator[c6], s1] - Exponent[Denominator[c6], s1]], {c, reg}];
Print["(c) d=6 正规系数 deg(num)-deg(den): ", growths, ", max = ", Max[growths],
  " ≤ d_inf=1: ", Max[growths] <= 1];
Print["[DONE]"];
