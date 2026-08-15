(* sr212m0_rk4.wl — d0=4 (R 元素极点) 的 R_k 左零空间 vs 各 d0 留数方向 *)
Get["Common.wl"];
fam = "SR212m0";
Get["sr212m0_drr_raising.mx"];
CMd = CM /. normD;
Get["sr212m0_rules.mx"];
ruleAssoc = Association[rulesA];
n = Length[masters];
cvOf[k_] := Table[Coefficient[ruleAssoc[k], m] /. normD, {m, masters}];

Print["================================================================"];
Print["[1] R 在 d=4 的 R_k 分解 (R = Res/(d-4) + R0 + R1(d-4) + ...)"];
Print["================================================================"];
sc[f_, k_] := If[f === 0, 0, SeriesCoefficient[Series[f, {d, 4, 2}], k]];
Rm1 = Table[sc[CMd[[i, j]], -1], {i, n}, {j, n}];
R0 = Table[sc[CMd[[i, j]], 0], {i, n}, {j, n}];
R1 = Table[sc[CMd[[i, j]], 1], {i, n}, {j, n}];
Print["Res[R,4] = R_{-1} = ", Rm1 // Factor];
Print["rank R_{-1}: ", MatrixRank[Rm1],
  "  nullity(R_{-1}): ", Length[NullSpace[Rm1]],
  "  nullity(R_{-1}^T): ", Length[NullSpace[Transpose[Rm1]]]];
Print["R_0 = ", R0 // Factor];
Print["rank R_0: ", MatrixRank[R0], "  nullity(R_0^T): ",
  Length[NullSpace[Transpose[R0]]]];
Print["rank R_1: ", MatrixRank[R1], "  nullity(R_1^T): ",
  Length[NullSpace[Transpose[R1]]]];
Print["ker R_{-1}^T (左零空间): ", NullSpace[Transpose[Rm1]] // Factor];
Print["ker R_{-1}   (右零空间): ", NullSpace[Rm1] // Factor];

Print["\n================================================================"];
Print["[2] 各 d0 极点留数方向 (dot 塔 + rank) 及两两夹角"];
Print["================================================================"];
poleTab2[c_] := Module[{fl, out = {}, fac, rt},
  fl = FactorList[Denominator[Together[c]]];
  Do[fac = fl[[i, 1]];
    If[! FreeQ[fac, d],
      rt = d /. Quiet[Solve[fac == 0, d]];
      Do[If[NumericQ[r], AppendTo[out, {r, fl[[i, 2]]}]], {r, rt}]],
    {i, Length[fl]}];
  out];
mergePoles2[ps_] := Association[Rule @@@ Sort[
  {#[[1, 1]], Max[#[[All, 2]]]} & /@ GatherBy[ps, First]]];
tgtP = Association[Table[k -> mergePoles2[Flatten[poleTab2 /@ cvOf[k], 1]],
  {k, Keys[ruleAssoc]}]];
resVec[k_, d0_] := Limit[(d - d0)^tgtP[k][d0] cvOf[k], d -> d0];
rep[k_, d0_] := resVec[k, d0];
(* 每个 d0 取一个代表目标 *)
reps = {};
Do[ks0 = Select[Keys[ruleAssoc], KeyExistsQ[tgtP[#], d0] &];
  v0 = rep[First[ks0], d0];
  AppendTo[reps, d0 -> v0];
  Print["d0=", d0, "  代表目标 ", Rest[List @@ First[ks0]],
    "  留数方向: ", v0 // Factor],
  {d0, {4, 6, 8, 10, 12}}];
cos12[v_, w_] := Together[(v . w)^2/((v . v) (w . w))];
Print["两两 |cos|^2:"];
Do[Print["  ", reps[[i, 1]], " vs ", reps[[j, 1]], ": ",
    cos12[reps[[i, 2]], reps[[j, 2]]] // Factor],
  {i, Length[reps]}, {j, i + 1, Length[reps]}];

Print["\n================================================================"];
Print["[3] 留数方向 vs ker R_{-1}^T (d=4 左零空间)"];
Print["================================================================"];
kerL = NullSpace[Transpose[Rm1]];
Do[v = reps[[i, 2]];
  proj = If[Length[kerL] > 0,
    Table[Together[(v . b)^2/((v . v) (b . b))], {b, kerL}], "-"];
  inKer = Together[Transpose[Rm1] . v] === ConstantArray[0, n];
  Print["d0=", reps[[i, 1]], "  方向 ", v // Factor,
    "  ∈ ker R_{-1}^T? ", inKer, "  |cos|^2 with ker: ", proj],
  {i, Length[reps]}];
(* 与坐标基/双泡泡方向的夹角 *)
Print["e1=(sunset) / e2=(双泡泡) 对照:"];
Do[Print["  d0=", reps[[i, 1]], "  |cos(e1)|^2=",
    cos12[reps[[i, 2]], {1, 0}] // Factor, "  |cos(e2)|^2=",
    cos12[reps[[i, 2]], {0, 1}] // Factor],
  {i, Length[reps]}];

Print["\n结束"];
