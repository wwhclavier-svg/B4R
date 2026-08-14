(* 验证 v4: Σ_a rm[i,a]*coeffM[a,j] 数值 == CM[i,j]? 行序是否一致 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
kin = {s -> 3, s2 -> 1, msq -> 1};
Get["np222_drr_raising_v4.mx"];
rm = drR["ReductionMatrix"];
coeffM = drR["CoefficientMatrix"];
sr = drR["ShiftRelations"];
epsR = {FIDev`FIDRR`Private`epsBlade -> (4 - d)/2};
pref = drR["Prefactor"] /. epsR;
Print["ReductionMatrix dims: ", Dimensions[rm], "  coeffM dims: ", Dimensions[coeffM]];
Print["Prefactor: ", ToString[pref, InputForm]];
(* 检查点: (7,3), (15,9), (36,6), (1,1) *)
Do[
  {i, j} = pt;
  recon = pref * Sum[rm[[i, a]] * coeffM[[a, j]], {a, Length[rm[[i]]]}] /. kin /. epsR;
  file = (CM /. kin)[[i, j]];
  Print["CM[", i, ",", j, "]: 文件=", N[file /. d -> 5], "  重构=", N[recon /. d -> 5]],
  {pt, {{7, 3}, {15, 9}, {36, 6}, {1, 1}, {7, 1}}}];
(* 行 7 目标 sector vs coeffM[.,3] 行 a 的目标 sector *)
Print["--- 行 7 非零 Tarasov 目标: ---"];
nz7 = Select[Range[Length[rm[[7]]]], Abs[N[rm[[7, #]] /. kin]] > 10^-12 &];
Print["  数量: ", Length[nz7], "  目标: ", ToString[drR["AllShiftedIntegrals"][[nz7[[1 ;; Min[5, Length[nz7]]]]]], InputForm]];
Print["--- coeffM[.,3] 非零行: ---"];
nz3 = Select[Range[Length[coeffM]], Abs[N[coeffM[[#, 3]] /. kin]] > 10^-12 &];
Print["  数量: ", Length[nz3], "  行: ", nz3[[1 ;; Min[8, Length[nz3]]]]];
Print["  行 46-50 coeffM[.,3]: ", N[coeffM[[46 ;; 50, 3]] /. kin]];
Print["  rm[7, 358]: ", N[rm[[7, 358]] /. kin]];
Quit[];
