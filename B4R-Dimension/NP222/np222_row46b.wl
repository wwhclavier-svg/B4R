(* 检查 coeffM 行 a 的非零列 sector vs 目标 a sector — 用 epsBlade 替换 *)
Get["Common.wl"];

epsR = {FIDev`FIDRR`Private`epsBlade -> (4 - d)/2};
Get["np222_drr_raising_v4.mx"];

coeffM = drR["CoefficientMatrix"];
Do[
  tgt = drR["AllShiftedIntegrals"][[a]];
  secT = sectorOf[Rest[List @@ tgt]];
  nzcols = Select[Range[64], Abs[N[coeffM[[a, #]] /. kin /. epsR /. d -> 5]] > 10^-12 &];
  bad = Select[nzcols, !SubsetQ[secT, sectorOf[Rest[List @@ effM[[#]]]]] &];
  Print["目标 ", a, " ", ToString[tgt, InputForm], " sec ", secT,
    "  非零列 ", Length[nzcols], "  违规列 ", bad],
  {a, {46, 47, 48, 358}}];
Quit[];
