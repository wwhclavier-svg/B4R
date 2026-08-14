(* tb123_frac_final2.wl — 补算: r0 张成/嵌套 + 2/3 处 + -2/3 吸收 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_poles2.mx"];
origRules = rules;
Get["tb123_fracspan_rules.mx"];
allRules = DeleteDuplicates[Join[origRules, allRules]];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
CMd = CM /. normD;
rulesF[nu_] := First[Select[allRules, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lc[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  TimeConstrained[SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], ord], 60, 0]],
  {i, 22}] /. kinNum;

nus43 = {{1,1,1,1,1,1,-5}, {1,1,1,1,1,1,-6}, {1,1,1,1,1,1,-7}, {1,1,1,1,1,1,-8}, {2,1,1,1,1,1,-6}};
Print["[1] d0=4/3: r1 张成(复核) 与 r0、嵌套"];
r1s = Table[lc[nu, 4/3, -1], {nu, nus43}];
r1s = Select[r1s, ! AllTrue[#, # === 0 &] &];
Print["span(r1) = ", MatrixRank[N[r1s]]];
r0s = Table[lc[nu, 4/3, 0], {nu, nus43}];
Print["r0 非零数 = ", Count[r0s, _?(! AllTrue[#, # === 0 &] &)],
      "  张成维 = ", MatrixRank[N[Select[r0s, ! AllTrue[#, # === 0 &] &]]]];
Print["联合 span(r1∪r0) = ", MatrixRank[Join[N[r1s], N[Select[r0s, ! AllTrue[#, # === 0 &] &]]]], "  /6"];
Print["嵌套 r1 ⊆ r0? ", MatrixRank[Join[N[r1s], N[Select[r0s, ! AllTrue[#, # === 0 &] &]]]] === MatrixRank[N[Select[r0s, ! AllTrue[#, # === 0 &] &]]]];
coss = Flatten[Table[If[i < j, Abs[N[r1s[[i]]].N[r1s[[j]]]]/(Norm[N[r1s[[i]]]] Norm[N[r1s[[j]]]]), Nothing], {i, Length[r1s]}, {j, Length[r1s]}]];
Print["r1 两两 |cos| 范围: ", Min[coss], " .. ", Max[coss]];

Print["[2] d0=2/3: 携带者 rank6,7,8"];
nus23 = {{1,1,1,1,1,1,-6}, {1,1,1,1,1,1,-7}, {1,1,1,1,1,1,-8}};
r1s2 = Select[Table[lc[nu, 2/3, -1], {nu, nus23}], ! AllTrue[#, # === 0 &] &];
Print["span(r1) = ", MatrixRank[N[r1s2]], "  /6  (", Length[r1s2], " 个残量)"];
coss2 = Flatten[Table[If[i < j, Abs[N[r1s2[[i]]].N[r1s2[[j]]]]/(Norm[N[r1s2[[i]]]] Norm[N[r1s2[[j]]]]), Nothing], {i, Length[r1s2]}, {j, Length[r1s2]}]];
If[Length[coss2] > 0, Print["r1 两两 |cos| 范围: ", Min[coss2], " .. ", Max[coss2]]];
r0s2 = Table[lc[nu, 2/3, 0], {nu, nus23}];
r0nz2 = Select[r0s2, ! AllTrue[#, # === 0 &] &];
Print["span(r0) = ", MatrixRank[N[r0nz2]], "  联合 = ", MatrixRank[Join[N[r1s2], N[r0nz2]]], "  /6"];

Print["[3] rank8@-2/3 (sp=4/3 非 S 点): 吸收?"];
p23m = lc[{1,1,1,1,1,1,-8}, -2/3, -1];
M43 = CMd /. d -> 4/3 /. kinNum;
Print["|R(4/3)^T p| = ", Norm[N[Transpose[M43] . p23m]],
      "  R(4/3) 可逆: ", Det[M43] =!= 0,
      "  ⟹ ", If[Norm[N[Transpose[M43] . p23m]] > 10^-6, "不吸收 → 传播", "吸收"]];
Print["结束"];
