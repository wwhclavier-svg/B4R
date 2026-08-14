(* r0_span.wl — d0=4 处 r0 (常数项残量) 的张成维 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["../TB123/tb123_poles2.mx"];
Get["../TB123/tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
rulesF[nu_] := First[Select[rules, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lcoef[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], ord]], {i, 22}] /. {s -> 3, s1 -> 2, s2 -> 4};
targets = {{1,1,1,1,1,1,0}, {2,1,1,1,1,1,0}, {1,2,1,1,1,1,0}, {1,1,2,1,1,1,0},
           {1,1,1,2,1,1,0}, {1,1,1,1,2,1,0}, {1,1,1,1,1,2,0}, {2,2,1,1,1,1,0},
           {2,1,2,1,1,1,0}, {1,1,1,1,2,2,0}, {1,1,1,1,1,1,-1}, {1,1,1,1,1,1,-2},
           {2,1,1,1,1,1,-1}, {1,1,1,1,1,2,-1}, {2,2,1,1,1,1,-1}};
r1s = Select[Table[lcoef[targets[[k]], 4, -1], {k, 15}], ! AllTrue[#, # === 0 &] &];
r2s = Select[Table[lcoef[targets[[k]], 4, -2], {k, 15}], ! AllTrue[#, # === 0 &] &];
r0s = Select[Table[lcoef[targets[[k]], 4, 0], {k, 15}], ! AllTrue[#, # === 0 &] &];
Print["d0=4: dim span(r2) = ", MatrixRank[N[r2s]]];
Print["d0=4: dim span(r1) = ", MatrixRank[N[r1s]]];
Print["d0=4: dim span(r0) = ", MatrixRank[N[r0s]]];
Print["span(r2) subset span(r1)? 联合维 = ", MatrixRank[Join[N[r2s], N[r1s]]]];
Print["span(r1) subset span(r0)? 联合维 = ", MatrixRank[Join[N[r1s], N[r0s]]]];
Print["全阶联合 (r2,r1,r0) 张成维 = ", MatrixRank[Join[N[r2s], N[r1s], N[r0s]]]];
