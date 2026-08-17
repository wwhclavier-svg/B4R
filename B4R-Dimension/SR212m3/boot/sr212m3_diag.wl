(* SR212m3 diagnostic: isolate which target batch fails BLReduce *)
Get["/root/blade/Blade.wl"];
fam = sr212m3;
props = {l1^2 - 1, (l1 + p)^2, l2^2 - 1, (l2 + p)^2, (l1 + l2 + p)^2 - 1};
BLNthreads = 6;
BLSetReducerOptions["MaxIncrement" -> 4, "FilterLevel" -> 3];
BLSetSchemeOptions["MinimalSchemeRank" -> 2];
BLFamilyDefine[fam, d, props, {l1, l2}, {p}, {}, {p^2 -> s}, {1, 0, 1, 0, 1}, {s -> 3/2}];

midx = {{1,0,1,0,0}, {1,1,1,0,0}, {0,1,0,1,1}, {0,1,-1,1,1},
        {1,0,1,0,1}, {1,-1,1,-1,1}, {1,1,1,1,0}, {1,1,1,1,1}};
masters = BL[fam, #] & /@ midx;
propPos = {1, 3, 5};
shiftUp[idx_, a_] := MapAt[# + 1 &, idx, a];
raisingTargets = DeleteDuplicates[Flatten[
   Table[BL[fam, shiftUp[midx[[i]], a]], {i, 8}, {a, propPos}]]];
rankTargets = BL[fam, #] & /@
   {{1,-1,1,0,1}, {1,0,1,-1,1},
    {1,-2,1,0,1}, {1,0,1,-2,1}, {1,-1,1,-1,1},
    {1,-3,1,0,1}, {1,0,1,-3,1}, {1,-2,1,-1,1}, {1,-1,1,-2,1}};
dotTargets = BL[fam, #] & /@
   {{2,0,1,0,1}, {1,0,2,0,1}, {1,0,1,0,2},
    {2,0,2,0,1}, {2,0,1,0,2}, {1,0,2,0,2},
    {3,0,1,0,1}, {1,0,3,0,1}, {1,0,1,0,3}};

tryBatch[name_, ts_] := Module[{r},
   Print["[diag] batch ", name, " (", Length[ts], " targets) start ", DateString[]];
   r = BLReduce[ts];
   If[ListQ[r],
      Print["[diag] batch ", name, " OK, Failed=", Count[r, $Failed]],
      Print["[diag] batch ", name, " WHOLE-FAILED"]];
   r];

rM = tryBatch["masters", masters];
rR = tryBatch["raising", raisingTargets];
rK = tryBatch["rank", rankTargets];
rD = tryBatch["dot", dotTargets];
Print["[diag] DONE"];
