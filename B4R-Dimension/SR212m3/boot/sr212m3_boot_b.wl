(* SR212m3 Phase B: lowering DRR validation via Baikov polynomial
   - compute P(z) = det Gram(l1,l2,p) in z_a = D_a
   - apply lowering shifts to masters M1 and M8, reduce with Blade
   - compare with closure L(d) = R(d+2)^{-1} row-wise (fix overall normalization)
   Run AFTER sr212m3_boot_a.wl (needs out/Rmat.m, out/blmasters.m) *)

Get["/root/blade/Blade.wl"];
Print["[bootB] blade loaded"];

fam = sr212m3;
props = {l1^2 - 1, (l1 + p)^2, l2^2 - 1, (l2 + p)^2, (l1 + l2 + p)^2 - 1};
BLNthreads = 6;
BLSetReducerOptions["MaxIncrement" -> 4, "FilterLevel" -> 3];
BLSetSchemeOptions["MinimalSchemeRank" -> 2];
BLFamilyDefine[fam, d, props, {l1, l2}, {p}, {}, {p^2 -> s}, {1, 0, 1, 0, 1}, {s -> 3/2}];
Print["[bootB] family defined"];

(* ---- Baikov polynomial P(z) = det Gram(l1,l2,p), z_a = D_a, msq=1 ---- *)
zz = {z1, z2, z3, z4, z5};
l1sq = z1 + 1; l2sq = z3 + 1;
l1p  = (z2 - z1 - 1 - s)/2; l2p = (z4 - z3 - 1 - s)/2;
l1l2 = (z5 - z2 - z4 + 1 + s)/2;
gram = {{l1sq, l1l2, l1p}, {l1l2, l2sq, l2p}, {l1p, l2p, s}};
Pz = Det[gram] // Expand;
Print["[bootB] P(z) = ", Pz];
monos = CoefficientRules[Pz, zz];
Print["[bootB] n monomials = ", Length[monos]];

(* ---- lowering targets: M1 - beta, M8 - beta ---- *)
midx = {{1,0,1,0,0}, {1,1,1,0,0}, {0,1,0,1,1}, {0,1,-1,1,1},
        {1,0,1,0,1}, {1,-1,1,-1,1}, {1,1,1,1,0}, {1,1,1,1,1}};
masters = BL[fam, #] & /@ midx;
seedIds = {1, 8};
lowTargets = DeleteDuplicates[Flatten[Table[
   BL[fam, midx[[i]] - beta], {i, seedIds}, {beta, monos[[All, 1]]}]]];
Print["[bootB] n lowering targets = ", Length[lowTargets]];
Print["[bootB] starting BLReduce at ", DateString[]];
res = BLReduce[lowTargets];
Print["[bootB] BLReduce done at ", DateString[]];
If[!ListQ[res] || Count[res, $Failed] > 0,
   Print["[bootB] FATAL: reduce failed"]; Quit[1]];

(* ---- convert to our master basis using T from phase A rerun here ---- *)
(* need T: reduce our 8 masters (cheap, cached) *)
resM = BLReduce[masters];
blMasters = Sort[DeleteDuplicates[Cases[Join[res, resM], _MI, Infinity]]];
nMI = Length[blMasters];
Print["[bootB] nMI = ", nMI];
coeffVec[expr_] := Table[Coefficient[expr, blMasters[[j]]], {j, nMI}];
Tmat = Table[coeffVec[resM[[i]]], {i, 8}];
Tinv = Inverse[Tmat];
cOur[expr_] := coeffVec[expr] . Tinv;

rules = Association[Thread[lowTargets -> res]];

(* L rows for seeds: M_i(d+2) = pref * Sum_beta P_beta J_{m_i-beta}(d), pref = 4/((d-2)(d-1) s) *)
pref = 4/((d - 2) (d - 1) s);
Lrows = Table[
   pref * Sum[(monos[[k, 2]]) * cOur[rules[BL[fam, midx[[i]] - monos[[k, 1]]]]], {k, Length[monos]}],
   {i, seedIds}];

(* closure reference: L(d) = R(d+2)^{-1} *)
Rmat = Get["/root/sr212boot/out/Rmat.m"];
Lclosure = Inverse[Rmat /. d -> d + 2];

(* compare row by row (rows 1 and 8), overall const from closure should be 1 *)
Do[
  rat = Table[Cancel[Lrows[[ii, j]] / Lclosure[[seedIds[[ii]], j]]], {j, 8}];
  Print["[check] lowering row ", seedIds[[ii]], " ratio to closure: ", rat],
  {ii, Length[seedIds]}];

Put[Lrows, "/root/sr212boot/out/Lrows_18.m"];
Print["[bootB] ALL DONE ", DateString[]];
