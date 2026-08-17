(* SR212m3 2L sunrise: Blade reduction + raising DRR R(d) + cross-checks
   Family: D = {l1^2-1, (l1+p)^2, l2^2-1, (l2+p)^2, (l1+l2+p)^2-1}, s = p^2 = 3/2
   dimension symbol: d  (kinematics numeric: s -> 3/2, msq = 1)
   Run: wolframscript -script sr212m3_boot_a.wl  (WSL, cwd /root/sr212boot) *)

Get["/root/blade/Blade.wl"];
Print["[bootA] blade loaded"];

fam = sr212m3;
props = {l1^2 - 1, (l1 + p)^2, l2^2 - 1, (l2 + p)^2, (l1 + l2 + p)^2 - 1};
BLNthreads = 6;
(* FIDev conventions that worked for this family: 4-2 eps, all-ones topsector,
   default reducer/scheme options; eps -> (4-d)/2 afterwards *)
BLFamilyDefine[fam, 4 - 2*epsB, props, {l1, l2}, {p}, {}, {p^2 -> s}, {1, 1, 1, 1, 1}, {s -> 3/2}];
Print["[bootA] family defined"];

(* ---- our documented 8 masters (order fixed) ---- *)
midx = {{1,0,1,0,0}, {1,1,1,0,0}, {0,1,0,1,1}, {0,1,-1,1,1},
        {1,0,1,0,1}, {1,-1,1,-1,1}, {1,1,1,1,0}, {1,1,1,1,1}};
masters = BL[fam, #] & /@ midx;

(* ---- raising-shifted targets: m_i + e_a, a in {1,3,5} ---- *)
propPos = {1, 3, 5};
shiftUp[idx_, a_] := MapAt[# + 1 &, idx, a];
raisingTargets = DeleteDuplicates[Flatten[
   Table[BL[fam, shiftUp[midx[[i]], a]], {i, 8}, {a, propPos}]]];

(* ---- pole-probe targets ---- *)
rankTargets = BL[fam, #] & /@
   {{1,-1,1,0,1}, {1,0,1,-1,1},
    {1,-2,1,0,1}, {1,0,1,-2,1}, {1,-1,1,-1,1},
    {1,-3,1,0,1}, {1,0,1,-3,1}, {1,-2,1,-1,1}, {1,-1,1,-2,1}};
dotTargets = BL[fam, #] & /@
   {{2,0,1,0,1}, {1,0,2,0,1}, {1,0,1,0,2},
    {2,0,2,0,1}, {2,0,1,0,2}, {1,0,2,0,2},
    {3,0,1,0,1}, {1,0,3,0,1}, {1,0,1,0,3}};

(* ---- dual-equation (star) test set + their +e_a shifts ---- *)
starTestIdx = {{1,-1,1,0,1}, {1,0,1,-1,1}, {2,0,1,0,1}, {1,-2,1,-1,1}, {1,1,1,1,1}};
starShifts = DeleteDuplicates[Flatten[
   Table[If[idx[[a]] > 0, BL[fam, shiftUp[idx, a]], Nothing],
         {idx, starTestIdx}, {a, propPos}]]];

targets = DeleteDuplicates[Join[masters, raisingTargets, rankTargets, dotTargets, starShifts]];
Print["[bootA] n targets = ", Length[targets]];
Print["[bootA] starting BLReduce at ", DateString[]];

res = BLReduce[targets] /. epsB -> (4 - d)/2;
Print["[bootA] BLReduce done at ", DateString[]];
If[!ListQ[res],
   Print["[bootA] FATAL: BLReduce returned non-list: ", res];
   Quit[1];
];
nFail = Count[res, $Failed];
Print["[bootA] per-target Failed count = ", nFail, " / ", Length[res]];
If[nFail > 0,
   Print["[bootA] FATAL: failed targets: ", Extract[targets, Position[res, $Failed]]];
   Quit[1];
];

(* ---- masters appearing in output ---- *)
blMasters = Sort[DeleteDuplicates[Cases[res, _MI, Infinity]]];
Print["[bootA] masters in output = ", blMasters];
nMI = Length[blMasters];
Print["[bootA] BLFamilyInf keys post-reduce = ", Keys[BLFamilyInf[fam]]];
miSym = Array[MI, nMI];

coeffVec[expr_] := Table[Coefficient[expr, blMasters[[j]]], {j, nMI}];

(* align: res may be list aligned with targets *)
rules = Association[Thread[targets -> res]];

(* T: our master i = Sum_j T[[i,j]] MI[j] *)
Tmat = Table[coeffVec[rules[masters[[i]]]], {i, 8}];
Print["[bootA] Tmat = ", Tmat];
Tinv = Inverse[Tmat];

cOur[expr_] := coeffVec[expr] . Tinv;   (* row vector in our basis *)

(* ---- R(d): row i = Sum_a m_i[[a]] * cOur(reduce(m_i + e_a)) ---- *)
Rmat = Table[
   Sum[midx[[i, a]] * cOur[rules[BL[fam, shiftUp[midx[[i]], a]]]], {a, propPos}],
   {i, 8}];
Print["[bootA] Rmat built"];
Put[Rmat, "/root/sr212boot/out/Rmat.m"];
Put[rules, "/root/sr212boot/out/rules_a.m"];
Put[blMasters, "/root/sr212boot/out/blmasters.m"];

(* ---- checks ---- *)
detR = Factor[Det[Rmat]];
doc = (d - 3)^8 (d - 2)^4 (3 d - 10) (3 d - 8)^2 (3 d - 4);
Print["[check] det R = ", detR];
Print["[check] det R / doc = ", Cancel[detR/doc]];

sub = Det[Rmat[[{1,5,6}, {1,5,6}]]] // Factor;
doc3 = -(2/25) (d - 3)^2 (d - 2)^2 (3 d - 8) (3 d - 4);
Print["[check] det subblock{1,5,6} = ", sub];
Print["[check] subblock/doc3 = ", Cancel[sub/doc3]];

(* left null vectors at det zeros *)
nv[d0_] := NullSpace[Transpose[Rmat /. d -> d0]];
Print["[check] nullity R^T(2)   = ", Length[nv[2]]];
Print["[check] nullity R^T(3)   = ", Length[nv[3]]];
Print["[check] nullity R^T(4/3) = ", Length[nv[4/3]], " vecs=", nv[4/3]];
Print["[check] nullity R^T(8/3) = ", Length[nv[8/3]], " vecs=", nv[8/3]];
Print["[check] nullity R^T(10/3)= ", Length[nv[10/3]], " vecs=", nv[10/3]];
v43 = {151/46, 0,0,0, 9/46, 1, 0,0};
v83 = {-3/2, 0,0,0, -1/6, 1, 0,0};
Print["[check] v(4/3) in ker: ", (Transpose[Rmat /. d -> 4/3] . v43) // Simplify];
Print["[check] v(8/3) in ker: ", (Transpose[Rmat /. d -> 8/3] . v83) // Simplify];

(* element poles of R *)
dens = DeleteCases[Factor[Denominator[Together[Flatten[Rmat]]]], 1];
poleRoots = Union[Flatten[(d /. Solve[# == 0, d]) & /@ dens]];
Print["[check] R element poles = ", poleRoots];

(* ---- (star) dual equation checks ---- *)
cIdx[idx_] := cOur[rules[BL[fam, idx]]];
starOK[idx_] := Module[{lhs, rhs},
   lhs = Transpose[Rmat] . (cIdx[idx] /. d -> d - 2);
   rhs = Sum[idx[[a]] * cIdx[shiftUp[idx, a]], {a, propPos}];
   Simplify[lhs - rhs]];
Do[Print["[check] star ", idx, " -> ", starOK[idx]], {idx, starTestIdx}];

Print["[bootA] ALL DONE ", DateString[]];
