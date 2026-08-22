(* TB123 maximal cut test: which masters survive / are independent under
   the maximal cut (all 6 propagators on-shell). *)
Get["/root/blade/Blade.wl"];

fam = TB123MC;
dim = 4 - 2*eps;
pdlist = {l1^2, (l1 - p1)^2, (l1 - p1 - p2)^2, (l2 + p1 + p2)^2,
          l2^2, (l1 + l2)^2, (l2 + p1)^2};
loopmom = {l1, l2};
leg = {p1, p2};
repl = {p1^2 -> s1, p2^2 -> s2, p1*p2 -> (s - s1 - s2)/2};
top = {1, 1, 1, 1, 1, 1, 0};
num = {s -> 3, s1 -> 2, s2 -> 4};

BLFamilyDefine[fam, dim, pdlist, loopmom, leg, {}, repl, top, num];

Print["--- BLMaximalCutMasters (Automatic) ---"];
res = BLMaximalCutMasters[fam];
Print["BLRawMasters count: ", Length[BLRawMasters]];
Print["BLRawMasters: ", BLRawMasters];

(* compare with the 22 effMasters / 15 user masters *)
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
nuOf[m_] := Replace[m, FIDev`FIIBP`j[_, b__] :> {b}];
effIdx = nuOf /@ effM22;
Print[""];
Print["22 effMasters indices: ", effIdx];
used15 = {1, 2, 3, 4, 7, 8, 10, 11, 12, 13, 14, 15, 16, 19, 21};
Print["15 used (nu7=0) indices: ", effIdx[[used15]]];
Print["7 never-used (nu7=1): ", effIdx[[Complement[Range[22], used15]]]];

(* which of the 22 effMasters are in the maximal-cut independent set? *)
mcIdx = nuOf /@ BLRawMasters;
Print[""];
Print["maximal-cut masters in effM22: ",
  Select[Range[22], MemberQ[mcIdx, effIdx[[#]]] &]];
