(* NP222/Common.wl — NP222 家族共用定义 (2026-08-15 从 15 脚本提取) *)
Get["../Common/B4RCommon.wl"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kin = {s -> 3, s2 -> 1, msq -> 1};
fam = "NP222";
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];
corners = Select[Tuples[{0, 1}, 7], Total[#] >= 1 &];
RegisterAllFamilies[];
