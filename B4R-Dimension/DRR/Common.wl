(* DRR/Common.wl — DRR 理论分析共用定义 (2026-08-15 从 21 脚本提取) *)
Get["../Common/B4RCommon.wl"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
