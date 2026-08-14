(* B4RCommon.wl — B4R-Dimension 通用前导模块 (2026-08-15 从 130+ 脚本提取) *)
(* 用法: 各族 Common.wl 加载本模块; 脚本统一 Get["Common.wl"] (族级) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
(* 规范 normD: 同时匹配 d 与 $d (Blade 规则用 $d 符号; 见 UsageNotes A7) *)
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
