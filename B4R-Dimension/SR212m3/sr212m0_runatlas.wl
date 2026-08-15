(* sr212m0_runatlas.wl — 用通用引擎 Common/FamilyAtlas.wl 跑 sr212m0 全图谱 *)
Get["Common.wl"];
Get["../Common/FamilyAtlas.wl"];

cfg = <|"Family" -> "SR212m0",
  "RaisingMX" -> "sr212m0_drr_raising.mx",
  "LoweringMX" -> "sr212m0_drr_lowering.mx",
  "RulesMX" -> "sr212m0_rules.mx",
  "RankMX" -> "sr212m0_rankrules.mx"|>;
RunFamilyAtlas[cfg];
