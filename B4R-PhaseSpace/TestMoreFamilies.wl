(* TestMoreFamilies.wl — B4R-PhaseSpace 多族 Bootstrap 流水线测试驱动 (入口/包装) *)
(* 2026-08-10
   目的: 对 bub1, bub10, bub11, Tri (bub00) 运行完整 Bootstrap 流水线。
   已知旧脚本路径 bug: ValidateBub0.wl 等从 {testDir,"..","FIDev"} 加载 FIDev,
   解析为 /mnt/h/Work/Projects/BootstrapForReduction/FIDev (不存在)。
   本驱动使用正确的绝对路径 /mnt/h/Work/Projects/FIDev/FIDev.wl。
   结构: 本包装负责加载库 + 清除 Global` 遮蔽符号, 然后 Get 实现文件
   (Get 以 UTF-8 正确读取; wolframscript -file 直读主脚本会把 UTF-8 字符串
   按 Latin-1 解析, 导致中文/λ/Σ 乱码)。
   用法: wolframscript -file TestMoreFamilies.wl            (跑全部族)
         wolframscript -file TestMoreFamilies.wl -- bub1 Tri (只跑指定族)
*)

$FIDevFile = "/mnt/h/Work/Projects/FIDev/FIDev.wl";
$B4RDir    = "/mnt/h/Work/Projects/BootstrapForReduction/B4R-PhaseSpace";

Print["[driver] Wolfram ", $Version];
Print["[driver] Loading FIDev from ", $FIDevFile];
Get[$FIDevFile];
Get[FileNameJoin[{$B4RDir, "BootstrapPhaseSpace.wl"}]];
RegisterAllFamilies[];
Print["[driver] libraries loaded."];

(* 清除 Global` 遮蔽符号: FIDev 加载时子模块在 Global` 创建了 j, s 等,
   导致脚本代码中的 _j / s / m / msq 解析到 Global` 而与包内符号不匹配。
   移除后 $ContextPath 上的 FIDev`FIIBP`j, FIDev`FIFam`s 等生效。 *)
Scan[
    Function[nm,
        If[Names["FIDev`*`" <> nm] =!= {} &&
           Quiet[Check[Context[Symbol[nm]], ""]] === "Global`",
            Remove["Global`" <> nm]]
    ],
    Names["Global`*"]
];
Print["[driver] Global` shadow symbols purged; j context now: ", Context[j]];

(* 命令行族筛选 *)
$FamSel = DeleteCases[Rest[$ScriptCommandLine], "--"];
If[$FamSel === {}, $FamSel = {"bub1", "bub10", "bub11", "Tri", "bub00"}];
Print["[driver] families to run: ", $FamSel];

Get[FileNameJoin[{$B4RDir, "TestMoreFamiliesImpl.wl"}]];
