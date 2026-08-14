(* TestBladeFamilies.wl — B4R-PhaseSpace 多族 Bootstrap 测试 (Blade 后端, 入口/包装) *)
(* 2026-08-11
   Blade 后端: BLFamilyDefine + BLDifferentialEquation 生成物理 d/ds 的 DE,
   BLReduce 做交叉验证。与手装 DifferentiateIntegral+SymbolicReduce 的结果对比。
   用法: wolframscript -file TestBladeFamilies.wl            (全部族)
         wolframscript -file TestBladeFamilies.wl -- bub00 Tri
*)

$TestsDir  = DirectoryName[$InputFileName];
$FIDevFile = FileNameJoin[{$TestsDir, "..", "..", "..", "FIDev", "FIDev.wl"}];
$B4RDir    = FileNameJoin[{$TestsDir, ".."}];

Print["[driver] Wolfram ", $Version];
Get[$FIDevFile];
Get[FileNameJoin[{$B4RDir, "src", "BootstrapPhaseSpace.wl"}]];
RegisterAllFamilies[];
Get[FileNameJoin[{$TestsDir, "..", "..", "..", "blade", "Blade.wl"}]];
Print["[driver] FIDev + BootstrapPhaseSpace + Blade loaded."];

(* purge Global` shadow symbols (j, s, ...) created during FIDev load *)
Scan[
    Function[nm,
        If[Names["FIDev`*`" <> nm] =!= {} &&
           Quiet[Check[Context[Symbol[nm]], ""]] === "Global`",
            Remove["Global`" <> nm]]
    ],
    Names["Global`*"]
];
Print["[driver] Global` shadows purged; j context: ", Context[j]];

$FamSel = DeleteCases[Rest[$ScriptCommandLine], "--"];
If[$FamSel === {}, $FamSel = {"bub00", "bub1", "bub10", "bub11", "Tri"}];
Print["[driver] families to run: ", $FamSel];

Get[FileNameJoin[{$TestsDir, "TestBladeFamiliesImpl.wl"}]];
