param(
    [Parameter(Mandatory=$true)]
    [ValidateSet('JM23_steady','JM26_steady','JM23_cycle','JM23_cycle_fine','JM23_cycle_fine_60s','JM23_cycle_split','JM23_cycle_joint','JM23_cycle_joint_fine')]
    [string]$CaseName,
    [Parameter(Mandatory=$true)][string]$ComsolRoot
)
$ErrorActionPreference='Stop'
$bin=Join-Path $ComsolRoot 'bin/win64/comsolbatch.exe'
$javac=Join-Path $ComsolRoot 'java/win64/jre/bin/javac.exe'
if(!(Test-Path $bin) -or !(Test-Path $javac)){throw 'Select the COMSOL Multiphysics installation folder containing bin and java.'}
# Each reproduction gets its own folder so existing results are retained.
$runDir=Join-Path $PSScriptRoot ('rerun_'+$CaseName+'_'+(Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
New-Item -ItemType Directory $runDir | Out-Null
foreach($sub in 'temp','prefs','recovery'){New-Item -ItemType Directory (Join-Path $runDir $sub) | Out-Null}
$javaPath=Join-Path $runDir 'FurnaceModel.java'
$forward=$runDir.Replace('\','/')+'/'
$source=(Get-Content -Raw -LiteralPath (Join-Path $PSScriptRoot 'FurnaceModel.java')).Replace('OUTPUT_FOLDER/',$forward).Replace('String CASE="JM23_steady"','String CASE="'+$CaseName+'"')
[IO.File]::WriteAllText($javaPath,$source)
$cp=($('com.comsol.api','com.comsol.model','com.comsol.util') | ForEach-Object {Join-Path $ComsolRoot ('plugins/'+$_+'_1.0.0.jar')}) -join ';'
& $javac -cp $cp $javaPath
if($LASTEXITCODE -ne 0){throw 'Compilation failed.'}
& $bin -np 2 -prefsdir "$runDir/prefs" -tmpdir "$runDir/temp" -recoverydir "$runDir/recovery" -configuration "$runDir/config_@process.id" -data "$runDir/work_@process.id" -inputfile "$runDir/FurnaceModel.class" -outputfile "$runDir/batch.mph" -batchlog "$runDir/run.log"
if(!(Test-Path "$runDir/${CaseName}_probes.csv")){throw "Result export missing. See $runDir/run.log"}
Write-Output "Results saved in $runDir"

