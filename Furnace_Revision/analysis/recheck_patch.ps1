param([string]$ComsolRoot="D:/COMSOL63/Multiphysics")
$ErrorActionPreference="Stop"
$p=Join-Path (Resolve-Path .).Path "tmp/patch_run"
New-Item -Type Directory -Force $p | Out-Null
$root=(Resolve-Path .).Path.Replace('\','/')
$src=(Get-Content "$PSScriptRoot/PatchStress.java" -Raw).Replace("PROJECT_ROOT/",$root+"/")
[IO.File]::WriteAllText("$p/PatchStress.java",$src)
& "$ComsolRoot/java/win64/jre/bin/javac.exe" -d $p -cp "$ComsolRoot/plugins/com.comsol.api_1.0.0.jar;$ComsolRoot/plugins/com.comsol.model_1.0.0.jar;$ComsolRoot/plugins/com.comsol.util_1.0.0.jar" "$p/PatchStress.java"
if($LASTEXITCODE -ne 0){throw "Compilation failed"}
& "$ComsolRoot/bin/win64/comsolbatch.exe" -np 2 -prefsdir "$p/prefs" -configuration "$p/config_@process.id" -data "$p/work_@process.id" -tmpdir "$p/temp" -recoverydir "$p/recovery" -inputfile "$p/PatchStress.class" -outputfile "$p/patch.mph" -batchlog "$p/run.log"
if(!(Test-Path "Furnace_Revision/analysis/JM23_cycle_joint_fine_patch32.csv")){throw "Expected export missing; see batch log"}
