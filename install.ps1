# One-step install of GenoSuv (the program and its web page) on Windows. No administrator rights needed.
#   powershell -ExecutionPolicy Bypass -File .\install.ps1
# Creates a Python virtual environment in %USERPROFILE%\.genosuv\venv, installs GenoSuv into it, and writes run.bat.
# The analysis pipeline itself needs WSL2 (+ Docker Desktop or a conda environment inside WSL): open GenoSuv and use "Set up this computer".
$ErrorActionPreference = 'Stop'
$Here = Split-Path -Parent $MyInvocation.MyCommand.Path
$HomeDir = if ($env:GENOSUV_HOME) { $env:GENOSUV_HOME } else { Join-Path $env:USERPROFILE '.genosuv' }
$Venv = Join-Path $HomeDir 'venv'
New-Item -ItemType Directory -Force $HomeDir | Out-Null

# PowerShell's range operator counts DOWN when the end is lower than the start, so for a
# single-word command ('python') $parts[1..0] returns elements 1 and 0 instead of nothing:
# the probe was called with a bogus argument and every machine without the 'py' launcher
# reported "Python not found". Split the command into an exe plus an argument ARRAY instead.
$PyCandidates = @(
  @{ Exe = 'py';      Args = @('-3') },
  @{ Exe = 'python';  Args = @() },
  @{ Exe = 'python3'; Args = @() }
)

function Find-Python {
  foreach ($c in $PyCandidates) {
    try {
      $probe = @($c.Args) + @('-c', 'import sys; print(int(sys.version_info >= (3,10)))')
      $ok = & $c.Exe @probe 2>$null
      if ($LASTEXITCODE -eq 0 -and "$ok".Trim() -eq '1') { return $c }
    } catch { }
  }
  return $null
}
$py = Find-Python
if (-not $py) {
  Write-Host 'Python 3.10 or newer was not found.' -ForegroundColor Yellow
  Write-Host 'Install it with:  winget install Python.Python.3.12   (then run this script again)'
  exit 1
}
$venvArgs = @($py.Args) + @('-m', 'venv', $Venv)
& $py.Exe @venvArgs
if ($LASTEXITCODE -ne 0) { throw "could not create the virtual environment in $Venv" }
$VPy = Join-Path $Venv 'Scripts\python.exe'
& $VPy -m pip install --quiet --upgrade pip
if ($LASTEXITCODE -ne 0) { throw 'pip could not be upgraded' }
# numpy arrives as a declared dependency of genosuv itself; no separate install needed
& $VPy -m pip install --quiet -e $Here
if ($LASTEXITCODE -ne 0) { throw "could not install GenoSuv from $Here" }
& (Join-Path $Venv 'Scripts\genosuv.exe') --version
@"
@echo off
rem Start GenoSuv's web page (an app-style window opens).
"$Venv\Scripts\genosuv.exe" serve %*
"@ | Set-Content -Encoding ASCII (Join-Path $Here 'run.bat')
Write-Host "GenoSuv installed. Start it with:  $Here\run.bat" -ForegroundColor Green
Write-Host "First, check this computer:  $Venv\Scripts\genosuv.exe doctor"
