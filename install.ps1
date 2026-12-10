# One-step install of GenoSuv on Windows. No administrator rights needed, and no version numbers.
#
#   powershell -ExecutionPolicy Bypass -File .\install.ps1       from a clone: installs this working copy
#   iwr -useb URL | iex                                          from anywhere: installs the LATEST release
#
# Options, in any order:
#   -NoTools     skip the pipeline's bioinformatics tools (they live inside WSL; see below)
#
# WHAT GETS INSTALLED. GenoSuv itself goes into a Python virtual environment in
# %USERPROFILE%\.genosuv\venv, which gives you the toolkit, the web page and the dashboards. The
# analysis pipeline additionally needs fastp, minimap2, samtools, mafft, iqtree, nextclade and the
# rest; on Windows those cannot run natively, so they are installed INSIDE WSL from
# containers/environment.yml with every version pinned - about 3 GB and roughly ten minutes. This
# script does that for you when WSL is working. When WSL is missing or not responding it says so and
# leaves the job to the app's "Set up this computer" page, which installs WSL first.
#
# VERSIONS. You never name one. Run from a clone and you get that working copy; run the one-liner and
# you get whatever GitHub currently calls the latest release, resolved at install time. Set
# GENOSUV_REPO to install from a different fork.
[CmdletBinding()]
param(
  [switch]$NoTools
)
$ErrorActionPreference = 'Stop'

$Here = if ($PSScriptRoot) { $PSScriptRoot } else { (Get-Location).Path }
$HomeDir = if ($env:GENOSUV_HOME) { $env:GENOSUV_HOME } else { Join-Path $env:USERPROFILE '.genosuv' }
$Venv = Join-Path $HomeDir 'venv'
$RepoSlug = if ($env:GENOSUV_REPO) { $env:GENOSUV_REPO } else { 'ubeffiong/GenoSuv' }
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

function Get-LatestReleaseSource {
  # Run from a clone and that clone is installed. Run with no source beside the script - the
  # one-liner - and the latest release is fetched. Neither path asks for a version: there is no
  # parameter for it, deliberately, because a user who has to know a tag has to keep knowing it.
  $dest = Join-Path $HomeDir 'src'
  New-Item -ItemType Directory -Force $dest | Out-Null
  $unpack = Join-Path $dest 'unpack'
  if (Test-Path $unpack) { Remove-Item -Recurse -Force $unpack }
  New-Item -ItemType Directory -Force $unpack | Out-Null
  $zip = Join-Path $dest 'src.zip'
  $tag = $null

  if (Get-Command gh -ErrorAction SilentlyContinue) {
    gh auth status 2>$null | Out-Null
    if ($LASTEXITCODE -eq 0) {
      $tag = (gh release view --repo $RepoSlug --json tagName -q .tagName 2>$null)
      if ($LASTEXITCODE -ne 0) { $tag = $null }
    }
  }
  if ($tag) {
    Write-Host "latest release: $tag (via gh)"
    gh release download $tag --repo $RepoSlug --archive zip --output $zip --clobber
    if ($LASTEXITCODE -ne 0) { throw "could not download the $tag source archive" }
  } else {
    # No gh, or not signed in: ask the API. GITHUB_TOKEN is used when set, which is what a private
    # repository needs; without it a private repository answers 404 and cannot be told apart from a
    # repository with no releases, so the message covers both.
    $headers = @{ Accept = 'application/vnd.github+json'; 'User-Agent' = 'genosuv-install' }
    if ($env:GITHUB_TOKEN) { $headers['Authorization'] = "Bearer $env:GITHUB_TOKEN" }
    try {
      $rel = Invoke-RestMethod -Uri "https://api.github.com/repos/$RepoSlug/releases/latest" -Headers $headers
    } catch {
      throw @"
Could not work out the latest release of $RepoSlug.

That happens for two different reasons and the answer looks the same from here:
  * the repository is private - sign in with 'gh auth login', or set GITHUB_TOKEN, and run this again;
  * the repository has no published release yet - clone it and run .\install.ps1 from the clone.

Set GENOSUV_REPO to install from a different fork.
"@
    }
    $tag = $rel.tag_name
    Write-Host "latest release: $tag"
    Invoke-WebRequest -Uri $rel.zipball_url -Headers $headers -OutFile $zip
  }
  Expand-Archive -Path $zip -DestinationPath $unpack -Force
  $dir = Get-ChildItem -Path $unpack -Directory | Select-Object -First 1
  if (-not $dir) { throw 'the downloaded release archive was empty' }
  Set-Content -Path (Join-Path $dest 'CURRENT') -Value $dir.FullName -Encoding ASCII
  return $dir.FullName
}

# ---------------------------------------------------------------- where the source comes from
$Editable = $true
if (Test-Path (Join-Path $Here 'pyproject.toml')) {
  $Src = $Here
  Write-Host "installing this working copy: $Src"
} else {
  $Editable = $false
  $Src = Get-LatestReleaseSource
  if (-not (Test-Path (Join-Path $Src 'pyproject.toml'))) { throw 'the downloaded release does not look like GenoSuv' }
}

# ---------------------------------------------------------------- the program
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
if ($Editable) { & $VPy -m pip install --quiet -e $Src } else { & $VPy -m pip install --quiet $Src }
if ($LASTEXITCODE -ne 0) { throw "could not install GenoSuv from $Src" }
& (Join-Path $Venv 'Scripts\genosuv.exe') --version

# ---------------------------------------------------------------- the pipeline's tools, inside WSL
function Convert-ToWslPath([string]$p) {
  $full = (Resolve-Path $p).Path
  $drive = $full.Substring(0, 1).ToLower()
  return '/mnt/' + $drive + ($full.Substring(2) -replace '\\', '/')
}

$ToolsDone = $false
if (-not $NoTools) {
  $wslWorks = $false
  if (Get-Command wsl -ErrorAction SilentlyContinue) {
    try { wsl.exe -e true 2>$null | Out-Null; $wslWorks = ($LASTEXITCODE -eq 0) } catch { $wslWorks = $false }
  }
  if ($wslWorks) {
    $script = Join-Path $Src 'tools\setup_conda_env.sh'
    if (Test-Path $script) {
      Write-Host 'installing the pipeline bioinformatics tools inside WSL (about 3 GB; several minutes) ...'
      Write-Host '  skip this next time with -NoTools'
      $wslRepo = Convert-ToWslPath $Src
      wsl.exe -e bash "$wslRepo/tools/setup_conda_env.sh" "$wslRepo"
      # A failed tools install must not undo a working program install: say what is missing and what
      # still works, rather than throwing and leaving the user thinking nothing landed.
      if ($LASTEXITCODE -eq 0) {
        $ToolsDone = $true
        Write-Host 'tools installed inside WSL (~/.genosuv/envs/genosuv-tools).' -ForegroundColor Green
      } else {
        Write-Host ''
        Write-Host 'The tools environment did not finish inside WSL. GenoSuv itself IS installed, and the' -ForegroundColor Yellow
        Write-Host 'toolkit, the web page and the dashboards work. For the analysis pipeline, either re-run'
        Write-Host "  wsl -e bash $wslRepo/tools/setup_conda_env.sh $wslRepo"
        Write-Host 'or open GenoSuv and use "Set up this computer", which can install Docker instead.'
      }
    } else {
      Write-Host "no tools\setup_conda_env.sh in $Src : skipping the pipeline tools" -ForegroundColor Yellow
    }
  } else {
    Write-Host ''
    Write-Host 'WSL is not available or is not responding, so the pipeline tools were not installed.' -ForegroundColor Yellow
    Write-Host 'That is expected on a fresh Windows machine: WSL itself needs administrator approval and a'
    Write-Host 'restart. Open GenoSuv and use "Set up this computer" - it installs WSL, then Docker or the'
    Write-Host 'conda tool environment, and shows progress for each.'
  }
} else {
  Write-Host 'skipping the pipeline bioinformatics tools (-NoTools).'
  Write-Host '  the toolkit, the web page and the dashboards work; the analysis pipeline needs either the'
  Write-Host '  conda tool environment inside WSL or Docker.'
}

# ---------------------------------------------------------------- how to start it
$Target = if (Test-Path -Path $Here -PathType Container) { $Here } else { $HomeDir }
@"
@echo off
rem Start GenoSuv's web page (an app-style window opens).
"$Venv\Scripts\genosuv.exe" serve %*
"@ | Set-Content -Encoding ASCII (Join-Path $Target 'run.bat')
Write-Host "GenoSuv installed (tools=$(if ($ToolsDone) { 'yes' } else { 'no' })). Start it with:  $Target\run.bat" -ForegroundColor Green
Write-Host "First, check this computer:  $Venv\Scripts\genosuv.exe doctor"
Write-Host "Check everything the pipeline needs:  $Venv\Scripts\genosuv.exe preflight   (fix what is missing: genosuv.exe setup;  prove it works: genosuv.exe verify)"
Write-Host "Something failed?  $Venv\Scripts\genosuv.exe diagnose <run folder>"
