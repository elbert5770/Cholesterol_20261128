# Create the Windows .venv (RoadRunner / Model_run.py / plotting) in the repo root.
#   powershell -ExecutionPolicy Bypass -File setup\install_windows.ps1
param(
    [string]$PythonVersion = '3.12',                 # numpy 2.4 needs >=3.11; 3.12 matches the WSL venv
    [string]$PyAntiGen     = (Join-Path $PSScriptRoot '..\..\PyAntiGen')
)
$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path
$venv = Join-Path $root '.venv'

if (Test-Path $venv) { throw ".venv already exists at $venv. Delete it first for a fresh one." }
if (-not (Test-Path (Join-Path $PyAntiGen 'pyproject.toml'))) { throw "PyAntiGen checkout not found: $PyAntiGen" }

py "-$PythonVersion" -m venv $venv
if ($LASTEXITCODE) { throw "py -$PythonVersion not available" }
$py = Join-Path $venv 'Scripts\python.exe'

& $py -m pip install --upgrade pip
& $py -m pip install -r (Join-Path $root 'requirements.txt')
# Editable, so the engine matches the checkout. Deps are already pinned above.
& $py -m pip install --no-deps -e (Resolve-Path $PyAntiGen).Path

& $py -c "import roadrunner, antimony, tellurium, pyantigen; print('roadrunner', roadrunner.__version__, '| pyantigen', pyantigen.__version__)"
Write-Host "Done. Activate with: .venv\Scripts\Activate.ps1"
