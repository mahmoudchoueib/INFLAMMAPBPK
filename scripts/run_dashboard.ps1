param([int]$Port = 8501)
$projectRoot = Split-Path -Parent $PSScriptRoot
$projectPython = Join-Path $projectRoot '.venv/Scripts/python.exe'
if (-not (Test-Path -LiteralPath $projectPython)) {
    throw 'Install the project virtual environment first; see docs/installation.md.'
}
Push-Location $projectRoot
try {
    Write-Host "Open http://127.0.0.1:$Port (explicit IPv4 avoids another localhost listener)."
    & $projectPython -m streamlit run dashboard/app.py --server.address=127.0.0.1 --server.port=$Port
} finally {
    Pop-Location
}
