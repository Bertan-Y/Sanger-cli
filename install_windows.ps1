# sanger-cli kurulum betigi / installer script (Windows 10 / 11)
# Izole sanal ortam (venv) olusturur ve Kullanici PATH'ine ekler.

$ErrorActionPreference = "Stop"

$VenvDir = Join-Path $env:LOCALAPPDATA "sanger-cli-venv"
$BinDir = Join-Path $env:LOCALAPPDATA "sanger-cli\bin"

Write-Host "=========================================="
Write-Host "  sanger-cli Kurulum Betigi (Windows)     "
Write-Host "=========================================="
Write-Host ""

# 1. Python 3.9+ kontrolu (py -3 veya python)
$Candidates = @(
    @{ Cmd = "py"; Args = @("-3") },
    @{ Cmd = "python"; Args = @() },
    @{ Cmd = "python3"; Args = @() }
)

$ResolvedPython = $null
$PyVersion = $null
$FoundOlderVersion = $null

foreach ($cand in $Candidates) {
    $cmdInfo = Get-Command $cand.Cmd -ErrorAction SilentlyContinue
    if (-not $cmdInfo) {
        continue
    }

    try {
        $checkOutput = & $cand.Cmd @($cand.Args) -c "import sys; print(sys.executable); print(f'{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}'); print(1 if sys.version_info >= (3, 9) else 0)" 2>$null
        if ($LASTEXITCODE -ne 0 -or -not $checkOutput) {
            continue
        }
        $lines = @($checkOutput)
        if ($lines.Count -lt 3) {
            continue
        }
        $exePath = $lines[0].Trim()
        $verStr = $lines[1].Trim()
        $isOk = $lines[2].Trim()
        if ($isOk -eq "1" -and (Test-Path $exePath)) {
            $ResolvedPython = $exePath
            $PyVersion = $verStr
            break
        } elseif (-not $FoundOlderVersion) {
            $FoundOlderVersion = "$verStr ($exePath)"
        }
    } catch {
        continue
    }
}

if (-not $ResolvedPython) {
    if ($FoundOlderVersion) {
        Write-Host "HATA / ERROR: Python 3.9 veya uzeri gereklidir / Python 3.9+ is required." -ForegroundColor Red
        Write-Host "Bulunan surum / Found version: $FoundOlderVersion" -ForegroundColor Yellow
    } else {
        Write-Host "HATA / ERROR: Sisteminizde Python 3.9+ bulunamadi / Python 3.9+ was not found on your system." -ForegroundColor Red
    }
    Write-Host ""
    Write-Host "Windows icin Python 3.9+ kurmak uzere asagidaki adresten resmi kurucuyu indirin:"
    Write-Host "To install Python 3.9+ on Windows, download the official installer from:"
    Write-Host "  https://www.python.org/downloads/windows/" -ForegroundColor Cyan
    Write-Host ""
    Write-Host "ONEMLI / IMPORTANT: Kurulum sirasinda 'Add Python to PATH' secenegini isaretlemeyi unutmayin!" -ForegroundColor Yellow
    Write-Host "                    Remember to check 'Add Python to PATH' during installation!" -ForegroundColor Yellow
    exit 1
}

Write-Host "[1/4] Python bulundu / found: $ResolvedPython (v$PyVersion)"

# 2. Izole sanal ortam (venv) olusturma
Write-Host "[2/4] Sanal ortam hazirlaniyor / Preparing virtual environment: $VenvDir"
$VenvPython = Join-Path $VenvDir "Scripts\python.exe"
if (-not (Test-Path $VenvPython)) {
    & $ResolvedPython -m venv $VenvDir
    if ($LASTEXITCODE -ne 0) {
        Write-Host "HATA / ERROR: Sanal ortam olusturulamadi / Failed to create virtual environment." -ForegroundColor Red
        exit 1
    }
}

# 3. Paketi ve bagimliliklari kurma
Write-Host "[3/4] sanger-cli ve bagimliliklari kuruluyor / Installing sanger-cli and dependencies..."
& $VenvPython -m pip install --upgrade pip
if ($LASTEXITCODE -ne 0) {
    Write-Host "HATA / ERROR: pip guncellenemedi / Failed to upgrade pip." -ForegroundColor Red
    exit 1
}

& $VenvPython -m pip install --upgrade $PSScriptRoot
if ($LASTEXITCODE -ne 0) {
    Write-Host "HATA / ERROR: sanger-cli kurulumu basarisiz oldu / Failed to install sanger-cli." -ForegroundColor Red
    exit 1
}

# 4. .cmd baslaticilari olusturma ve Kullanici PATH'ine ekleme
Write-Host "[4/4] Komut baslaticilari olusturuluyor / Creating command launchers: $BinDir"
New-Item -ItemType Directory -Force -Path $BinDir | Out-Null

$LauncherContent = "@echo off`r`n`"$VenvDir\Scripts\sanger-cli.exe`" %*`r`n"
Set-Content -Path (Join-Path $BinDir "sanger-cli.cmd") -Value $LauncherContent -Encoding ASCII
Set-Content -Path (Join-Path $BinDir "sangercli.cmd") -Value $LauncherContent -Encoding ASCII

$UserPath = [Environment]::GetEnvironmentVariable("Path", "User")
$PathEntries = @()
if (-not [string]::IsNullOrWhiteSpace($UserPath)) {
    $PathEntries = $UserPath -split ';' | Where-Object { -not [string]::IsNullOrWhiteSpace($_) }
}

$NormalizedBinDir = $BinDir.TrimEnd('\')
$AlreadyInPath = $false
foreach ($entry in $PathEntries) {
    if ($entry.TrimEnd('\') -ieq $NormalizedBinDir) {
        $AlreadyInPath = $true
        break
    }
}

$PathUpdated = $false
if (-not $AlreadyInPath) {
    $NewUserPath = ($PathEntries + $BinDir) -join ';'
    [Environment]::SetEnvironmentVariable("Path", $NewUserPath, "User")
    if ($env:Path -notlike "*$NormalizedBinDir*") {
        $env:Path = "$BinDir;$env:Path"
    }
    $PathUpdated = $true
    Write-Host "  -> Kullanici PATH degiskenine eklendi / Added to User PATH: $BinDir"
}

Write-Host ""
Write-Host "=========================================="
Write-Host "  Kurulum basariyla tamamlandi!"
Write-Host "  Installation completed successfully!"
Write-Host "=========================================="
Write-Host ""

if ($PathUpdated) {
    Write-Host "Not: Yeni PATH ayarinin aktif olmasi icin mevcut PowerShell/CMD penceresini yeniden acin."
    Write-Host "Note: Reopen your PowerShell/CMD window for the updated PATH to take effect."
    Write-Host ""
}

Write-Host "Hizli kullanim ornekleri / Quick-start examples:"
Write-Host "  sanger-cli --help"
Write-Host "  sanger-cli                      # Etkilesimli menu / Interactive menu"
Write-Host "  sanger-cli qc --help            # Kalite kontrol / Quality control"
Write-Host "  sanger-cli recall --help        # Base recall secenekleri / options"
Write-Host "  sanger-cli convert --help       # Format donusumu / Format conversion"
Write-Host "  sanger-cli blast --help         # BLAST ve Excel raporu / BLAST & Excel report"
Write-Host ""
