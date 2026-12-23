# Starts DFT Studio on Windows. The DFT programs exist for Linux only, so they run in a small Linux system of their own inside Windows
# (WSL 2, a part of Windows). The system is called DFTStudio and lives in %LOCALAPPDATA%\DFTStudio; other Linux systems are not touched.
# "DFT Studio.exe" calls this script without a visible console.
$ErrorActionPreference = 'Stop'
$name = 'DFTStudio'
$user = 'studio'
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$folder = Join-Path $env:LOCALAPPDATA 'DFTStudio'
$quiet = [bool]$env:DFT_STUDIO_QUIET          # for tests: messages as text, no windows
$wsl = $env:DFT_STUDIO_WSL
if (-not $wsl) { $wsl = Join-Path $env:SystemRoot 'System32\wsl.exe' }
$env:WSL_UTF8 = '1'

if (-not $quiet) {
    Add-Type -AssemblyName System.Windows.Forms, System.Drawing
    [System.Windows.Forms.Application]::EnableVisualStyles()
}

function Tell([string]$text, [string]$buttons = 'OK', [string]$icon = 'Information') {
    if ($quiet) { Write-Host $text; return 'OK' }
    return [string][System.Windows.Forms.MessageBox]::Show($text, 'DFT Studio', $buttons, $icon)
}

function GiveUp([string]$text) {
    [void](Tell $text 'OK' 'Error')
    exit 1
}

# Runs wsl.exe and returns what it says. Its exit code is in $script:code.
function Wsl {
    $ErrorActionPreference = 'Continue'       # what it writes to the error stream is no reason to stop
    $text = & $wsl @args 2>&1 | ForEach-Object { "$_" -replace "`0", '' }
    $script:code = $LASTEXITCODE
    return $text
}

$window = $null
function ShowProgress([string]$text) {
    if ($quiet) { Write-Host $text; return }
    if (-not $script:window) {
        $w = New-Object System.Windows.Forms.Form
        $w.Text = 'DFT Studio'
        $w.ClientSize = New-Object System.Drawing.Size(420, 110)
        $w.FormBorderStyle = 'FixedDialog'
        $w.MaximizeBox = $false
        $w.StartPosition = 'CenterScreen'
        $label = New-Object System.Windows.Forms.Label
        $label.SetBounds(20, 18, 380, 40)
        $bar = New-Object System.Windows.Forms.ProgressBar
        $bar.SetBounds(20, 66, 380, 18)
        $bar.Style = 'Marquee'
        $w.Controls.AddRange(@($label, $bar))
        $w.Show()
        $script:window = $w
        $script:label = $label
    }
    $script:label.Text = $text
    [System.Windows.Forms.Application]::DoEvents()
}

function Pause-Shortly {
    if (-not $quiet) { [System.Windows.Forms.Application]::DoEvents() }
    Start-Sleep -Milliseconds 200
}

# ---- Linux inside Windows
$works = $false
if (Test-Path $wsl) {
    [void](Wsl --status)
    $works = $code -eq 0
}
if (-not $works) {
    $answer = Tell ("The DFT programs run on Linux, which Windows brings along as an option (WSL). It is not switched on yet.`n`n" +
        "Switch it on now? Windows asks for your permission. Afterwards the computer has to be restarted once.") 'OKCancel' 'Question'
    if ($answer -ne 'OK') { exit 0 }
    try {
        Start-Process -FilePath $wsl -ArgumentList '--install --no-distribution' -Verb RunAs -Wait
    } catch {
        GiveUp "Linux inside Windows could not be switched on: $($_.Exception.Message)`n`nAn administrator can do it with: wsl --install --no-distribution"
    }
    [void](Tell 'Please restart the computer now and open DFT Studio again.')
    exit 0
}

New-Item -ItemType Directory -Force -Path $folder | Out-Null
if (@(Wsl --list --quiet) -notcontains $name) {
    ShowProgress 'Setting up the Linux system of DFT Studio.'
    $said = Wsl --import $name (Join-Path $folder 'system') (Join-Path $here 'system.tar.gz') --version 2
    if ($code -ne 0) {
        GiveUp ("The Linux system of DFT Studio could not be set up. Windows says:`n`n$($said -join "`n")`n`n" +
            'Often virtualization is switched off in the settings of the computer (BIOS or UEFI).')
    }
}

# ---- Studio inside it
$inside = @(Wsl -d $name --user $user --exec wslpath -a -u $here)[-1]
if ($code -ne 0 -or -not $inside) { GiveUp 'DFT Studio has to lie on a drive of this computer, not on the network.' }
$out = Join-Path $folder 'address.txt'
$err = Join-Path $folder 'errors.txt'
Remove-Item $out, $err -ErrorAction SilentlyContinue
$line = "-d $name --user $user --exec sh `"$inside/linux/start.sh`" --server"
$extra = @{}
if (-not $quiet) { $extra.WindowStyle = 'Hidden' }
$process = Start-Process -FilePath $wsl -ArgumentList $line -RedirectStandardOutput $out -RedirectStandardError $err -PassThru @extra
$url = $null
$shown = $null
while (-not $url) {
    if ($process.HasExited) {
        $said = (Get-Content $out, $err -ErrorAction SilentlyContinue) -replace "`0", '' -join "`n"
        GiveUp "DFT Studio did not start.`n`n$said"
    }
    $last = @((Get-Content $out -ErrorAction SilentlyContinue) -replace "`0", '')[-1]
    if ($last -like 'http://*') { $url = $last.Trim() }
    elseif ($last -and $last -ne $shown) { ShowProgress $last; $shown = $last }
    Pause-Shortly
}
if ($window) { $window.Close() }

# ---- the page: Edge can show it as a window of its own, without tabs and address bar
if ($quiet) { Write-Host "open $url"; exit 0 }
$key = 'SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\msedge.exe'
$edge = @("HKLM:\$key", "HKCU:\$key") | Where-Object { Test-Path $_ } | ForEach-Object { (Get-ItemProperty $_).'(default)' } | Select-Object -First 1
if ($edge -and (Test-Path $edge)) {
    Start-Process -FilePath $edge -ArgumentList "--app=$url", '--window-size=1400,920'
} else {
    Start-Process $url
}
