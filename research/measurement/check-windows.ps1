# Run only the measurement suites against an installation of this checkout.
param(
    [string]$RscriptPath = (Get-Command Rscript.exe -ErrorAction Stop).Source
)
$ErrorActionPreference = 'Stop'
$repo = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..\..')).Path
$tests = Join-Path $repo 'r\tests\testthat'
$start = [System.Diagnostics.ProcessStartInfo]::new()
$start.FileName = $RscriptPath
$start.UseShellExecute = $false
$start.CreateNoWindow = $true
$start.RedirectStandardOutput = $true
$start.RedirectStandardError = $true
# Some Windows launchers omit this standard variable. cli 3.6.6 consults
# it during cleanup. Keep the repair strictly inside the R child.
if (-not $start.EnvironmentVariables['PROCESSOR_ARCHITECTURE']) {
    $hostArch = [System.Runtime.InteropServices.RuntimeInformation]::OSArchitecture
    $start.EnvironmentVariables['PROCESSOR_ARCHITECTURE'] = switch ($hostArch.ToString()) {
        'X64' { 'AMD64' }
        'Arm64' { 'ARM64' }
        'X86' { 'x86' }
        default { throw "Unknown Windows architecture $hostArch" }
    }
}
$start.WorkingDirectory = $repo
$start.Arguments = '--vanilla "research/measurement/check-package.R"'
if (-not (Test-Path -LiteralPath $tests -PathType Container)) { throw "Test directory unavailable" }
$runner = [System.Diagnostics.Process]::Start($start)
try {
    $stdoutTask = $runner.StandardOutput.ReadToEndAsync()
    $stderrTask = $runner.StandardError.ReadToEndAsync()
    $runner.WaitForExit()
    Write-Output $stdoutTask.GetAwaiter().GetResult()
    $diagnostics = $stderrTask.GetAwaiter().GetResult()
    if ($diagnostics) { Write-Output $diagnostics }
    if ($runner.ExitCode -ne 0) { throw "R test process exited with code $($runner.ExitCode)" }
} finally {
    $runner.Dispose()
}
Write-Output 'R test process exited cleanly.'
