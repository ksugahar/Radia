param(
    [Parameter(Mandatory)][string] $Scratch,
    [Parameter(Mandatory)][string] $Matlab,
    [Parameter(Mandatory)][string] $Archive,
    [Parameter(Mandatory)][ValidatePattern('^[0-9a-f]{64}$')][string] $ExpectedHash,
    [Parameter(Mandatory)][string] $WheelPython,
    [ValidateSet('cpu','gpu')][string[]] $Backend = @('cpu','gpu')
)
$ErrorActionPreference = 'Stop'
$Scratch = (Resolve-Path -LiteralPath $Scratch).Path
$Matlab = (Resolve-Path -LiteralPath $Matlab).Path
$Archive = (Resolve-Path -LiteralPath $Archive).Path
if ($Scratch.Replace([char]92,'/') -notmatch '^[A-Za-z]:/' -or
    (Get-PSDrive -Name $Scratch.Substring(0,1)).DisplayRoot) {
    throw 'MATLAB acceptance requires a local scratch directory.'
}
if ((Get-FileHash -LiteralPath $Archive).Hash.ToLowerInvariant() -cne $ExpectedHash) {
    throw 'Toolbox hash differs from the verified producer artifact.'
}
foreach ($inputFile in @('oracle-identity.json', 'cpu-field-oracle.json', 'ic-oracle.json',
                         'fld-oracle.json', 'fld-inputs', 'stage/toolbox-manifest.json')) {
    if (!(Test-Path -LiteralPath (Join-Path $Scratch $inputFile))) {
        throw "Missing stored acceptance input: $inputFile"
    }
}
$WheelPython = (Resolve-Path -LiteralPath $WheelPython).Path
$validation = (Resolve-Path (Join-Path $PSScriptRoot '../../../validation_test/radia_simulink')).Path
$icValidation = (Resolve-Path (Join-Path $PSScriptRoot '../../../validation_test/ic_cuda')).Path
$consumer = "addpath(getenv('RADIA_TOOLBOX_TOOLS'),getenv('RADIA_TOOLBOX_VALIDATION'),getenv('RADIA_TOOLBOX_IC_VALIDATION')); checkToolboxLifecycle(getenv('RADIA_TOOLBOX_ARCHIVE'),getenv('RADIA_TOOLBOX_STAGE'),getenv('RADIA_TOOLBOX_LIFECYCLE'),getenv('RADIA_TOOLBOX_EXPECTED_HASH'),getenv('RADIA_TOOLBOX_ORACLE'),getenv('RADIA_TOOLBOX_BACKEND'));"
foreach ($selectedBackend in $Backend) {
    $preferences = Join-Path $Scratch "prefs-$selectedBackend"
    $report = Join-Path $Scratch "lifecycle-$selectedBackend.json"
    if (Test-Path -LiteralPath $report) { throw "Acceptance report already exists: $report" }
    New-Item -ItemType Directory -Path $preferences -Force | Out-Null
    $info = [Diagnostics.ProcessStartInfo]::new()
    $info.FileName = $env:ComSpec
    $info.WorkingDirectory = $Scratch
    $info.UseShellExecute = $false
    $info.Arguments = '/d /c start "" /b /wait /belownormal /affinity FFFF "' +
        $Matlab + '" -wait -batch "eval(getenv(''RADIA_TOOLBOX_CONSUMER''))"'
    $values = @{
        OMP_NUM_THREADS = '16'
        MKL_NUM_THREADS = '16'
        MKL_INTERFACE_LAYER = 'LP64'
        MKL_THREADING_LAYER = 'SEQUENTIAL'
        OPENBLAS_NUM_THREADS = '16'
        CMAKE_BUILD_PARALLEL_LEVEL = '16'
        MATLAB_PREFDIR = $preferences
        RADIA_TOOLBOX_CONSUMER = $consumer
        RADIA_TOOLBOX_WHEEL_PYTHON = $WheelPython
        RADIA_TOOLBOX_TOOLS = $PSScriptRoot
        RADIA_TOOLBOX_VALIDATION = $validation
        RADIA_TOOLBOX_IC_VALIDATION = $icValidation
        RADIA_TOOLBOX_ARCHIVE = $Archive
        RADIA_TOOLBOX_EXPECTED_HASH = $ExpectedHash
        RADIA_TOOLBOX_BACKEND = $selectedBackend
        RADIA_TOOLBOX_STAGE = Join-Path $Scratch 'stage'
        RADIA_TOOLBOX_ORACLE = Join-Path $Scratch 'cpu-field-oracle.json'
        RADIA_TOOLBOX_IC_ORACLE = Join-Path $Scratch 'ic-oracle.json'
        RADIA_TOOLBOX_FLD_ORACLE = Join-Path $Scratch 'fld-oracle.json'
        RADIA_TOOLBOX_FLD_INPUTS = Join-Path $Scratch 'fld-inputs'
        RADIA_TOOLBOX_LIFECYCLE = $report
    }
    foreach ($entry in $values.GetEnumerator()) { $info.Environment[$entry.Key] = $entry.Value }
    $process = [Diagnostics.Process]::Start($info)
    try {
        $process.WaitForExit()
        if ($process.ExitCode -ne 0) { throw "MATLAB $selectedBackend acceptance failed ($($process.ExitCode))." }
        if (!(Test-Path -LiteralPath $report -PathType Leaf)) {
            throw "MATLAB $selectedBackend did not produce its acceptance report."
        }
    } finally {
        $process.Dispose()
    }
}
