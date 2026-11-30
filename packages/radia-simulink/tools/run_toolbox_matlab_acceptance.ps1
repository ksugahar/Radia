param(
    [Parameter(Mandatory)][string] $Scratch,
    [Parameter(Mandatory)][string] $Matlab,
    [Parameter(Mandatory)][string] $Archive,
    [Parameter(Mandatory)][ValidatePattern('^[0-9a-f]{64}$')][string] $ExpectedHash,
    [string] $NativeRuntime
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
$matlabBin = Split-Path -Parent $Matlab
$pathEntries = @($matlabBin, (Join-Path $matlabBin 'win64'), (Join-Path $env:SystemRoot 'System32'))
if ($NativeRuntime) {
    $NativeRuntime = (Resolve-Path -LiteralPath $NativeRuntime).Path
    if (@(Get-ChildItem -LiteralPath $NativeRuntime -Force | Where-Object {
        $_.PSIsContainer -or $_.Name -notmatch '^(mkl.*|libiomp5md|tbb.*)\.dll$'
    }).Count -ne 0) { throw 'Native runtime sidecar contains an unexpected member.' }
    $pathEntries = @($NativeRuntime) + $pathEntries
}
$validation = (Resolve-Path (Join-Path $PSScriptRoot '../../../validation_test/radia_simulink')).Path
$icValidation = (Resolve-Path (Join-Path $PSScriptRoot '../../../validation_test/ic_cuda')).Path
$consumer = "addpath(getenv('RADIA_TOOLBOX_TOOLS'),getenv('RADIA_TOOLBOX_VALIDATION'),getenv('RADIA_TOOLBOX_IC_VALIDATION')); checkToolboxLifecycle(getenv('RADIA_TOOLBOX_ARCHIVE'),getenv('RADIA_TOOLBOX_STAGE'),getenv('RADIA_TOOLBOX_LIFECYCLE'),getenv('RADIA_TOOLBOX_EXPECTED_HASH'),getenv('RADIA_TOOLBOX_ORACLE'),getenv('RADIA_TOOLBOX_BACKEND'));"
foreach ($backend in @('cpu', 'gpu')) {
    $info = [Diagnostics.ProcessStartInfo]::new()
    $info.FileName = $Matlab
    $info.WorkingDirectory = $Scratch
    $info.UseShellExecute = $false
    $info.ArgumentList.Add('-batch')
    $info.ArgumentList.Add($consumer)
    foreach ($name in @('PYTHONHOME', 'PYTHONPATH', 'VIRTUAL_ENV', 'CONDA_PREFIX', 'RADIA_PYTHON_EXECUTABLE')) {
        [void]$info.Environment.Remove($name)
    }
    $values = @{
        PATH = $pathEntries -join ';'
        OMP_NUM_THREADS = '1'
        MKL_NUM_THREADS = '1'
        OPENBLAS_NUM_THREADS = '1'
        RADIA_TOOLBOX_TOOLS = $PSScriptRoot
        RADIA_TOOLBOX_VALIDATION = $validation
        RADIA_TOOLBOX_IC_VALIDATION = $icValidation
        RADIA_TOOLBOX_ARCHIVE = $Archive
        RADIA_TOOLBOX_EXPECTED_HASH = $ExpectedHash
        RADIA_TOOLBOX_BACKEND = $backend
        RADIA_TOOLBOX_STAGE = Join-Path $Scratch 'stage'
        RADIA_TOOLBOX_ORACLE = Join-Path $Scratch 'cpu-field-oracle.json'
        RADIA_TOOLBOX_IC_ORACLE = Join-Path $Scratch 'ic-oracle.json'
        RADIA_TOOLBOX_FLD_ORACLE = Join-Path $Scratch 'fld-oracle.json'
        RADIA_TOOLBOX_FLD_INPUTS = Join-Path $Scratch 'fld-inputs'
        RADIA_TOOLBOX_PYTHON_ENVIRONMENT = Join-Path $Scratch "python-environment-$backend.json"
        RADIA_TOOLBOX_LIFECYCLE = Join-Path $Scratch "lifecycle-$backend.json"
    }
    foreach ($entry in $values.GetEnumerator()) { $info.Environment[$entry.Key] = $entry.Value }
    $process = [Diagnostics.Process]::Start($info)
    try {
        $process.WaitForExit()
        if ($process.ExitCode -ne 0) { throw "MATLAB $backend acceptance failed ($($process.ExitCode))." }
    } finally {
        $process.Dispose()
    }
}
