param(
    [Parameter(Mandatory)][string] $Receipt,
    [Parameter(Mandatory)][string] $Scratch,
    [Parameter(Mandatory)][string] $Matlab
)
$ErrorActionPreference = 'Stop'
function Invoke-OwnedChild {
    param([string] $Executable, [string[]] $Arguments, [string] $MatlabPath, [switch] $NoPython)
    $info = [Diagnostics.ProcessStartInfo]::new()
    $info.FileName = $Executable
    $info.WorkingDirectory = $Scratch
    $info.UseShellExecute = $false
    foreach ($argument in $Arguments) { $info.ArgumentList.Add($argument) }
    foreach ($name in @('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS')) {
        $info.Environment[$name] = '1'
    }
    $info.Environment['PYTEST_ADDOPTS'] = '--basetemp=' + (Join-Path $Scratch 'pytest')
    if ($NoPython) {
        $info.Environment['PATH'] = $MatlabPath
        foreach ($name in @('PYTHONHOME', 'PYTHONPATH', 'VIRTUAL_ENV', 'CONDA_PREFIX',
                            'RADIA_PYTHON_EXECUTABLE')) {
            [void]$info.Environment.Remove($name)
        }
    } elseif ($MatlabPath) {
        $info.Environment['PATH'] = "$MatlabPath;$env:PATH"
    }
    $process = [Diagnostics.Process]::Start($info)
    try {
        $process.WaitForExit()
        if ($process.ExitCode -ne 0) { throw "Child failed ($($process.ExitCode)): $Executable" }
    } finally {
        $process.Dispose()
    }
}

if ($Scratch -notmatch '^[A-Za-z]:[\\/]' -or
    (Get-PSDrive -Name $Scratch.Substring(0,1)).DisplayRoot) {
    throw 'The A100 pytest base and child working directory must be on local disk.'
}
$inputRoot = Split-Path -Parent $Receipt
$lock = Join-Path $inputRoot 'oracle-requirements.txt'
$manifest = Get-Content -Raw -LiteralPath $Receipt | ConvertFrom-Json
if ($manifest.oracle_lock_sha256 -cne (Get-FileHash -LiteralPath $lock).Hash.ToLowerInvariant()) {
    throw 'Python oracle lock hash mismatch.'
}
$sdkReceipt = Join-Path $inputRoot 'release-sdk-receipt.json'
$sdkHash = (Get-FileHash -LiteralPath $sdkReceipt).Hash.ToLowerInvariant()
if ($manifest.release_sdk_receipt_sha256 -cne $sdkHash) {
    throw 'Release SDK receipt hash mismatch.'
}
[IO.File]::WriteAllText((Join-Path $Scratch 'release-sdk-receipt.sha256'), $sdkHash + "`n")
$wheelhouse = Join-Path $inputRoot 'wheelhouse'
$bootstrap = (Get-Command python -CommandType Application | Select-Object -First 1).Source
$venv = Join-Path $Scratch 'oracle'
Invoke-OwnedChild $bootstrap @('-m', 'venv', $venv)
$python = Join-Path $venv 'Scripts/python.exe'
$installReport = Join-Path $Scratch 'oracle-install.json'
Invoke-OwnedChild $python @('-I', '-m', 'pip', 'install', '--no-index', '--only-binary=:all:',
    '--require-hashes', '--report', $installReport, '--find-links', $wheelhouse, '-r', $lock)
$installed = (Get-Content -Raw -LiteralPath $installReport | ConvertFrom-Json).install
$logicalLock = (Get-Content -Raw -LiteralPath $lock) -replace '\\[ \t]*\r?\n', ' '
$versions = @{}
$oracleWheels = [ordered]@{}
foreach ($name in @('radia', 'ngsolve-radia', 'netgen-mesher-radia')) {
    $pattern = '(?im)^\s*' + ($name -replace '-', '[-_.]') + '==([^\s;]+)[ \t]+--hash=sha256:([0-9a-f]{64})[ \t]*(?:#.*)?\r?$'
    $pins = [regex]::Matches($logicalLock, $pattern)
    if ($pins.Count -ne 1) { throw "Expected one version and one wheel hash for $name in $lock." }
    $version = $pins[0].Groups[1].Value
    $hash = $pins[0].Groups[2].Value.ToLowerInvariant()
    $entry = @($installed | Where-Object { ($_.metadata.name -replace '[-_.]+', '-') -eq $name })
    if ($entry.Count -ne 1 -or $entry[0].metadata.version -cne $version -or
        $entry[0].download_info.archive_info.hashes.sha256 -cne $hash) {
        throw "Installed wheel identity mismatch: $name."
    }
    $versions[$name] = $version
    $oracleWheels[$name] = @{version=$version; sha256=$hash}
}
Invoke-OwnedChild $python @('-I', '-m', 'pip', 'check')
Invoke-OwnedChild $python @('-I', '-c', 'import importlib.metadata as m, sys, radia._radia_pybind; assert all(m.version(n) == v for n, v in zip(sys.argv[1::2], sys.argv[2::2], strict=True))',
    'radia', $versions['radia'], 'ngsolve-radia', $versions['ngsolve-radia'], 'netgen-mesher-radia', $versions['netgen-mesher-radia'])
$mkl = Join-Path $venv 'Library/bin'
if (!(Test-Path -LiteralPath (Join-Path $mkl 'mkl_rt.3.dll') -PathType Leaf)) {
    throw 'Expected MKL runtime in the isolated oracle environment.'
}
$identity = Join-Path $Scratch 'oracle-identity.json'
[IO.File]::WriteAllText($identity, (ConvertTo-Json -InputObject $oracleWheels -Depth 4) + "`n")
# Supply native DLLs without adding an interpreter or wheel environment to MATLAB's PATH.
$native = Join-Path $Scratch 'native-runtime'
New-Item -ItemType Directory -Path $native | Out-Null
Get-ChildItem -LiteralPath $mkl -File | Where-Object {
    $_.Name -match '^(mkl.*|libiomp5md|tbb.*)\.dll$'
} | Copy-Item -Destination $native
$matlabBin = Split-Path -Parent $Matlab
$consumerPath = (@($native, $matlabBin, (Join-Path $matlabBin 'win64'),
    (Join-Path $env:SystemRoot 'System32')) -join ';')
$env:RADIA_TOOLBOX_IC_ORACLE = Join-Path $Scratch 'ic-oracle.json'
$env:RADIA_TOOLBOX_ORACLE = Join-Path $Scratch 'cpu-field-oracle.json'
Invoke-OwnedChild $python @('-I', (Join-Path $PSScriptRoot 'toolbox_field_oracle.py'), $env:RADIA_TOOLBOX_ORACLE, $env:RADIA_TOOLBOX_IC_ORACLE)
$acceptance = Join-Path $PSScriptRoot 'toolbox_acceptance.py'
$env:RADIA_TOOLBOX_FLD_ORACLE = Join-Path $Scratch 'fld-oracle.json'
$env:RADIA_TOOLBOX_FLD_INPUTS = Join-Path $Scratch 'fld-inputs'
Invoke-OwnedChild $python @('-I', $acceptance, 'prepare', (Join-Path $inputRoot 'fld-fixtures'), $Scratch)
$producer = "addpath(getenv('RADIA_TOOLBOX_TOOLS')); packageToolboxCandidate(getenv('RADIA_TOOLBOX_STAGE'),getenv('RADIA_TOOLBOX_ARCHIVE'));"
Invoke-OwnedChild $Matlab @('-batch', $producer) $mkl
Invoke-OwnedChild $python @('-I', (Join-Path $PSScriptRoot 'scan_private_paths.py'), $env:RADIA_TOOLBOX_ARCHIVE)
$env:RADIA_TOOLBOX_EXPECTED_HASH = (Get-FileHash -LiteralPath $env:RADIA_TOOLBOX_ARCHIVE).Hash.ToLowerInvariant()
$seal = Join-Path $Scratch 'toolbox.sha256'
[IO.File]::WriteAllText($seal, $env:RADIA_TOOLBOX_EXPECTED_HASH + "`n")
$env:RADIA_TOOLBOX_VALIDATION = (Resolve-Path (Join-Path $PSScriptRoot '../../../validation_test/radia_simulink')).Path
$env:RADIA_TOOLBOX_IC_VALIDATION = (Resolve-Path (Join-Path $PSScriptRoot '../../../validation_test/ic_cuda')).Path
$consumer = "addpath(getenv('RADIA_TOOLBOX_TOOLS'),getenv('RADIA_TOOLBOX_VALIDATION'),getenv('RADIA_TOOLBOX_IC_VALIDATION')); checkToolboxLifecycle(getenv('RADIA_TOOLBOX_ARCHIVE'),getenv('RADIA_TOOLBOX_STAGE'),getenv('RADIA_TOOLBOX_LIFECYCLE'),getenv('RADIA_TOOLBOX_EXPECTED_HASH'),getenv('RADIA_TOOLBOX_ORACLE'),getenv('RADIA_TOOLBOX_BACKEND'));"
foreach ($backend in @('cpu', 'gpu')) {
    $env:RADIA_TOOLBOX_BACKEND = $backend
    $env:RADIA_TOOLBOX_PYTHON_ENVIRONMENT = Join-Path $Scratch "python-environment-$backend.json"
    $env:RADIA_TOOLBOX_LIFECYCLE = Join-Path $Scratch "lifecycle-$backend.json"
    Invoke-OwnedChild $Matlab @('-batch', $consumer) $consumerPath -NoPython
}

Invoke-OwnedChild $python @('-I', $acceptance, 'seal', $Scratch, $env:RADIA_TOOLBOX_ARCHIVE,
    $env:GITHUB_RUN_ID, $env:GITHUB_RUN_ATTEMPT)
