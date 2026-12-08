param(
    [Parameter(Mandatory)][string]$Python,
    [Parameter(Mandatory)][string]$WorkDirectory,
    [Parameter(Mandatory)][string]$Destination
)
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $true
$sha = '4bd3ef8e6940c0aa63e462c56633fc9c2fc812361c316bf9c51e824a3bc82093'
$url = 'https://f002.backblazeb2.com/file/cubit-downloads/Coreform-Cubit/Releases/Windows/Coreform-Cubit-2026.8%2B69344-Win64.exe'
$work = New-Item -ItemType Directory -Force -Path $WorkDirectory
$installer = Join-Path $work 'Coreform-Cubit-2026.8-Win64.exe'
if (-not (Test-Path -LiteralPath $installer -PathType Leaf)) {
    curl.exe --fail --location --retry 2 --output "$installer.partial" $url
    Move-Item -LiteralPath "$installer.partial" -Destination $installer
}
if ((Get-FileHash -Algorithm SHA256 -LiteralPath $installer).Hash -ne $sha) {
    throw 'Coreform Cubit installer SHA-256 mismatch'
}
$sdk = Join-Path $work 'sdk'
$extractor = Get-Command 7z.exe -ErrorAction Stop
$parts = @('include\cubit\*', 'include\util\*', 'include\cgmcore\*',
    'lib\cubiti19.lib', 'lib\cubit_util.lib', 'lib\cubit_cgmcore.lib')
& $extractor.Source x $installer "-o$sdk" -y @parts
$include = (& $Python -I -c 'from pathlib import Path; import netgen; p=Path(netgen.__file__).parent/"include"; assert (p/"meshing/native_geometry_callbacks.hpp").is_file(); print(p)').Trim()
$build = Join-Path $work 'build'
$pybind = (& $Python -I -c 'import pybind11; print(pybind11.get_include())').Trim()
$options = @("-DCUBIT_SDK_ROOT=$sdk", "-DNETGEN_INCLUDE_ROOT=$include", "-DPYBIND_INCLUDE_ROOT=$pybind", "-DPython3_EXECUTABLE=$Python")
cmake -S (Join-Path $PSScriptRoot '../src/cubit_to_netgen') -B $build -G 'Visual Studio 17 2022' -A x64 -T 'version=14.44' @options
cmake --build $build --config Release --parallel 4
cmake --install $build --config Release --prefix $Destination
$module = @(Get-ChildItem -LiteralPath $Destination -Filter '_cubit_evaluator.cp312-win_amd64.pyd')
if ($module.Count -ne 1) { throw 'Expected one Windows CPython 3.12 evaluator' }
Get-FileHash -Algorithm SHA256 -LiteralPath $module[0].FullName
