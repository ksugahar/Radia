param(
    [Parameter(Mandatory)][string]$Python,
    [Parameter(Mandatory)][string]$WorkDirectory,
    [Parameter(Mandatory)][string]$Destination,
    [string]$CubitSdkRoot,
    [string]$NanobindCMakeDir,
    [ValidateRange(1, 4)][int]$Parallel = 4
)
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $true
$version = '2026.12+78401'
$work = New-Item -ItemType Directory -Force -Path $WorkDirectory
$parts = @('include\cubit\*', 'include\util\*', 'include\cgmcore\*',
    'lib\cubiti19.lib', 'lib\cubit_util.lib', 'lib\cubit_cgmcore.lib')
if ($CubitSdkRoot) {
    $sdk = (Resolve-Path -LiteralPath $CubitSdkRoot).Path
} else {
    $sha = 'a312f492e4584fa059d73b5acd1becc637bf2d2df262c6ffb0458c6afb1772e9'
    $url = 'https://f002.backblazeb2.com/file/cubit-downloads/Coreform-Cubit/Releases/Windows/Coreform-Cubit-2026.12%2B78401-Win64.exe'
    $installer = Join-Path $work 'Coreform-Cubit-2026.12-Win64.exe'
    if (-not (Test-Path -LiteralPath $installer -PathType Leaf)) {
        curl.exe --fail --location --retry 2 --output "$installer.partial" $url
        Move-Item -LiteralPath "$installer.partial" -Destination $installer
    }
    if ((Get-FileHash -Algorithm SHA256 -LiteralPath $installer).Hash -ne $sha) {
        throw 'Coreform Cubit installer SHA-256 mismatch'
    }
    $sdk = Join-Path $work 'sdk'
    $extractor = Get-Command 7z.exe -ErrorAction Stop
    $payload = "Coreform-Cubit-$version-Win64.7z"
    & $extractor.Source x $installer "-o$work" -y $payload
    & $extractor.Source x (Join-Path $work $payload) "-o$sdk" -y 'BUILD_INFO' @parts
}
$manifest = Join-Path $sdk 'BUILD_INFO'
if (-not (Test-Path -LiteralPath $manifest -PathType Leaf) -or
    (Get-Content -LiteralPath $manifest) -cnotcontains "version=$version") {
    throw "Expected Coreform Cubit $version in $manifest"
}
$required = @('include/cubit/CubitInterface.hpp', 'include/util/CubitVector.hpp',
    'include/cgmcore/RefFace.hpp', 'lib/cubiti19.lib', 'lib/cubit_util.lib', 'lib/cubit_cgmcore.lib')
foreach ($file in $required) {
    if (-not (Test-Path -LiteralPath (Join-Path $sdk $file) -PathType Leaf)) {
        throw "Missing Cubit SDK file: $file under $sdk"
    }
}
$include = (& $Python -I -c 'from pathlib import Path; import netgen; p=Path(netgen.__file__).parent/"include"; assert (p/"meshing/native_geometry_callbacks.hpp").is_file(); print(p)').Trim()
$build = Join-Path $work 'build'
if (-not $NanobindCMakeDir) {
    $NanobindCMakeDir = (& $Python -I -m nanobind --cmake_dir).Trim()
}
$options = @("-DCUBIT_SDK_ROOT=$sdk", "-DNETGEN_INCLUDE_ROOT=$include", "-Dnanobind_DIR=$NanobindCMakeDir", "-DPython_EXECUTABLE=$Python")
cmake --fresh -S (Join-Path $PSScriptRoot '../src/cubit_to_netgen') -B $build -G 'Visual Studio 17 2022' -A x64 -T 'version=14.44' @options
cmake --build $build --config Release --parallel $Parallel
cmake --install $build --config Release --prefix $Destination
$module = @(Get-ChildItem -LiteralPath $Destination -Filter '_cubit_evaluator.cp312-win_amd64.pyd')
if ($module.Count -ne 1) { throw 'Expected one Windows CPython 3.12 evaluator' }
Get-FileHash -Algorithm SHA256 -LiteralPath $module[0].FullName
