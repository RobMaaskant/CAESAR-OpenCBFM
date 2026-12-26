param(
    [string]$MatlabRoot = 'C:\Program Files\MATLAB\R2026b',
    [string]$Compiler = "$env:MW_MINGW64_LOC\bin\g++.exe"
)

$ErrorActionPreference = 'Stop'
if (!(Test-Path $Compiler)) {
    throw 'Set MW_MINGW64_LOC or supply -Compiler with the full path to g++.exe'
}

$env:Path = "$(Split-Path $Compiler);$env:Path"
New-Item -ItemType Directory -Force "$PSScriptRoot/bin" | Out-Null

# Use the MATLAB import libraries shipped for MinGW-w64.
foreach ($target in 'buildmomblock', 'recursivemapping') {
    $files = (Get-ChildItem "$PSScriptRoot/src/$target/*.cpp").FullName
    if ($target -eq 'buildmomblock') {
        $cc = Join-Path (Split-Path $Compiler) 'gcc.exe'
        $object = "$PSScriptRoot/bin/OpenMoM.o"
        & $cc -std=c11 -O3 -c "$PSScriptRoot/src/$target/OpenMoM.c" -o $object
        if ($LASTEXITCODE) { throw 'OpenMoM EFIE compilation failed' }
        $files += $object
    }
    $options = @(
        '-std=c++14'
        '-O2'
        '-static-libgcc'
        '-static-libstdc++'
        "-I$MatlabRoot/extern/include"
    )
    $libraries = @(
        "-L$MatlabRoot/extern/lib/win64/mingw64"
        '-l:libmat.lib'
        '-l:libmx.lib'
        '-l:libmex.lib'
    )

    & $Compiler @options $files @libraries -o "$PSScriptRoot/bin/$($target)_win64.exe" 2>&1 | Out-Host
    if ($LASTEXITCODE) {
        throw "Build failed for $target"
    }
}


# Build the same free-space PEC interface as CompileAll.m.
$api = "$PSScriptRoot/bin/mexapi.o"
$flags = @('-DMATLAB_MEX_FILE', '-DMATLAB_DEFAULT_RELEASE=R2018a', "-I$MatlabRoot/extern/include")
& $cc @flags -c "$MatlabRoot/extern/version/c_mexapi_version.c" -o $api
if ($LASTEXITCODE) { throw 'MEX version compilation failed' }
$mexOptions = @('-std=c++14','-O3','-shared','-static','-static-libgcc','-static-libstdc++')
$mexLibs = @("-L$MatlabRoot/extern/lib/win64/mingw64",'-l:libmex.lib','-l:libmx.lib')
& $Compiler @flags @mexOptions "$PSScriptRoot/src/mex/pecTile.cpp" $api $object @mexLibs -o "$PSScriptRoot/bin/pecTile.mexw64"
if ($LASTEXITCODE) { throw 'PEC interface compilation failed' }
