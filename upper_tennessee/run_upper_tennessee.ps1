# Upper Tennessee DEM tiling: tile scheme, tiles with rasterio and terrio, comparison.
#
#   .\run_upper_tennessee.ps1 -Product 4ft            4 ft tiles, plain cut of the 4 ft DEM
#   .\run_upper_tennessee.ps1 -Product 100ft          100 ft tiles down-sampled from the 4 ft DEM
#   .\run_upper_tennessee.ps1 -Product 96ft           96 ft tiles down-sampled from the 4 ft DEM
#   .\run_upper_tennessee.ps1 -Product 100ft-from-v3  100 ft tiles re-gridded from the 100 ft v3 DEM
#
# Inputs and outputs are in $Root, outside the repository. The zipped DEM is extracted to
# $Root\work and the extracted copy is deleted at the end, unless -KeepInput is given.
# Requirements: the dem-tiling conda environment (environment.yml).

param(
    [ValidateSet("4ft", "100ft", "96ft", "100ft-from-v3")] [string] $Product = "4ft",
    [string] $Root = "F:\DEM Tiling",
    [int] $Workers = 6,
    [switch] $KeepInput
)
$ErrorActionPreference = "Stop"
$Repo    = Split-Path $PSScriptRoot -Parent
$Tiles   = Join-Path $Repo "ffrd-grid-tiling\tiles.py"
$Scripts = Join-Path $Repo "scripts"
$Conus   = Join-Path $Repo "ffrd-grid-tiling\schemes"
$Units   = Join-Path $Root "hydraulic model units\Upper_Tennessee_MUs.shp"
$Results = Join-Path $Root "Results"
$Basin   = "upper-tennessee"

# Source DEMs (zipped) and their extracted names
$Dem4  = @{ Zip = "DEM_4FT.zip"; Tif = "UpperTN_4FT.tif"; Work = "4ft_input" }
$Dem100 = @{ Zip = "UpperTN_HUC4_100ft_v3.tif.zip"; Tif = "UpperTN_HUC4_100ft_v3.tif"; Work = "100ft_input" }

# Tile sizes: 98,304 ft (4 ft) and 196,608 ft (96 ft) are the repository's schemes. At 100 ft
# tiles.py needs a multiple of 51,200 ft (512 cells); 204,800 ft is nearest to 196,608 ft.
$Settings = @{
    "4ft"           = @{ Source = $Dem4;   Size = 98304;  Res = 4;   Scheme = "upper-tennessee_hydraulics-tiles_98304ft_4ft_res.parquet"
                         Conus = "$Conus\hydraulics-tiles_98304ft_4ft_res.parquet" }
    "100ft"         = @{ Source = $Dem4;   Size = 204800; Res = 100; Scheme = "upper-tennessee_hydrology-tiles_204800ft_100ft_res.parquet"; Conus = $null }
    "96ft"          = @{ Source = $Dem4;   Size = 196608; Res = 96;  Scheme = "upper-tennessee_hydrology-tiles_196608ft_96ft_res.parquet"
                         Conus = "$Conus\hydrology-tiles_196608ft_96ft_res.parquet" }
    "100ft-from-v3" = @{ Source = $Dem100; Size = 204800; Res = 100; Scheme = "upper-tennessee_hydrology-tiles_204800ft_100ft_res.parquet"; Conus = $null }
}[$Product]

# A system GDAL on PATH clashes with the GDAL DLLs in conda.
$env:PATH = ($env:PATH -split ';' | Where-Object { $_ -notmatch 'Program Files\\GDAL' }) -join ';'
$conda = Join-Path $env:LOCALAPPDATA "miniconda3\Scripts\conda.exe"
function Run-Py { & $conda run --no-capture-output -n dem-tiling python @args; if ($LASTEXITCODE -ne 0) { throw "failed: $args" } }

# 1. Tile scheme with the unmodified ffrd-grid-tiling tiles.py. The model units are in
#    US survey feet; tiles.py reprojects them to the SOP projection (international feet).
$Scheme = Join-Path $Results "schemes\$($Settings.Scheme)"
Run-Py $Tiles --boundary $Units --tile-size $Settings.Size --resolution $Settings.Res --buffer-miles 10 --out $Scheme

# 2. Extract the source DEM (temporary copy)
$Work = Join-Path $Root "work\$($Settings.Source.Work)"
$Dem  = Join-Path $Work $Settings.Source.Tif
if (-not (Test-Path $Dem)) {
    New-Item -ItemType Directory -Force $Work | Out-Null
    Add-Type -AssemblyName System.IO.Compression.FileSystem
    $zip = [IO.Compression.ZipFile]::OpenRead((Join-Path $Root "DEMs\$($Settings.Source.Zip)"))
    foreach ($e in $zip.Entries) {
        if ($e.Name -like "*.tif" -or $e.Name -like "*.aux.xml") {
            [IO.Compression.ZipFileExtensions]::ExtractToFile($e, (Join-Path $Work $e.Name), $true)
        }
    }
    $zip.Dispose()
}

# 3. Tiles with both methods
foreach ($m in "rasterio", "terrio") {
    Run-Py "$Scripts\tile_dem_$m.py" --dem $Dem --scheme $Scheme --out-dir "$Results\$m\$Product" `
        --basin $Basin --workers $Workers
}

# 4. Accuracy, format and timing comparison
$cmp = @("$Scripts\compare_tiles.py", "--dem", $Dem, "--scheme", $Scheme,
         "--rasterio-dir", "$Results\rasterio\$Product", "--terrio-dir", "$Results\terrio\$Product",
         "--out-dir", "$Results\comparison", "--name", "${Basin}_$Product", "--workers", $Workers)
if ($Settings.Conus) { $cmp += @("--conus-scheme", $Settings.Conus) }
Run-Py @cmp

# 5. Remove the extracted DEM
if (-not $KeepInput) { Remove-Item -Recurse -Force $Work }
