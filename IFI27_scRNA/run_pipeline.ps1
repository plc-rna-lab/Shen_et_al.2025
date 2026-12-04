param(
    [string]$PythonExe = 'python',
    [string]$RscriptExe = 'Rscript',
    [string]$H5adPath = 'data/raw/GSE174188.h5ad',
    [string]$OutputDir = "results/run_$(Get-Date -Format 'yyyyMMdd_HHmmss')"
)

$ErrorActionPreference = 'Stop'
$Root = $PSScriptRoot
Set-Location -LiteralPath $Root

foreach ($program in @($PythonExe, $RscriptExe)) {
    if (-not (Get-Command $program -ErrorAction SilentlyContinue)) {
        throw "Cannot find '$program'. Install it or pass its executable path."
    }
}
if (-not (Test-Path -LiteralPath $H5adPath -PathType Leaf)) {
    throw "H5AD not found at the package-relative path '$H5adPath'. Run download_dataset.py first."
}
if (-not (Test-Path -LiteralPath 'data/Hallmark_IFN_alpha_genes.txt' -PathType Leaf)) {
    throw 'The Hallmark gene list is missing from data/.'
}

$OutputDir = [System.IO.Path]::GetFullPath((Join-Path $Root $OutputDir))
if (Test-Path -LiteralPath $OutputDir) {
    if (@(Get-ChildItem -LiteralPath $OutputDir -Force).Count -gt 0) {
        throw "Output directory is not empty; choose a new relative output directory."
    }
}
$RawDir = Join-Path $OutputDir 'raw_pseudobulk'
$NormDir = Join-Path $OutputDir 'normalized'
$PlotDir = Join-Path $OutputDir 'plots'
$OutputRelative = [System.IO.Path]::GetRelativePath($Root, $OutputDir)
$RawRelative = Join-Path $OutputRelative 'raw_pseudobulk'
$NormRelative = Join-Path $OutputRelative 'normalized'
$PlotRelative = Join-Path $OutputRelative 'plots'
$Builder = Join-Path $Root 'build_pseudobulk_from_h5ad.py'
$Normalizer = Join-Path $Root 'normalize_pseudobulk.R'
$Analysis = Join-Path $Root 'analyze_expression.R'
$GeneSet = Join-Path $Root 'data/Hallmark_IFN_alpha_genes.txt'

$PythonCommand = Get-Command $PythonExe
$PythonPath = $PythonCommand.Source
if (-not $PythonPath) { $PythonPath = $PythonExe }
$env:RETICULATE_PYTHON = $PythonPath

& $PythonExe -c "import anndata, numpy, pandas, scipy"
if ($LASTEXITCODE -ne 0) { throw 'Install Python dependencies listed in requirements.txt.' }
& $RscriptExe --vanilla -e "if (!requireNamespace('edgeR', quietly=TRUE) || !requireNamespace('reticulate', quietly=TRUE)) quit(status=9)"
if ($LASTEXITCODE -ne 0) { throw 'Install the R packages edgeR and reticulate before running.' }

New-Item -ItemType Directory -Path $OutputDir -Force | Out-Null
Write-Host 'Step 1/3: summing raw counts by donor, disease state, and cell type...'
& $PythonExe $Builder --h5ad $H5adPath --output-dir $RawRelative
if ($LASTEXITCODE -ne 0) { throw "Pseudobulk construction failed ($LASTEXITCODE)." }

Write-Host 'Step 2/3: aggregating disease states and normalizing with edgeR TMM...'
& $RscriptExe --vanilla $Normalizer --pseudobulk-dir $RawRelative --output-dir $NormRelative
if ($LASTEXITCODE -ne 0) { throw "Normalization failed ($LASTEXITCODE)." }

Write-Host 'Step 3/3: calculating scores, ancestry models, plots, and result tables...'
& $RscriptExe --vanilla $Analysis `
    --expression-file (Join-Path $NormRelative 'donor_celltype_TMM_log2CPM.csv') `
    --metadata-file (Join-Path $NormRelative 'donor_celltype_metadata.csv') `
    --genes-file 'data/Hallmark_IFN_alpha_genes.txt' --output-dir $PlotRelative
if ($LASTEXITCODE -ne 0) { throw "Analysis and plotting failed ($LASTEXITCODE)." }

$expected = @(
    'ifn_pc1_by_ancestry.pdf', 'ifn_pc1_by_ancestry.png',
    'ifi27_excess_by_ancestry.pdf', 'ifi27_excess_by_ancestry.png',
    'healthy_hallmark_excess_rank.pdf', 'healthy_hallmark_excess_rank.png'
)
$missing = @($expected | Where-Object { -not (Test-Path -LiteralPath (Join-Path $PlotDir $_) -PathType Leaf) })
if ($missing.Count) { throw "Expected output file(s) missing: $($missing -join ', ')" }

$h5adRelative = Resolve-Path -LiteralPath $H5adPath -Relative
$pythonVersion = (& $PythonExe -c "import platform; print(platform.python_version())").Trim()
$rVersion = (& $RscriptExe --vanilla -e "cat(R.version.string)").Trim()
@(
    'Raw H5AD -> raw pseudobulk -> donor-level aggregation -> TMM/log2CPM -> statistical analysis and plots.',
    "Input data: $h5adRelative",
    "Output directory: $OutputRelative",
    "Python: $pythonVersion",
    "R: $rVersion",
    "Completed: $(Get-Date -Format 'yyyy-MM-dd HH:mm:ss K')"
) | Set-Content -LiteralPath (Join-Path $OutputDir 'workflow_complete.txt') -Encoding UTF8

Write-Host "Workflow completed. Outputs: $OutputRelative"
