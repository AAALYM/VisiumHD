param(
    [Parameter(Mandatory = $true)][string]$PrivateRoot,
    [Parameter(Mandatory = $true)][string]$Phase4Root,
    [Parameter(Mandatory = $true)][string]$PythonExe,
    [Parameter(Mandatory = $true)][string]$RLauncher,
    [switch]$WaitForSeedRepeat,
    [switch]$PlanOnly
)

# --- Reuse the task-defined six size-25 reference folds per lineage ---
$ErrorActionPreference = 'Stop'
$PrivateRoot = (Resolve-Path -LiteralPath $PrivateRoot).Path
$Phase4Root = (Resolve-Path -LiteralPath $Phase4Root).Path
$references = foreach ($lineage in @('malignant', 'myeloid')) {
    Get-ChildItem -LiteralPath (Join-Path $PrivateRoot ($lineage + '_all')) -Directory -Filter 'holdout_*_size25'
}
if ($references.Count -ne 12) { throw 'Expected six reference folds per lineage.' }
foreach ($path in @($PythonExe, $RLauncher)) {
    if (-not (Test-Path -LiteralPath $path -PathType Leaf)) { throw "Missing executable: $path" }
}

# --- Wait for the preceding seed queue rather than competing for memory/CPU ---
if ($WaitForSeedRepeat -and -not $PlanOnly) {
    do {
        $pending = @($references | Where-Object {
            $lineage = if ($_.Parent.Name -eq 'malignant_all') { 'malignant' } else { 'myeloid' }
            $repeat = Join-Path (Join-Path (Join-Path $PrivateRoot 'seed_repeats') $lineage) $_.Name
            -not (Test-Path -LiteralPath (Join-Path $repeat 'seed_alignment/alignment_qc.csv'))
        })
        if ($pending.Count) { Start-Sleep -Seconds 15 }
    } while ($pending.Count)
}

# --- Prepare frozen-membership UMI samples, then refit training networks only ---
foreach ($reference in $references) {
    $lineage = if ($reference.Parent.Name -eq 'malignant_all') { 'malignant' } else { 'myeloid' }
    $matrix = Join-Path (Join-Path $Phase4Root $lineage) 'retain_any_2.h5ad'
    $out = Join-Path (Join-Path (Join-Path $PrivateRoot 'depth_sensitivity') $lineage) $reference.Name
    $network = Join-Path $out 'network_centered'
    $alignment = Join-Path $out 'depth_alignment'
    if (-not (Test-Path -LiteralPath $matrix)) { throw "Missing matrix: $matrix" }
    if ($PlanOnly) {
        Write-Output "Depth plan: $lineage/$($reference.Name); fixed membership and training genes"
        continue
    }
    if (-not (Test-Path -LiteralPath $out)) {
        & $PythonExe (Join-Path $PSScriptRoot '31h_depth_metacells.py') --matrix $matrix --reference $reference.FullName --out $out
        if ($LASTEXITCODE -ne 0) { throw 'UMI-depth preparation failed.' }
    } elseif (-not (Test-Path -LiteralPath (Join-Path $out 'depth_design.csv'))) {
        throw "Partial depth output requires inspection: $out"
    }
    if (-not (Test-Path -LiteralPath (Join-Path $network 'module_status.csv'))) {
        & $RLauncher (Join-Path $PSScriptRoot '30_wgcna.R') $out $network fit
        if ($LASTEXITCODE -ne 0) { throw 'Depth WGCNA fit failed.' }
    }

    # One-to-one gene-set alignment uses the same reference cohort and gene universe.
    if (-not (Test-Path -LiteralPath $alignment)) {
        & $PythonExe (Join-Path $PSScriptRoot '31d_align_modules.py') --reference-network (Join-Path $reference.FullName 'network_centered') --alternative-network $network --out $alignment
        if ($LASTEXITCODE -ne 0) { throw 'Depth module alignment failed.' }
    }
    # Signed frozen scores distinguish count thinning from module refitting effects.
    if (-not (Test-Path -LiteralPath (Join-Path $out 'depth_score_agreement.local.csv'))) {
        & $PythonExe (Join-Path $PSScriptRoot '31j_depth_score_agreement.py') --reference $reference.FullName --depth $out
        if ($LASTEXITCODE -ne 0) { throw 'Depth score comparison failed.' }
    }
    Write-Output "Resolved UMI-depth network: $lineage/$($reference.Name)"
}
