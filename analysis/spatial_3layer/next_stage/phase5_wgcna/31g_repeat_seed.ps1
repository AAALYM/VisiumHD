param(
    [Parameter(Mandatory = $true)][string]$PrivateRoot,
    [Parameter(Mandatory = $true)][string]$Phase4Root,
    [Parameter(Mandatory = $true)][string]$PythonExe,
    [Parameter(Mandatory = $true)][string]$RLauncher,
    [switch]$WaitForPreservation,
    [switch]$PlanOnly
)

# --- Resolve inputs; reuse the checked-in algorithms and existing environments ---
$ErrorActionPreference = 'Stop'
$PrivateRoot = (Resolve-Path -LiteralPath $PrivateRoot).Path
$Phase4Root = (Resolve-Path -LiteralPath $Phase4Root).Path
foreach ($path in @($PythonExe, $RLauncher)) {
    if (-not (Test-Path -LiteralPath $path -PathType Leaf)) { throw "Missing executable: $path" }
}
$references = foreach ($lineage in @('malignant', 'myeloid')) {
    Get-ChildItem -LiteralPath (Join-Path $PrivateRoot ($lineage + '_all')) -Directory -Filter 'holdout_*_size25'
}
if ($references.Count -ne 12) { throw 'Expected the task-defined six reference folds per lineage.' }

# --- Avoid competing with the live official permutation queue ---
if ($WaitForPreservation -and -not $PlanOnly) {
    do {
        $pending = @($references | Where-Object {
            $qc = Join-Path $_.FullName 'preservation/preservation_qc.csv'
            if (-not (Test-Path -LiteralPath $qc)) { return $true }
            return (Import-Csv -LiteralPath $qc | Select-Object -First 1).status -notin @('ok', 'no_non_grey_modules')
        })
        if ($pending.Count) { Start-Sleep -Seconds 15 }
    } while ($pending.Count)
}

# --- Repeat each fold with the next integer seed; this is a computational replicate ---
# The baseline seed and size come from each frozen reference design. Adding one only
# changes the reproducible random stream; it is not a biological threshold or tuning.
# All detection, support and network parameters stay in 29_metacells.py/30_wgcna.R
# and originate from README.md and PHASE5_TASKS.md.
foreach ($reference in $references) {
    $design = Import-Csv -LiteralPath (Join-Path $reference.FullName 'design.csv') | Select-Object -First 1
    $lineage = if ($reference.Parent.Name -eq 'malignant_all') { 'malignant' } else { 'myeloid' }
    $seed = [int]$design.seed + 1
    $out = Join-Path (Join-Path (Join-Path $PrivateRoot 'seed_repeats') $lineage) $reference.Name
    $matrix = Join-Path (Join-Path $Phase4Root $lineage) 'retain_any_2.h5ad'
    $network = Join-Path $out 'network_centered'
    $scores = Join-Path $out 'scores_centered'
    $alignment = Join-Path $out 'seed_alignment'
    if (-not (Test-Path -LiteralPath $matrix)) { throw "Missing Phase4 matrix: $matrix" }
    if ($PlanOnly) {
        Write-Output "Repeat plan: $lineage/$($reference.Name), seed=$seed, size=$($design.size)"
        continue
    }

    # New metacells repeat training-only gene selection; heldout data remain excluded.
    if (-not (Test-Path -LiteralPath $out)) {
        & $PythonExe (Join-Path $PSScriptRoot '29_metacells.py') --matrix $matrix --out $out --holdout $design.holdout --size $design.size --seed $seed
        if ($LASTEXITCODE -ne 0) { throw 'Repeat metacell construction failed.' }
    } elseif (-not (Test-Path -LiteralPath (Join-Path $out 'design.csv'))) {
        throw "Partial repeat metacell output requires inspection: $out"
    }

    # Power selection and module discovery are performed only on repeat training rows.
    if (-not (Test-Path -LiteralPath (Join-Path $network 'module_status.csv'))) {
        & $RLauncher (Join-Path $PSScriptRoot '30_wgcna.R') $out $network fit
        if ($LASTEXITCODE -ne 0) { throw 'Repeat WGCNA fit failed.' }
    }
    $status = Import-Csv -LiteralPath (Join-Path $network 'module_status.csv') | Select-Object -First 1
    if ([int]$status.n_modules -gt 0 -and -not (Test-Path -LiteralPath (Join-Path $scores 'scores.local.parquet'))) {
        & $PythonExe (Join-Path $PSScriptRoot '31_project_modules.py') --matrix $matrix --network $network --out $scores
        if ($LASTEXITCODE -ne 0) { throw 'Repeat fixed-loading projection failed.' }
    }

    # Match full module gene sets; compare signed scores separately within sections.
    if (-not (Test-Path -LiteralPath $alignment)) {
        $extra = @()
        $refScores = Join-Path $reference.FullName 'scores_centered/scores.local.parquet'
        if ((Test-Path -LiteralPath $refScores) -and (Test-Path -LiteralPath (Join-Path $scores 'scores.local.parquet'))) {
            $extra = @('--reference-scores', $refScores, '--alternative-scores', (Join-Path $scores 'scores.local.parquet'))
        }
        & $PythonExe (Join-Path $PSScriptRoot '31d_align_modules.py') --reference-network (Join-Path $reference.FullName 'network_centered') --alternative-network $network --out $alignment @extra
        if ($LASTEXITCODE -ne 0) { throw 'Repeat module alignment failed.' }
    }
    Write-Output "Resolved repeat-seed fold: $lineage/$($reference.Name)"
}
