param(
    [Parameter(Mandatory = $true)][string]$PrivateRoot,
    [Parameter(Mandatory = $true)][string]$RscriptExe,
    [Parameter(Mandatory = $true)][string]$PreservationScript,
    [string]$WaitForQc
)

# --- Resolve and validate the private Phase 5 input root ---
$PrivateRoot = (Resolve-Path -LiteralPath $PrivateRoot).Path
$PreservationScript = (Resolve-Path -LiteralPath $PreservationScript).Path
if (-not (Test-Path -LiteralPath $RscriptExe -PathType Leaf)) { throw "Rscript executable not found." }

# --- Optionally wait for an already-running preservation fold before starting the queue ---
if ($WaitForQc) {
    while (-not (Test-Path -LiteralPath $WaitForQc -PathType Leaf)) {
        Start-Sleep -Seconds 15
    }
    Write-Output "The active fold has written its QC output; starting the remaining queue."
}

# --- Run each centered size-25 LOSO network once, in a single sequential queue ---
$completed = 0
foreach ($lineage in @('malignant_all', 'myeloid_all')) {
    $lineageRoot = Join-Path $PrivateRoot $lineage
    $folds = Get-ChildItem -LiteralPath $lineageRoot -Directory -Filter 'holdout_*_size25' | Sort-Object Name
    foreach ($fold in $folds) {
        $network = Join-Path $fold.FullName 'network_centered'
        $out = Join-Path $fold.FullName 'preservation'
        $qc = Join-Path $out 'preservation_qc.csv'

        # Skip a fold only after its QC row confirms completion or a task-defined no-module case.
        if (Test-Path -LiteralPath $qc -PathType Leaf) {
            $status = (Import-Csv -LiteralPath $qc | Select-Object -First 1).status
            if ($status -in @('ok', 'no_non_grey_modules')) {
                $completed++
                Write-Output "Preservation fold already resolved ($completed): $lineage"
                continue
            }
        }

        # Run the official WGCNA permutation workflow before moving to the next fold.
        & $RscriptExe $PreservationScript $fold.FullName $network $out
        if ($LASTEXITCODE -ne 0) { throw "WGCNA preservation failed for $lineage; exit code $LASTEXITCODE." }
        $completed++
        Write-Output "Preservation fold completed ($completed): $lineage"
    }
}

# --- Report the number of resolved lineage-fold runs ---
Write-Output "Resolved LOSO preservation runs: $completed"
