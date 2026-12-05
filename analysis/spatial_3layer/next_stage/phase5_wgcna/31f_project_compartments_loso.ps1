param(
    [Parameter(Mandatory = $true)][string]$PrivateRoot,
    [Parameter(Mandatory = $true)][string]$Phase4Root,
    [Parameter(Mandatory = $true)][string]$PythonExe,
    [Parameter(Mandatory = $true)][string]$ProjectionScript,
    [Parameter(Mandatory = $true)][string]$ComparisonScript
)

# --- Input checks: require the existing Phase 4 matrices and frozen Phase 5 networks ---
$ErrorActionPreference = "Stop"
foreach ($path in @($PrivateRoot, $Phase4Root, $PythonExe, $ProjectionScript, $ComparisonScript)) {
    if (-not (Test-Path -LiteralPath $path)) { throw "Required path is missing: $path" }
}

# --- Fold and expression-compartment design: use only released Phase 4 matrices ---
$folds = @("1A", "1B", "1C", "2A", "2B", "2C")
$lineages = @("malignant", "myeloid")
$compartments = @("retain_any_4", "retain_any_6", "random_any_2", "random_any_4", "random_any_6", "whole", "nuclear")

# --- Sequential frozen-loading projection: no gene selection or network refitting ---
foreach ($lineage in $lineages) {
    foreach ($fold in $folds) {
        $foldName = "holdout_{0}_size25" -f $fold
        $foldRoot = Join-Path (Join-Path $PrivateRoot ("{0}_all" -f $lineage)) $foldName
        $network = Join-Path $foldRoot "network_centered"
        $statusPath = Join-Path $network "module_status.csv"
        if (-not (Test-Path -LiteralPath $statusPath)) {
            Write-Output ("SKIP no frozen network: {0}/{1}" -f $lineage, $fold)
            continue
        }
        $networkStatus = Import-Csv -LiteralPath $statusPath | Select-Object -First 1
        if ([int]$networkStatus.n_modules -eq 0) {
            Write-Output ("SKIP no non-grey modules: {0}/{1}" -f $lineage, $fold)
            continue
        }
        if (-not (Test-Path -LiteralPath (Join-Path $network "loadings.csv"))) {
            Write-Output ("SKIP no frozen loadings: {0}/{1}" -f $lineage, $fold)
            continue
        }

        foreach ($compartment in $compartments) {
            $matrix = Join-Path (Join-Path $Phase4Root $lineage) ("{0}.h5ad" -f $compartment)
            $out = Join-Path $foldRoot ("scores_comp_{0}" -f $compartment)
            $scoreFile = Join-Path $out "scores.local.parquet"
            if (-not (Test-Path -LiteralPath $matrix)) {
                Write-Output ("SKIP missing matrix: {0}/{1}/{2}" -f $lineage, $fold, $compartment)
                continue
            }
            if (Test-Path -LiteralPath $scoreFile) {
                Write-Output ("DONE exists: {0}/{1}/{2}" -f $lineage, $fold, $compartment)
                continue
            }
            if (Test-Path -LiteralPath $out) {
                throw "Partial output folder exists; inspect before resuming: $out"
            }

            Write-Output ("START {0}/{1}/{2} {3}" -f $lineage, $fold, $compartment, (Get-Date -Format o))
            & $PythonExe $ProjectionScript --matrix $matrix --network $network --out $out
            if ($LASTEXITCODE -ne 0 -or -not (Test-Path -LiteralPath $scoreFile)) {
                throw "Projection failed: $lineage/$fold/$compartment (exit $LASTEXITCODE)"
            }
            Write-Output ("DONE {0}/{1}/{2} {3}" -f $lineage, $fold, $compartment, (Get-Date -Format o))
        }

        # --- Paired same-cell comparison against the canonical retained-2um scores ---
        $reference = Join-Path (Join-Path $foldRoot "scores_centered") "scores.local.parquet"
        if (-not (Test-Path -LiteralPath $reference)) {
            Write-Output ("SKIP comparisons without reference scores: {0}/{1}" -f $lineage, $fold)
            continue
        }
        foreach ($compartment in $compartments) {
            $scoreFile = Join-Path (Join-Path $foldRoot ("scores_comp_{0}" -f $compartment)) "scores.local.parquet"
            $comparison = Join-Path $foldRoot ("compartment_{0}.csv" -f $compartment)
            if (-not (Test-Path -LiteralPath $scoreFile)) { continue }
            if (Test-Path -LiteralPath $comparison) {
                Write-Output ("DONE comparison exists: {0}/{1}/{2}" -f $lineage, $fold, $compartment)
                continue
            }
            & $PythonExe $ComparisonScript --reference $reference --other $scoreFile --out $comparison
            if ($LASTEXITCODE -ne 0 -or -not (Test-Path -LiteralPath $comparison)) {
                throw "Paired comparison failed: $lineage/$fold/$compartment (exit $LASTEXITCODE)"
            }
        }
    }
}
