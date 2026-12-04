"""Report conditional RNA-count intervals for patient-level candidate effects."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta


def run(root):
    # Match each fitted candidate contrast to its exact pair of native libraries.
    input_suffix = ".local" if (root / "pseudobulk_libraries.local.csv").exists() else ""
    labels = pd.read_csv(root / f"pseudobulk_libraries{input_suffix}.csv")
    counts = pd.read_csv(root / f"pseudobulk_counts{input_suffix}.csv.gz", index_col=0)
    candidates = pd.read_csv(root / "candidate_gene_audit.csv")
    candidates = candidates[candidates.scope.eq("common")]
    coverage = pd.read_csv(root / "contact_group_coverage.csv")
    fields = ["domain", "target", "scope", "compartment"]
    records = []
    for key, audited in candidates.groupby(fields + ["min_cells"]):
        matched = coverage
        for column, value in zip(fields + ["min_cells"], key):
            matched = matched[matched[column].eq(value)]
        if len(matched) != 1 or matched.state.iloc[0] != "DONE":
            continue
        libraries = labels
        for column, value in zip(fields, key):
            libraries = libraries[libraries[column].eq(value)]
        for section in matched.patients.iloc[0].split("|"):
            row = libraries[libraries.section_id.eq(section)].set_index("contact_group")
            ref, target = row.loc["Mal_only"], row.loc["Mye_high"]
            observed = counts.reindex(audited.gene)
            x = observed[ref.library].to_numpy(dtype=float)
            y = observed[target.library].to_numpy(dtype=float)
            # Conditional exact Poisson rate ratio via the binomial proportion.
            # Intervals describe sequencing counts with fixed library exposures.
            p_lo = np.where(y > 0, beta.ppf(.025, y, x + 1), 0.0)
            p_hi = np.where(x > 0, beta.ppf(.975, y + 1, x), 1.0)
            with np.errstate(divide="ignore", invalid="ignore"):
                shift = np.log2(ref.umi / target.umi)
                estimate = np.log2(y / x) + shift
                lo = np.log2(p_lo / (1 - p_lo)) + shift
                hi = np.log2(p_hi / (1 - p_hi)) + shift
                se = np.sqrt(1 / x + 1 / y) / np.log(2)
            records.append(pd.DataFrame({
                **dict(zip(fields + ["min_cells"], key)), "section_id": section,
                "gene": observed.index, "reference_count": x, "target_count": y,
                "reference_umi": ref.umi, "target_umi": target.umi,
                "log2_rate_ratio": estimate, "conditional_se": np.where((x > 0) & (y > 0), se, np.nan),
                "conditional_exact_lo": np.where(x + y > 0, lo, np.nan),
                "conditional_exact_hi": np.where(x + y > 0, hi, np.nan),
            }))
    pd.concat(records, ignore_index=True).to_csv(root / "candidate_patient_count_intervals.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library_directory", type=Path)
    run(parser.parse_args().library_directory)
