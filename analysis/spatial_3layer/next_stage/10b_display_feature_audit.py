"""Quantify how much native UMI discrepancy comes from absent display features."""
import argparse
from pathlib import Path
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy import sparse


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--archive",type=Path,required=True)
    a=p.parse_args()
    rows=[]
    for s in ("1_merged","2_merged"):
        native=a.out/"native_validated"/f"native_{s}"
        # Identify the display-feature universe without publishing the individual barcodes.
        with tarfile.open(a.archive/f"{s}.tar") as tar:
            e=next(e for e in tar if e.name.endswith("/feature_slice.h5") and e.name.startswith(s+"/2.Basic_analysis"))
            with tar.extractfile(e) as f,h5py.File(f) as h:
                names=h["features/id"].asstr()[:]
                display=set(names[np.array(list(h["feature_slices"].keys()),int)])
        g=pd.read_csv(native/"interface_gene_index.csv")
        m=pd.read_parquet(native/"interface_metadata.parquet",columns=["raw_matrix_umi","grid_total_umi"])
        x=sparse.load_npz(native/"interface_gene_counts.npz")
        absent=np.asarray(x[:,~g.gene_id.isin(display).to_numpy()].sum(axis=1)).ravel()
        gap=(m.raw_matrix_umi-m.grid_total_umi).to_numpy()
        row=dict(sample_id=s,raw_minus_legacy=int(gap.sum()),raw_umi_features_absent_from_display=int(absent.sum()),
                 n_rows_gap_fully_explained=int((gap==absent).sum()),n_rows=len(gap))
        rows.append(row)
        print(row,flush=True)
    pd.DataFrame(rows).to_csv(a.out/"native_display_feature_audit.csv",index=False)
