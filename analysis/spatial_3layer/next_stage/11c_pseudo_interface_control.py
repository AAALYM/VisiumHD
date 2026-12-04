"""Disjoint same-cell internal pseudo-interfaces with the same native barcode counts."""
import argparse
import importlib
from pathlib import Path
import tarfile

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

native=importlib.import_module("10_build_interface_gene_matrix")


def run(a):
    """Split each cell's interior into equal-cardinality halves along the x grid axis."""
    base=a.base
    meta=pd.read_parquet(a.baseline/"cell_metadata.parquet")
    out=a.out
    for sample in ("1_merged","2_merged"):
        m=meta[meta.sample_id.eq(sample)]
        focus=m[m.final_lineage.eq("Malignant")&m.state_fine.eq("Proliferation")&
                m.domain.isin(["D4_ProliferativeCore","D6_FibroticECM"])]
        p=out/f"pseudo_{sample}.csv.gz"
        if p.exists():
            raise FileExistsError(p)
        with tarfile.open(a.archive/f"{sample}.tar","r") as tar:
            entry=next(e for e in tar if e.name.endswith("/feature_slice.h5") and e.name.startswith(sample+"/2.Basic_analysis/"))
            with tar.extractfile(entry) as raw,h5py.File(raw,"r") as h:
                bins,_,_,anchors,shape,_=native.geometry(h,m,base/f"bin_to_cell_grid_{sample}.parquet")
            selected=np.intersect1d(focus.cell_id,anchors)
            b=bins[bins.anchor_cell_id.isin(selected)&bins.interface_code.eq(5)&bins.total_umi.gt(0)]
            b=b.sort_values(["anchor_cell_id","col","row"]).copy()
            by=b.groupby("anchor_cell_id")
            n=by.anchor_cell_id.transform("size")//2
            rank=by.cumcount()
            b["side"]=(rank>=n).astype(int)
            b=b[rank<2*n].copy()
            groups,labels=pd.factorize(pd.MultiIndex.from_frame(b[["anchor_cell_id","side"]]),sort=True)
            entry=next(e for e in tar if e.name.endswith("/square_002um_raw_feature_bc_matrix.h5"))
            with tar.extractfile(entry) as raw,h5py.File(raw,"r") as h:
                x,genes,_,_=native.raw_square_counts(h,b,groups,shape,len(labels))
        row=labels.to_frame(index=False)
        row.columns=["anchor_cell_id","side"]
        row=row.merge(focus[["cell_id","section_id","domain"]].rename(columns={"cell_id":"anchor_cell_id"}),
                      on="anchor_cell_id",validate="many_to_one")
        row["matrix_row"]=np.arange(len(row))
        z=np.asarray(x.sum(axis=1)).ravel()
        rows=[]
        for key,d in row.groupby(["section_id","domain"],observed=True):
            good=d.assign(depth=z[d.matrix_row]).query("depth>0").groupby("anchor_cell_id").side.nunique()
            d=d[d.anchor_cell_id.isin(good[good.eq(2)].index)]
            n=d.anchor_cell_id.nunique()
            if not n:
                continue
            w=(2*d.side.to_numpy()-1)*1e6/(z[d.matrix_row]*n)
            effect=np.asarray((sparse.csr_matrix((w,(np.zeros(len(w),int),d.matrix_row)),
                             shape=(1,x.shape[0]))@x).todense()).ravel()
            rows.append(pd.DataFrame(dict(section_id=key[0],domain=key[1],n_anchors=n,
                                          gene_id=genes.gene_id,gene=genes.gene,pseudo_CPM_delta=effect)))
        pd.concat(rows,ignore_index=True).to_csv(p,index=False)
        print(sample,"pseudo controls",len(rows),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("archive","base","baseline","out"):
        p.add_argument("--"+k,type=Path,required=True)
    run(p.parse_args())
