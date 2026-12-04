"""Re-aggregate the focus groups for alternative geometry metrics without changing the main labels."""
import argparse
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr


def run(a):
    """Use the same historical threshold, each time applied to one distinct denominator."""
    out=a.out
    md=pd.read_parquet(out/"contact_covariates.local.parquet")
    md=md[md.state_fine.eq("Proliferation")&md.domain.isin(["D4_ProliferativeCore","D6_FibroticECM"])]
    md=md[md.n_neighbors.gt(0)].copy()
    obj=ad.read_h5ad(a.h5ad,backed="r")
    keys=["sample_id","cell_id"]
    md["i"]=pd.MultiIndex.from_frame(obj.obs[keys]).get_indexer(pd.MultiIndex.from_frame(md[keys]))
    if md.i.lt(0).any() or md.i.duplicated().any():
        raise ValueError("Nonunique/unmatched native cell count key")
    md=md.sort_values("i").reset_index(drop=True)
    codes,genes=pd.factorize(obj.var.gene_name.astype(str),sort=False)
    collapse=sparse.csr_matrix((np.ones(len(codes),dtype=np.int64),(np.arange(len(codes)),codes)),
                              shape=(len(codes),len(genes)))
    # Read sparse rows in monotonic blocks; cells are reused across exposure definitions only.
    chunks=[]
    with h5py.File(a.h5ad,"r") as h:
        native=ad.io.sparse_dataset(h["layers/counts"])
        rr=md.i.to_numpy()
        for start in range(0,obj.n_obs,2048):
            lo,hi=np.searchsorted(rr,[start,start+2048])
            if lo<hi:
                chunks.append(native[start:min(start+2048,obj.n_obs)][rr[lo:hi]-start])
    obj.file.close()
    x=sparse.vstack(chunks).astype(np.int64)@collapse
    blind=set((a.markers/"exclude_malignant_genes.txt").read_text().splitlines())
    test=~genes.isin(blind)
    coverage=[]; rows=[]; concordance=[]
    for (domain,section),d in md.groupby(["domain","section_id"],observed=True):
        ref=d.index[d.contact_group.eq("Mal_only")]
        comparisons={}
        for metric in ("mye_neighbor_fraction","frac_shared_length","frac_total_perimeter"):
            high=d.index[d[metric].ge(.2)&~d.contact_group.eq("Mal_only")]
            u=np.asarray(x[ref].sum(axis=0)).ravel()
            v=np.asarray(x[high].sum(axis=0)).ravel()
            coverage.append((domain,section,metric,len(ref),len(high),int(u.sum()>0 and v.sum()>0)))
            if len(ref)<30 or len(high)<30 or not (u.sum() and v.sum()):
                continue
            # Report within-patient relative counts; this exploratory sensitivity is not DESeq2.
            uu=u[test]; vv=v[test]
            compare=(uu+vv)>0
            fold=np.log2((vv+.5)/(vv.sum()+.5*len(vv)))-np.log2((uu+.5)/(uu.sum()+.5*len(uu)))
            comparisons[metric]=(compare,fold)
            rows.append(pd.DataFrame(dict(domain=domain,section_id=section,metric=metric,
                        gene=genes[test][compare],patient_log2ratio=fold[compare])))
        source=comparisons.get("mye_neighbor_fraction")
        if source is not None:
            for metric,(det,fold) in comparisons.items():
                if metric=="mye_neighbor_fraction":
                    continue
                keep=source[0]&det
                concordance.append((domain,section,metric,int(keep.sum()),
                    spearmanr(source[1][keep],fold[keep]).statistic,
                    float((np.sign(source[1][keep])==np.sign(fold[keep])).mean())))
    c=pd.DataFrame(coverage,columns=["domain","section_id","metric","n_reference","n_high","positive_libraries"])
    summary=[]
    for threshold in (30,50,100):
        z=c.assign(passes=c.n_reference.ge(threshold)&c.n_high.ge(threshold)&c.positive_libraries.eq(1))
        summary.append(z.groupby(["domain","metric"]).passes.sum().rename("paired_patients").reset_index().assign(min_cells=threshold))
    pd.concat(summary).to_csv(out/"contact_metric_pair_coverage.csv",index=False)
    pd.DataFrame(concordance,columns=["domain","section_id","metric","n_shared_genes","spearman","direction_agreement"]).to_csv(
        out/"contact_metric_expression_sensitivity.csv",index=False)
    if rows:
        pd.concat(rows).to_csv(out/"contact_metric_gene_effects.local.csv.gz",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("out","h5ad","markers"):
        p.add_argument("--"+name,type=Path,required=True)
    run(p.parse_args())
