"""Compare native and historical cell counts and build patient-level libraries."""
import argparse
from pathlib import Path
import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


def collapse(names):
    codes, genes = pd.factorize(names, sort=False)
    return genes, sparse.csr_matrix((np.ones(len(codes),np.int64),(np.arange(len(codes)),codes)),
                                    shape=(len(codes),len(genes)))


def main(root,h5ad,out):
    dirs=[root/f"{s}_merged" for s in (1,2)]
    meta=pd.concat([pd.read_parquet(p/"anchors.local.parquet") for p in dirs],ignore_index=True)
    key=["sample_id","cell_id"]
    if meta.duplicated(key).any(): raise ValueError("Duplicate native cell key")
    axis=pd.read_csv(dirs[0]/"genes.csv")
    if not axis.equals(pd.read_csv(dirs[1]/"genes.csv")): raise ValueError("Different native feature axes")
    names,mapping=collapse(axis.gene)
    matrices={}
    cover=[]
    for p in dirs:
        d=pd.read_parquet(p/"coverage.local.parquet")
        a=pd.read_parquet(p/"anchors.local.parquet")
        for col in key+["section_id","domain","state_fine","contact_group"]:
            d[col]=a[col].iloc[d.local_row].to_numpy()
        cover.append(d)
    compartments=sorted(cover[0].compartment.unique())
    for k in compartments:
        matrices[k]=(sparse.vstack([sparse.load_npz(p/f"{k}.local.npz") for p in dirs])@mapping).tocsr()
    c=pd.concat(cover,ignore_index=True)
    groups=["section_id","domain","contact_group","compartment"]
    c.groupby(groups,observed=True).agg(n_cells=("umi","size"),n_detected=("umi",lambda x:x.gt(0).sum()),
      bins=("bins","sum"),umi=("umi","sum"),median_detected_genes=("detected_genes","median")).reset_index().to_csv(
        out/"compartment_coverage.csv",index=False)
    c.groupby(["sample_id","compartment"],observed=True).conservation_pass.agg(["sum","count"]).reset_index().to_csv(
        out/"compartment_count_conservation.csv",index=False)
    pd.concat([pd.read_csv(p/"umi_reconciliation.csv") for p in dirs]).to_csv(out/"umi_reconciliation.csv",index=False)

    # Compare integer counts on the shared feature universe for the exact same cell keys.
    obj=ad.read_h5ad(h5ad,backed="r")
    row=pd.MultiIndex.from_frame(obj.obs[key]).get_indexer(pd.MultiIndex.from_frame(meta[key]))
    if (row<0).any() or len(np.unique(row))!=len(row): raise ValueError("Historical key mismatch")
    old_names,old_map=collapse(obj.var.gene_name)
    order=np.argsort(row)
    sorted_row=row[order]
    pieces=[]
    with h5py.File(h5ad) as h:
        raw=ad.io.sparse_dataset(h["layers/counts"])
        for start in range(0,obj.n_obs,2048):
            lo,hi=np.searchsorted(sorted_row,[start,start+2048])
            if lo<hi: pieces.append(raw[start:min(start+2048,obj.n_obs)][sorted_row[lo:hi]-start])
    obj.file.close()
    old=sparse.vstack(pieces).tocsr()[np.argsort(order)]@old_map
    shared=names.intersection(old_names)
    n=matrices["whole"][:,names.get_indexer(shared)]
    o=old[:,old_names.get_indexer(shared)]
    a,b=np.asarray(n.sum(axis=1)).ravel(),np.asarray(o.sum(axis=1)).ravel()
    d=meta[["section_id","domain","contact_group"]].assign(raw_umi=a,historical_umi=b,
        identical=np.diff((n-o).tocsr().indptr)==0)
    d.groupby(["section_id","domain","contact_group"]).agg(n_cells=("identical","size"),
        identical=("identical","sum"),raw_umi=("raw_umi","sum"),historical_umi=("historical_umi","sum")).reset_index().assign(
            shared_genes=len(shared)).to_csv(out/"cell_matrix_concordance.csv",index=False)

    # Common support is defined per retained compartment versus whole and nucleus.
    available={k:np.asarray(v.sum(axis=1)).ravel()>0 for k,v in matrices.items()}
    libs=[]; values=[]
    for target in compartments:
        for scope in ("all","common"):
            include=available[target].copy()
            if scope=="common": include &= available["whole"] & available["nuclear"]
            versions=[target] if scope=="all" else list(dict.fromkeys(["whole",target,"nuclear"]))
            for cmp in versions:
                for g, ids in meta.loc[include].groupby(["section_id","domain","contact_group"],observed=True).groups.items():
                    vv=np.asarray(matrices[cmp][list(ids)].sum(axis=0)).ravel()
                    libs.append((f"bulk{len(libs)}",target,scope,cmp,*g,len(ids),int(vv.sum())))
                    values.append(vv)
    labels=pd.DataFrame(libs,columns=["library","target","scope","compartment","section_id","domain","contact_group","n_cells","umi"])
    labels.to_csv(out/"pseudobulk_libraries.local.csv",index=False)
    pd.DataFrame(np.stack(values).T,index=names,columns=labels.library).to_csv(
        out/"pseudobulk_counts.local.csv.gz")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("root","h5ad","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(exist_ok=False,parents=True)
    main(a.root,a.h5ad,a.out)
