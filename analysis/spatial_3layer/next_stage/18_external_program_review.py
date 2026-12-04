"""Compare published GBM programs with Phase 2 patient effects and audit Route A penalty."""
import argparse
import ast
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from sklearn.metrics import adjusted_rand_score


def read_programs(root):
    """Read published full signature tables without editing the source workbooks."""
    def load(name):
        return pd.read_csv(root/name).groupby("program").gene.agg(set).to_dict()
    greenwald=load("greenwald_table_s2.csv")
    sets=load("ravi_table_s2.csv")
    # For sources without a verified full supplement these are explicitly article examples.
    return [
        ("Greenwald 2024","10.1016/j.cell.2024.03.029","Table S2 GBM_MPs",greenwald),
        ("Ravi 2022","10.1016/j.ccell.2022.05.009","Table S2",sets),
        ("Haley 2024","10.1126/sciadv.adj3301","Article marker example",{"Hypoxia": {"HIF1A"}}),
        ("Nature 2025","10.1038/s41586-025-08633-8","Article marker examples",{"Resident traits":{"TMEM119","P2RY12"}}),
        ("Nature 2026","10.1038/s41586-026-11234-8","Article marker examples",{
            "Resident":{"P2RY12","CX3CR1"},"Infiltrating":{"CD163","STAB1","CD14"},
            "Stress and angiogenic":{"VEGFA","VCAN","GPNMB","PLIN2"}})]


def run(a):
    # Remove all known state program members before interpreting an external signature.
    overlap=set(pd.read_csv(a.panel).gene)|set(pd.read_csv(a.core).gene)
    p=pd.read_csv(a.effects)
    p=p[p.min_cells.eq(30)&p.contrast.str.contains(r"\|Proliferation\|",regex=True)]
    rows=[]; membership=[]
    for study,doi,source,sets in read_programs(a.root):
        for name,genes in sets.items():
            for g in sorted(genes):
                membership.append((study,doi,source,name,g,g in overlap))
            for category,h in p.groupby("contrast"):
                for excluded in (False,True):
                    use=genes-overlap if excluded else genes
                    v=h[h.gene.isin(use)].groupby("patient_alias").paired_log2ratio.median()
                    nonzero=v[v.ne(0)]
                    o=binomtest(int(nonzero.gt(0).sum()),len(nonzero),.5).pvalue if len(nonzero) else np.nan
                    for alias,effect in v.items():
                        rows.append((study,source,name,category,excluded,alias,float(effect),len(v),o,
                                     len(genes&overlap),len(use)))
    pd.DataFrame(membership,columns=["study","doi","source","program","gene","frozen_marker_overlap"]).to_csv(
        a.root/"external_program_gene_overlap.csv",index=False)
    pd.DataFrame(rows,columns=["study","source","program","contrast","exclude_frozen","patient_alias",
        "median_patient_log2ratio","n_patients","descriptive_sign_p","overlap_genes","panel_size"]).to_csv(
        a.root/"external_program_patient_effects.csv",index=False)
    details=pd.DataFrame({"gene":["SERPINE1","SPP1","ISG15"]})
    details["frozen_marker_overlap"]=details.gene.isin(overlap)
    details.to_csv(a.root/"circularity_gene_audit.csv",index=False)

    # Execute only an alternate scoring calculation; retain all frozen labels.
    src=ast.parse(a.domain_script.read_text(encoding="utf-8"))
    dom=next(ast.literal_eval(q.value) for q in src.body if isinstance(q,ast.Assign)
             and any(isinstance(t,ast.Name) and t.id=="DOMAINS" for t in q.targets))
    needed=sorted({g for pos,neg in dom.values() for g in pos+neg})
    key=["sample_id","cell_id"]
    d=pd.read_parquet(a.fields,columns=key+needed).merge(pd.read_parquet(a.frozen,
        columns=key+["section_id","routeA_domain"]),on=key,validate="one_to_one")
    total=[]
    for name,(pos,neg) in dom.items():
        n=d[neg].mean(axis=1) if neg else np.zeros(len(d))
        total.append(d[pos].mean(axis=1)-.5*np.maximum(n,0))
    x=np.column_stack(total)
    i=np.nanargmax(x,axis=1)
    d["alternate"]=np.where(np.nanmax(x,axis=1)>=.5,np.asarray(list(dom))[i],"Unassigned_A")
    d.groupby(["section_id","routeA_domain","alternate"],observed=True).size().rename("n").reset_index().to_csv(
        a.root/"routeA_penalty_sensitivity.csv",index=False)
    print("Alternative penalty ARI",adjusted_rand_score(d.routeA_domain,d.alternate),
          "changed",int(d.routeA_domain.ne(d.alternate).sum()))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("root","effects","panel","core","domain-script","fields","frozen"):
        p.add_argument("--"+name,type=Path,required=True)
    run(p.parse_args())
