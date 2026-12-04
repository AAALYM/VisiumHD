"""Contrast compartment effect changes only on identical patient and cell sets."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t


def run(a):
    # The public archive uses XZ for the large patient-level table.
    de=pd.read_csv(a.in_dir/"compartment_de.csv.gz")
    patient_path=a.in_dir/"compartment_patient_effects.csv.gz"
    if not patient_path.exists():
        patient_path=a.in_dir/"compartment_patient_effects.csv.xz"
    p=pd.read_csv(patient_path)
    old=pd.read_csv(a.phase2)
    prior=old.loc[old.candidate & old.min_cells.eq(30),["contrast","gene"]].copy()
    prior["domain"]=prior.contrast.str.split("|",regex=False).str[1]
    names={"FCGBP","CD74","SERPINE1","SPP1","ISG15"}|set(prior.gene)
    d=de[de.gene.isin(names)].copy()
    d["phase2_priority_gene"]=d.gene.isin(["FCGBP","CD74"])
    d["frozen_scoring_gene"]=d.gene.isin(pd.read_csv(a.panel).gene)
    d["phase2_candidate_same_domain"]=pd.MultiIndex.from_frame(d[["domain","gene"]]).isin(
        pd.MultiIndex.from_frame(prior[["domain","gene"]]))
    d.to_csv(a.out/"candidate_gene_audit.csv",index=False)
    key=["domain","target","min_cells","gene"]
    d=d[d.scope.eq("common")]
    whole=d[d.compartment.eq("whole")][key+["log2FoldChange","ci_low","ci_high"]].rename(
        columns={"log2FoldChange":"whole_log2fc","ci_low":"whole_lo","ci_high":"whole_hi"})
    joined=d[~d.compartment.eq("whole")].merge(whole,on=key,validate="many_to_one")
    joined["attenuation"]=joined.whole_log2fc-joined.log2FoldChange
    stable=(joined.whole_lo*joined.whole_hi>0)&(joined.whole_log2fc*joined.log2FoldChange>0)
    joined["relative_attenuation"]=(joined.attenuation/joined.whole_log2fc).where(stable)

    # Patient-paired uncertainty for the difference of within-patient log rates.
    q=p[p.scope.eq("common")&p.gene.isin(names)]
    pk=key+["section_id"]
    ref=q[q.compartment.eq("whole")][pk+["paired_log2ratio"]].rename(columns={"paired_log2ratio":"whole_patient"})
    q=q[~q.compartment.eq("whole")].merge(ref,on=pk,validate="many_to_one")
    q["patient_delta"]=q.whole_patient-q.paired_log2ratio
    stats=q.groupby(key+["compartment"],observed=True).patient_delta.agg(["size","mean","std"]).reset_index()
    half=t.ppf(.975,stats["size"]-1)*stats["std"]/np.sqrt(stats["size"])
    stats["paired_delta_lo"]=stats["mean"]-half
    stats["paired_delta_hi"]=stats["mean"]+half
    joined.merge(stats,on=key+["compartment"],how="left",validate="one_to_one").to_csv(
        a.out/"effect_attenuation.csv",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--in-dir",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--phase2",type=Path,required=True)
    p.add_argument("--panel",type=Path,required=True)
    run(p.parse_args())
