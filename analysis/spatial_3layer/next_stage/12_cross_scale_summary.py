"""Compare observed directions/ranks across different contrasts and audit common support."""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

D4="D4_ProliferativeCore"
D6="D6_FibroticECM"
PRO="Proliferation"
DOMAINS=[D4,D6]
L1=f"L1|Across_domains|{PRO}|{D4}|{D6}"
KEY=["sample_id","cell_id"]


def support(root,baseline,out):
    """Intersect actual eligible libraries, not all cells from the same sample."""
    inputs=pd.read_parquet(baseline/"malignant_anchors.parquet")
    inputs=inputs[inputs.state_fine.eq(PRO)&inputs.domain.isin(DOMAINS)]
    model=pd.read_csv(out/"interface_contamination_model.csv")
    eligible=model.loc[model.alpha.notna()].groupby(["section_id","domain","state","band"]).face.nunique()
    both=eligible[eligible.eq(2)].rename("matched").reset_index()
    matched=pd.read_parquet(out/"interface_pairs.local.parquet")
    matched=matched[matched.band.eq(0)&matched.anchor_state.eq(PRO)]
    matched=matched.merge(both,left_on=["section_id","layer1_domain","anchor_state","band"],
                          right_on=["section_id","domain","state","band"])
    pat={}
    for layer in ("L1","L2"):
        d=pd.read_csv(baseline/f"{layer}_bulk_meta.csv")
        d=d[d.state_fine.eq(PRO)&d.domain.isin(DOMAINS)&d.n_cells.ge(30)&d.total_umi.gt(0)]
        if layer=="L1":
            pat[layer]=set.intersection(*(set(d.loc[d.domain.eq(k),"patient_id"]) for k in DOMAINS))
        else:
            for dom in DOMAINS:
                z=d[d.domain.eq(dom)]
                pat[dom]=set(z.loc[z.contact_group.eq("Mal_only"),"patient_id"]) & set(
                         z.loc[z.contact_group.eq("Mye_high"),"patient_id"])
    rows=[]
    for (sec,dom),g in inputs.groupby(["section_id","domain"],observed=True):
        keys=lambda d:set(d[KEY].itertuples(index=False,name=None))
        a=keys(g[g.patient_id.isin(pat["L1"])])
        b=keys(g[g.patient_id.isin(pat[dom])&g.contact_group.isin(["Mal_only","Mye_high"])])
        c=keys(matched.loc[matched.section_id.eq(sec)&matched.layer1_domain.eq(dom)].rename(
            columns={"anchor_cell_id":"cell_id"}))
        rows.append((sec,dom,len(a),len(b),len(c),len(a&b),len(a&c),len(b&c),len(a&b&c)))
    pd.DataFrame(rows,columns=["section_id","domain","L1_cells","L2_cells","L3_cells",
        "L1_L2","L1_L3","L2_L3","all_three"]).to_csv(out/"cross_scale_cell_patient_overlap.csv",index=False)


def effects(out,markers):
    """Compare directions and ranks while leaving the original effect units intact."""
    l1=pd.read_csv(out/"layer1_de_results.csv.gz").query("min_cells==30")
    l2=pd.read_csv(out/"layer2_de_results.csv.gz").query("min_cells==30")
    l3=pd.read_csv(out/"interface_de_adjusted.csv.gz")
    observed=pd.read_csv(out/"interface_patient_effects.csv.gz",usecols=["contrast","gene"])
    # The comparison universe requires RNA detection in a matched interface of that contrast.
    l3=l3.merge(observed.drop_duplicates(),on=["contrast","gene"],validate="one_to_one")
    bands={}
    flags={}
    for d in DOMAINS:
        k=f"L2|{d}|{PRO}|Mal_only|Mye_high"
        q=l2[l2.contrast.eq(k)].set_index("gene")
        bands[f"L2_{d[:2]}"]=q.log2FoldChange
        flags[f"L2_{d[:2]}"]=q.candidate
        q=l3[l3.contrast.eq(f"{d}|{PRO}|band_0")].set_index("gene")
        bands[f"L3_{d[:2]}"]=q.effect
        flags[f"L3_{d[:2]}"]=q.FDR.lt(.05)
    q=l1[l1.contrast.eq(L1)].set_index("gene")
    bands["L1_D6_vs_D4"]=q.log2FoldChange
    flags["L1_D6_vs_D4"]=q.candidate
    matrix=pd.DataFrame(bands)
    result=[]
    for a,b in combinations(bands,2):
        pair=matrix[[a,b]].dropna()
        sign=(np.sign(pair[a])==np.sign(pair[b]))
        result.append(dict(model_a=a,model_b=b,n_shared_genes=len(pair),
                           same_direction=sign.mean() if len(pair) else np.nan,
                           spearman=spearmanr(pair[a],pair[b]).statistic if len(pair)>2 else np.nan))
    pd.DataFrame(result).to_csv(out/"cross_scale_gene_concordance.csv",index=False)
    rank=pd.DataFrame(flags).fillna(False).add_prefix("screen_")
    matrix=matrix.join(rank)
    matrix["frozen_state_marker"]=matrix.index.isin(markers)
    matrix.to_csv(out/"cross_scale_gene_effects.csv.gz",index_label="gene")
    e=pd.read_csv(out/"layer1_layer2_enrichment.csv",usecols=["contrast","collection","pathway","NES","padj"])
    selected=[L1,*[f"L2|{d}|{PRO}|Mal_only|Mye_high" for d in DOMAINS]]
    e=e[e.contrast.isin(selected)]
    p=pd.read_csv(out/"interface_pathway_enrichment.csv",usecols=e.columns)
    p=p[p.contrast.isin([f"{d}|{PRO}|band_0" for d in DOMAINS])]
    table=pd.concat([e,p],ignore_index=True)
    table.to_csv(out/"cross_scale_pathways.csv",index=False)
    # A shared candidate is explicitly screened by adjusted pathway FDR and concordant sign.
    core=table.assign(passes=table.padj.lt(.05),direction=np.sign(table.NES))
    core=core[core.passes].copy()
    core["scale"]=np.where(core.contrast.str.startswith("L1|"),"regional",
                   np.where(core.contrast.str.startswith("L2|"),"contact","interface"))
    core.groupby(["collection","pathway","direction"],observed=True).agg(
        scales=("scale",lambda s:"|".join(sorted(set(s)))),
        n_scales=("scale","nunique")).reset_index().to_csv(out/"cross_scale_program_candidates.csv",index=False)

    # Keep mixture and band sensitivity as separate diagnostic flags, not causal assignments.
    raw=pd.read_csv(out/"interface_de_uncorrected.csv.gz")
    raw=raw[raw.metric.eq("matched_CPM_delta")][["contrast","gene","effect"]].rename(columns={"effect":"raw_effect"})
    joined=l3.merge(raw,on=["contrast","gene"],validate="one_to_one")
    joined["mixture_sign_change"]=np.sign(joined.effect)!=np.sign(joined.raw_effect)
    joined["attenuated_after_mixture"]=joined.effect.abs()<joined.raw_effect.abs()
    joined["consistent_across_patients"]=joined.agreeing_patients.eq(joined.n_patients)&joined.effect.ne(0)
    joined[["domain","state","band"]]=joined.contrast.str.split("|",expand=True)
    edge=joined[joined.band.eq("band_0")][["domain","state","gene","effect"]].rename(columns={"effect":"edge_effect"})
    joined=joined.merge(edge,on=["domain","state","gene"],how="left",validate="many_to_one")
    joined["band_sign_change"]=joined.edge_effect.notna()&(np.sign(joined.effect)!=np.sign(joined.edge_effect))
    joined["candidate"] = joined.FDR.lt(.05)
    joined.to_csv(out/"interface_candidate_diagnostics.csv.gz",index=False)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("out","root","baseline","markers"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    support(a.root,a.baseline,a.out)
    effects(a.out,pd.read_csv(a.markers).gene)
