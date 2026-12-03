"""Summarise the Layer 1 domain CCI output into a readable report."""
from __future__ import annotations

import warnings

import pandas as pd

import s3l_common as C

warnings.filterwarnings("ignore")

DOM_ORDER = ["D1_HypoxicCore", "D6_FibroticECM", "D2_Perivascular_MVP",
             "D3_ReactiveIFN", "D4_ProliferativeCore", "D5_InfiltrativeEdge"]


def main() -> None:
    hubs = pd.read_parquet(C.OUT / "layer1_cci_50um_lineage_hubs.parquet")
    full = pd.read_parquet(C.OUT / "layer1_cci_50um_lr_scores.parquet")
    gated = pd.read_parquet(C.OUT / "layer1_cci_50um_gated_rank.parquet")
    top = pd.read_csv(C.OUT / "layer1_cci_50um_top_by_domain.csv")

    lines = ["# Layer 1 域内 50 µm 跨谱系 CCI 摘要", "",
             f"测得 {len(full):,} 行，CellChatDB 分泌型或基质型且满足"
             f"内源门控、p<0.05、置换 z>2.0、域特异 z>1.0 的候选 {len(gated):,} 行。"
             "每域按通讯分乘置换 z 降序展示前五条。"
             f"谱系枢纽 {len(hubs):,}", ""]

    # sender / receiver ranking per domain
    send = (hubs.groupby(["domain", "sender"]).sum_score.sum()
            .groupby(level=0, group_keys=False).nlargest(3))
    recv = (hubs.groupby(["domain", "receiver"]).sum_score.sum()
            .groupby(level=0, group_keys=False).nlargest(3))

    lines += ["## 各域 Top3 发送谱系（按显著通讯强度总和）", ""]
    tab = []
    for d in DOM_ORDER:
        if d not in send.index.get_level_values(0):
            continue
        v = send.loc[d]
        tab.append(dict(domain=d,
                        top1_sender=f"{v.index[0]} ({v.iloc[0]:.3f})",
                        top2=f"{v.index[1]} ({v.iloc[1]:.3f})" if len(v) > 1 else "",
                        top3=f"{v.index[2]} ({v.iloc[2]:.3f})" if len(v) > 2 else ""))
    lines.append(C.md_table(pd.DataFrame(tab), index=False))

    lines += ["", "## 各域 Top3 接收谱系", ""]
    tab = []
    for d in DOM_ORDER:
        if d not in recv.index.get_level_values(0):
            continue
        v = recv.loc[d]
        tab.append(dict(domain=d,
                        top1_receiver=f"{v.index[0]} ({v.iloc[0]:.3f})",
                        top2=f"{v.index[1]} ({v.iloc[1]:.3f})" if len(v) > 1 else "",
                        top3=f"{v.index[2]} ({v.iloc[2]:.3f})" if len(v) > 2 else ""))
    lines.append(C.md_table(pd.DataFrame(tab), index=False))

    # strongest directed lineage edges overall
    lines += ["", "## 全队列最强的 10 条有向谱系通讯边", ""]
    best = hubs.sort_values("sum_score", ascending=False).head(10)
    lines.append(C.md_table(best.assign(sum_score=best.sum_score.round(3),
                                        mean_z=best.mean_z.round(2)), index=False))

    # top LR pairs per domain
    lines += ["", "## 各域 Top5 特异性配受体对", ""]
    for d in DOM_ORDER:
        sub = top[top.domain.eq(d)].head(5)
        if sub.empty:
            continue
        lines.append(f"### {d}")
        lines.append("")
        t = sub[["sender", "receiver", "ligand", "receptor", "lr_score_50um",
                 "z_perm_in_domain", "p_perm", "domain_spec_z", "rank_score",
                 "cellchat_annotation"]].copy()
        for c in ("lr_score_50um", "z_perm_in_domain", "p_perm", "domain_spec_z", "rank_score"):
            t[c] = t[c].round(3)
        lines.append(C.md_table(t, index=False))
        lines.append("")

    # Summarize whether the two ends are in the same lineage.
    lines += ["## 同谱系与跨谱系候选数", ""]
    counts = gated.assign(same_lineage=gated.sender.eq(gated.receiver))
    lines.append(C.md_table(counts.groupby(["domain", "same_lineage"]).size()
                            .unstack(fill_value=0), index=True))

    C.write_report("layer1_cci_50um_summary.md", lines)
    print("Wrote layer1_cci_50um_summary.md")


if __name__ == "__main__":
    main()
