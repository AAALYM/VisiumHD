# Render publication-safe aggregate figures from observed outputs.
suppressPackageStartupMessages({library(ggplot2); library(dplyr)})
args <- commandArgs(trailingOnly=TRUE)
src <- args[1]
out <- args[2]
read <- function(name) read.csv(file.path(src,name))
plot_file <- function(plot,name,height=5,width=9) {
  dst <- file.path(out,name)
  if (file.exists(dst)) stop("Existing plot",dst)
  ggsave(dst,plot,width=width,height=height,dpi=300,bg="white")
}
focus <- c("D4_ProliferativeCore","D6_FibroticECM")
fig_theme <- theme_minimal(base_size=11) + theme(legend.position="bottom")
dist <- read("state_distance_enrichment.csv") |>
  filter(domain %in% focus, mal_state=="Proliferation",mye_state=="Proliferation",ring_um==5) |>
  mutate(distance=(r_hi_um+r_lo_um)/2)
plot_file(ggplot(dist,aes(distance,observed_expected,colour=domain)) +
  geom_hline(yintercept=1,linetype=2,colour="grey55") + geom_line() + geom_point() +
  facet_wrap(~section_id,nrow=2) + labs(x="Centroid distance (um)",y="Observed / expected",
    title="Proliferative malignant to proliferative myeloid",colour="Domain") + fig_theme,
  "08_proliferation_distance.png",6)
contacts <- read("state_contact_enrichment.csv") |> filter(domain %in% focus) |>
  group_by(domain,mal_state,mye_state) |> summarise(oe=sum(n_edges)/sum(expected),.groups="drop")
plot_file(ggplot(contacts,aes(mye_state,mal_state,fill=log2(ifelse(oe>0,oe,NA)))) +
  geom_tile() + scale_fill_gradient2(low="#2166AC",high="#B2182B",mid="white",na.value="grey90") +
  facet_wrap(~domain) + labs(x="Myeloid state",y="Malignant state",fill="log2(O/E)") +
  fig_theme + theme(axis.text.x=element_text(angle=45,hjust=1)),
  "08_contact_enrichment.png",6,12)

# Wald effects are plotted separately for each whole-cell contrast.
de <- bind_rows(read("layer1_de_results.csv.gz"),read("layer2_de_results.csv.gz"))
de$priority <- tolower(de$priority)=="true"
de$candidate <- tolower(de$candidate)=="true"
main <- de |> filter(min_cells==30, priority, is.finite(padj))
short <- function(s) sub("^(D[1-6])_.*$","\\1",s)
main$label <- vapply(strsplit(main$contrast,"|",fixed=TRUE),function(k) {
  if(k[1]=="L2") paste(k[1],short(k[2]),k[5],"vs",k[4])
  else paste(k[1],k[3],short(k[5]),"vs",short(k[4]))
},character(1))
plot_file(ggplot(main,aes(log2FoldChange,-log10(pmax(padj,.Machine$double.xmin)),colour=candidate)) +
  geom_point(size=.45,alpha=.55) + facet_wrap(~label,scales="free_y",labeller=label_wrap_gen(29)) +
  scale_colour_manual(values=c("FALSE"="grey66","TRUE"="#B2182B")) +
  labs(x="log2 fold change",y="-log10(FDR)",colour="Screen passed") + fig_theme,
  "09_whole_cell_volcano.png",7,12)
top <- main |> group_by(contrast) |> arrange(padj,desc(abs(log2FoldChange))) |> slice_head(n=1) |> ungroup()
effects <- read("layer1_layer2_patient_effects.csv.gz") |> filter(min_cells==30) |>
  inner_join(select(top,contrast,gene,label),by=c("contrast","gene"))
plot_file(ggplot(effects,aes(paired_log2ratio,patient_alias)) +
  geom_vline(xintercept=0,colour="grey65") + geom_point(colour="#0072B2") +
  facet_wrap(~label+gene,scales="free",labeller=label_wrap_gen(28)) +
  labs(x="Patient paired log2 difference",y="Patient alias") + fig_theme,
  "09_patient_effects.png",7,12)
paths <- read("layer1_layer2_enrichment.csv") |>
  filter(collection=="Hallmark",contrast %in% top$contrast) |>
  inner_join(select(top,contrast,label),by="contrast")
path_keep <- paths |> group_by(pathway) |> summarise(fdr=min(padj,na.rm=TRUE),.groups="drop") |>
  arrange(fdr) |> slice_head(n=10)
plot_file(ggplot(semi_join(paths,path_keep,by="pathway"),aes(label,pathway,fill=NES)) +
  geom_tile() + scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B") +
  labs(x=NULL,y=NULL,fill="NES") + fig_theme + theme(axis.text.x=element_text(angle=40,hjust=1)),
  "09_hallmark_gsea.png",7,12)
cont <- read("continuous_contact_curve.csv")
plot_file(ggplot(cont,aes(mye_neighbor_fraction,mean_score,colour=domain)) +
  geom_point(aes(size=n),alpha=.7) + facet_wrap(~section_id) +
  labs(x="Strict-contact myeloid fraction",y="Mean proliferation score",size="Cells",colour="Domain") +
  fig_theme,"09_continuous_contact.png",6,11)

# Local RNA mixture fractions and adjusted effects retain their own units.
mix <- read("interface_contamination_model.csv") |> filter(domain %in% focus,state=="Proliferation")
plot_file(ggplot(mix,aes(2*band,alpha,colour=face,group=interaction(face,section_id))) +
  geom_line(alpha=.6) + geom_point() + facet_wrap(~domain) +
  labs(x="Interface band start (um)",y="Fitted myeloid fraction",colour="Malignant face") + fig_theme,
  "11_mixture_distance.png",5,10)
adj <- read("interface_de_adjusted.csv.gz")
raw <- read("interface_de_uncorrected.csv.gz") |> filter(metric=="matched_CPM_delta")
pair <- inner_join(select(raw,contrast,gene,unadjusted=effect),select(adj,contrast,gene,corrected=effect,FDR),
                   by=c("contrast","gene")) |> filter(grepl("D[46]_.*Proliferation.*band_0",contrast))
plot_file(ggplot(pair,aes(unadjusted,corrected)) + geom_abline(linetype=2,colour="grey55") +
  geom_point(size=.5,alpha=.4) + facet_wrap(~contrast,scales="free") +
  labs(x="Matched CPM difference",y="Mixture residual CPM difference") + fig_theme,
  "11_raw_adjusted_comparison.png",5,11)
lead <- pair |> group_by(contrast) |> arrange(FDR,desc(abs(corrected))) |> slice_head(n=10)
eff <- read("interface_patient_effects.csv.gz") |>
  inner_join(select(lead,contrast,gene),by=c("contrast","gene"))
plot_file(ggplot(eff,aes(section_id,gene,fill=adjusted_paired_CPM)) +
  geom_tile() + scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",
    labels=scales::label_number(scale=1e-3,suffix="k"),
    guide=guide_colourbar(barwidth=grid::unit(3,"in"))) +
  facet_wrap(~contrast,scales="free_y") + labs(x="Section",y=NULL,fill="Residual CPM") + fig_theme,
  "11_patient_interface_heatmap.png",6,11)

# A local-only map uses anchor centroids with detected interface expression.
private <- file.path(src,"private_spatial_example.local.csv")
if (file.exists(private)) {
  z <- read("private_spatial_example.local.csv")
  ggsave(file.path(src,"private_spatial_example.local.png"),
    ggplot(z,aes(x_um,-y_um,colour=log1p(CPM))) + geom_point(size=.35) + coord_fixed() +
    facet_grid(interface_type~section_id,scales="fixed") + scale_colour_viridis_c() +
    labs(title=paste(unique(z$gene),"interface counts mapped to malignant anchors"),
         x=NULL,y=NULL,colour="log(1+CPM)") + fig_theme,
    width=12,height=6,dpi=300,bg="white")
}
