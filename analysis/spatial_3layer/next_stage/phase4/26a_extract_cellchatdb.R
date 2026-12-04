# Extract a versioned human ligand-receptor table from the frozen CellChatDB asset.

# ---- Read arguments and the frozen CellChat database ----
args <- commandArgs(TRUE)
stopifnot(length(args) == 2)
db_path <- args[[1]]
out_dir <- args[[2]]
env <- new.env(parent = emptyenv())
loaded <- load(db_path, envir = env)
stopifnot("CellChatDB.human" %in% loaded)
db <- env$CellChatDB.human
interaction <- db$interaction
complex <- db$complex

# ---- Expand receptor and ligand complexes to their measured gene subunits ----
expand_complex <- function(label, complex_table) {
  if (label %in% rownames(complex_table)) {
    genes <- as.character(unlist(complex_table[label, , drop = FALSE], use.names = FALSE))
    genes <- genes[!is.na(genes) & nzchar(genes)]
    return(paste(unique(genes), collapse = "+"))
  }
  as.character(label)
}
interaction$ligand_genes <- vapply(interaction$ligand, expand_complex, character(1),
                                    complex_table = complex)
interaction$receptor_genes <- vapply(interaction$receptor, expand_complex, character(1),
                                      complex_table = complex)

# ---- Keep protein-mediated modes supported by the database annotations ----
mode_map <- c("Secreted Signaling" = "secreted",
              "ECM-Receptor" = "ECM",
              "Cell-Cell Contact" = "contact")
interaction$mode <- unname(mode_map[interaction$annotation])
kept <- interaction[!is.na(interaction$mode), , drop = FALSE]
kept <- kept[nzchar(kept$ligand_genes) & nzchar(kept$receptor_genes), , drop = FALSE]
kept$ligand <- kept$ligand_genes
kept$receptor <- kept$receptor_genes

# ---- Save the executable table, full provenance, and filtering counts ----
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(unique(kept[, c("ligand", "receptor", "mode",
                          "interaction_name", "pathway_name", "annotation",
                          "evidence", "version")]),
          file.path(out_dir, "cellchatdb_human_lr.csv"), row.names = FALSE)
write.csv(as.data.frame(table(interaction$annotation, useNA = "ifany")),
          file.path(out_dir, "cellchatdb_mode_filter.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "cellchatdb_extraction_session.txt"))
