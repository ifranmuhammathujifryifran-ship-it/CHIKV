# =====================================================================
# CHIKV HOST-DEPENDENCY CHOKEPOINTS — REPRODUCIBLE PIPELINE
# Accompanies the manuscript: "CHIKV host-dependency factors are
# constitutively expressed chokepoints, not interferon-induced
# co-factors".
#
# Produces every figure, table and supplementary output cited in the
# paper. Fully automated, except for one manual download flagged in
# Step 13 (Karlas 2016 Supplementary Data 1).
#
# Run from a clean working directory:
#   source("Whole_Project_Code.R")
# All outputs land in results/
# =====================================================================


# =====================================================================
# STEP 0 — Setup
# =====================================================================
pkgs_cran <- c("readxl","dplyr","tidyr","tibble","purrr","ggplot2",
               "RColorBrewer","httr","jsonlite","VennDiagram")
pkgs_bioc <- c("GEOquery","DESeq2","ashr","AnnotationDbi","org.Hs.eg.db")
new_cran  <- setdiff(pkgs_cran, rownames(installed.packages()))
new_bioc  <- setdiff(pkgs_bioc, rownames(installed.packages()))
if (length(new_cran)) install.packages(new_cran)
if (length(new_bioc)) {
  if (!"BiocManager" %in% rownames(installed.packages())) install.packages("BiocManager")
  BiocManager::install(new_bioc, ask = FALSE, update = FALSE)
}

suppressPackageStartupMessages({
  library(readxl); library(tidyr); library(tibble); library(purrr)
  library(ggplot2); library(httr); library(jsonlite); library(Matrix)
  library(GEOquery); library(DESeq2); library(ashr)
  library(VennDiagram); library(grid)
  library(AnnotationDbi); library(org.Hs.eg.db)
  library(dplyr)   # loaded LAST — its select() wins over AnnotationDbi::select
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
dir.create("data",    showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)


# =====================================================================
# STEP 1 — Download Meertens 2019 CRISPR screen table
# =====================================================================
meertens_xlsx <- "data/meertens_2019_screen.xlsx"
if (!file.exists(meertens_xlsx)) {
  base <- paste0("https://media.springernature.com/original/springer-static/esm/",
                 "art%3A10.1038%2Fs41586-019-1578-4/MediaObjects/")
  candidates <- paste0(base, "41586_2019_1578_MOESM", 3:12, "_ESM.xlsx")
  got <- FALSE
  for (u in candidates) {
    tmp <- tempfile(fileext = ".xlsx")
    ok  <- tryCatch({
      suppressWarnings(download.file(u, tmp, mode = "wb", quiet = TRUE))
      file.exists(tmp) && file.info(tmp)$size > 10000
    }, error = function(e) FALSE)
    if (isTRUE(ok)) { file.copy(tmp, meertens_xlsx, overwrite = TRUE); got <- TRUE; break }
  }
  if (!got) stop("Download Supplementary Table 1 manually from Nature paper ",
                 "DOI:10.1038/s41586-019-1578-4 and save to ", meertens_xlsx)
}

m <- read_excel(meertens_xlsx, sheet = 1)
colnames(m) <- gsub("\\|", "_", colnames(m))
num_cols <- intersect(c("neg_score","neg_p-value","neg_fdr","neg_lfc",
                        "pos_score","pos_p-value","pos_fdr","pos_lfc"),
                      colnames(m))
m[num_cols] <- lapply(m[num_cols], as.numeric)

meertens_strict <- m |>
  filter(!grepl("NonTargeting", id),
         pos_fdr < 0.05, pos_lfc > 1) |>
  arrange(pos_rank) |> pull(id)

meertens_relaxed <- m |>
  filter(!grepl("NonTargeting", id),
         pos_fdr < 0.25, pos_lfc > 0.5) |>
  arrange(pos_rank) |> pull(id)

saveRDS(list(strict = meertens_strict, relaxed = meertens_relaxed),
        "data/meertens_hits.rds")
cat("Meertens strict:", length(meertens_strict),
    " relaxed:", length(meertens_relaxed), "\n")


# =====================================================================
# STEP 2 — GSE193977 (human MDMs) — DESeq2 CHIKV vs Mock at 24 hpi
# =====================================================================
gse <- getGEO("GSE193977", GSEMatrix = TRUE, getGPL = FALSE)[[1]]
meta <- pData(gse)

if (!file.exists("GSE193977/GSE193977_RAW.tar"))
  getGEOSuppFiles("GSE193977", baseDir = ".")
if (!dir.exists("GSE193977/raw") ||
    length(list.files("GSE193977/raw")) == 0) {
  dir.create("GSE193977/raw", showWarnings = FALSE)
  untar("GSE193977/GSE193977_RAW.tar", exdir = "GSE193977/raw")
}
files <- list.files("GSE193977/raw", full.names = TRUE)

read_one <- function(f){
  d   <- read.delim(gzfile(f), stringsAsFactors = FALSE)
  gsm <- sub("_.*", "", basename(f))
  setNames(data.frame(gene = d$Geneid, count = d[, 3]), c("gene", gsm))
}
counts <- lapply(files, read_one) |>
  purrr::reduce(full_join, by = "gene") |>
  column_to_rownames("gene") |> as.matrix()
counts[is.na(counts)] <- 0
mode(counts) <- "integer"

is_mock  <- grepl("mock|uninfect", meta$title, ignore.case = TRUE)
time_tag <- sub(".*?(\\d+)\\s*h.*", "\\1hpi", meta$title, ignore.case = TRUE)
time_tag[!grepl("^\\d+hpi$", time_tag)] <- NA_character_
coldata <- data.frame(
  sample = rownames(meta),
  title  = meta$title,
  group  = ifelse(is_mock, "Mock", paste0("CHIKV_", time_tag)),
  stringsAsFactors = FALSE)
coldata$group <- factor(coldata$group,
                        levels = c("Mock","CHIKV_6hpi","CHIKV_24hpi"))
stopifnot(!anyNA(coldata$group), all(coldata$sample %in% colnames(counts)))
counts <- counts[, coldata$sample]

dds <- DESeqDataSetFromMatrix(counts, colData = coldata, design = ~ group)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
dds <- DESeq(dds)

annot <- function(res){
  ens <- sub("\\..*", "", rownames(res))
  res$symbol <- mapIds(org.Hs.eg.db, ens, "SYMBOL",   "ENSEMBL", multiVals = "first")
  res$entrez <- mapIds(org.Hs.eg.db, ens, "ENTREZID", "ENSEMBL", multiVals = "first")
  res
}
res_24 <- lfcShrink(dds, contrast = c("group","CHIKV_24hpi","Mock"),
                    type = "ashr") |> annot()
saveRDS(res_24, "results/res_24_GSE193977.rds")


# =====================================================================
# STEP 3 — GSE152782 (synovial fibroblasts) — author DE tables
# =====================================================================
f_hsf  <- "GSE152782/GSE152782_CHIKV_vs_Mock_ExpressionBrowser_HSF.xlsx"
f_oasf <- "GSE152782/GSE152782_CHIKV_vs_Mock_ExpressionBrowser_OASF.xlsx"
if (!file.exists(f_hsf) || !file.exists(f_oasf))
  getGEOSuppFiles("GSE152782", baseDir = ".")

hsf_raw  <- read_excel(f_hsf,  sheet = 1, guess_max = 50000)
oasf_raw <- read_excel(f_oasf, sheet = 1, guess_max = 50000)


# =====================================================================
# STEP 4 — GSE99992 (patient PBMCs, acute vs convalescent)
# =====================================================================
f_pbmc <- "GSE99992/GSE99992_BigTab.Timepoint.AllGenes.2017-04-25_Transcripts.csv.gz"
if (!file.exists(f_pbmc))
  getGEOSuppFiles("GSE99992", baseDir = ".")

pbmc_raw <- read.csv(gzfile(f_pbmc), stringsAsFactors = FALSE)


# =====================================================================
# STEP 5 — Unified per-gene induction table across 4 datasets
# =====================================================================
pick_max_abs <- function(x){ x <- x[!is.na(x)]; if (!length(x)) NA_real_ else x[which.max(abs(x))] }
safe_min     <- function(x){ x <- x[!is.na(x)]; if (!length(x)) NA_real_ else min(x) }

mdm <- as.data.frame(res_24) |>
  rownames_to_column("ens") |>
  filter(!is.na(symbol)) |>
  group_by(symbol) |>
  summarise(lfc_mdm  = pick_max_abs(log2FoldChange),
            padj_mdm = safe_min(padj), .groups = "drop") |>
  filter(!is.na(lfc_mdm) | !is.na(padj_mdm))

hsf <- hsf_raw |>
  transmute(symbol   = Name,
            lfc_hsf  = as.numeric(`CHIKV vs. Uninfected - Log fold change`),
            padj_hsf = as.numeric(`CHIKV vs. Uninfected - FDR p-value`)) |>
  filter(!is.na(symbol)) |>
  group_by(symbol) |>
  summarise(lfc_hsf  = pick_max_abs(lfc_hsf),
            padj_hsf = safe_min(padj_hsf), .groups = "drop") |>
  filter(!is.na(lfc_hsf) | !is.na(padj_hsf))

oasf <- oasf_raw |>
  transmute(symbol    = Name,
            lfc_oasf  = as.numeric(`CHIKV vs. Mock - Log fold change`),
            padj_oasf = as.numeric(`CHIKV vs. Mock - FDR p-value`)) |>
  filter(!is.na(symbol)) |>
  group_by(symbol) |>
  summarise(lfc_oasf  = pick_max_abs(lfc_oasf),
            padj_oasf = safe_min(padj_oasf), .groups = "drop") |>
  filter(!is.na(lfc_oasf) | !is.na(padj_oasf))

pbmc <- pbmc_raw |>
  transmute(symbol    = ext_gene,
            lfc_pbmc  = lgFCH_AcuteVsConv,
            padj_pbmc = fdrs_AcuteVsConv) |>
  filter(!is.na(symbol), symbol != "") |>
  group_by(symbol) |>
  summarise(lfc_pbmc  = pick_max_abs(lfc_pbmc),
            padj_pbmc = safe_min(padj_pbmc), .groups = "drop") |>
  filter(!is.na(lfc_pbmc) | !is.na(padj_pbmc))

gene_df <- mdm |>
  full_join(hsf,  by = "symbol") |>
  full_join(oasf, by = "symbol") |>
  full_join(pbmc, by = "symbol")

saveRDS(gene_df,  "results/gene_induction_table.rds")
write.csv(gene_df, "results/gene_induction_table.csv", row.names = FALSE)


# =====================================================================
# STEP 6 — Classify Meertens hits (Class I/II/III/U)
# =====================================================================
lfc_cols  <- c("lfc_mdm","lfc_hsf","lfc_oasf","lfc_pbmc")
padj_cols <- c("padj_mdm","padj_hsf","padj_oasf","padj_pbmc")
induced   <- function(lfc, padj) !is.na(lfc) & !is.na(padj) & lfc >  1 & padj < 0.05
repressed <- function(lfc, padj) !is.na(lfc) & !is.na(padj) & lfc < -1 & padj < 0.05

classify_hits <- function(hit_vec){
  gene_df |> filter(symbol %in% hit_vec) |>
    rowwise() |>
    mutate(n_tested = sum(!is.na(c_across(all_of(lfc_cols)))),
           n_up     = sum(induced  (c_across(all_of(lfc_cols)),
                                    c_across(all_of(padj_cols)))),
           n_down   = sum(repressed(c_across(all_of(lfc_cols)),
                                    c_across(all_of(padj_cols)))),
           mean_lfc = mean(c_across(all_of(lfc_cols)), na.rm = TRUE)) |>
    ungroup() |>
    mutate(class = case_when(
      n_tested == 0 ~ "no_data",
      n_up   >= 2   ~ "I_ISG_induced",
      n_down >= 2   ~ "III_suppressed",
      n_up   == 1   ~ "U_context_specific",
      TRUE          ~ "II_constitutive"))
}

votes_strict  <- classify_hits(meertens_strict)
votes_relaxed <- classify_hits(meertens_relaxed)

write.csv(votes_strict,  "results/meertens_strict_classified.csv",  row.names = FALSE)
write.csv(votes_relaxed, "results/meertens_relaxed_classified.csv", row.names = FALSE)
saveRDS(votes_relaxed,   "results/meertens_relaxed_classified.rds")


# =====================================================================
# STEP 7 — FIGURE 1 — Classification heatmap (relaxed set)
# =====================================================================
heat_df <- votes_relaxed |>
  dplyr::select(symbol, class, all_of(lfc_cols)) |>
  pivot_longer(all_of(lfc_cols), names_to = "dataset", values_to = "lfc") |>
  mutate(dataset = sub("lfc_","",dataset),
         dataset = factor(dataset, levels = c("mdm","hsf","oasf","pbmc")))

ord <- votes_relaxed |>
  arrange(factor(class, levels = c("I_ISG_induced","U_context_specific",
                                   "II_constitutive","III_suppressed","no_data")),
          desc(mean_lfc)) |> pull(symbol)

p1 <- ggplot(heat_df, aes(dataset, factor(symbol, levels = rev(ord)), fill = lfc)) +
  geom_tile(colour = "grey90") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       midpoint = 0, na.value = "grey85", name = "log2 FC") +
  facet_grid(class ~ ., scales = "free_y", space = "free_y") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 7),
        strip.text.y = element_text(angle = 0)) +
  labs(x = NULL, y = NULL,
       title = "Meertens CHIKV host factors — induction across 4 bulk datasets")
ggsave("results/Figure1_meertens_heatmap.pdf", p1,
       width = 7, height = max(6, length(meertens_relaxed)/4))


# =====================================================================
# STEP 8 — Baseline expression
# =====================================================================
mock_cols <- coldata$sample[coldata$group == "Mock"]
vsd       <- vst(dds, blind = TRUE)
mdm_expr  <- rowMeans(assay(vsd)[, mock_cols, drop = FALSE])
mdm_sym   <- as.data.frame(res_24)[match(names(mdm_expr), rownames(res_24)), "symbol"]

mdm_base <- data.frame(symbol = mdm_sym, expr_mdm = mdm_expr) |>
  filter(!is.na(symbol)) |>
  group_by(symbol) |>
  summarise(expr_mdm = max(expr_mdm), .groups = "drop")

mock_cols_hsf  <- grep("Mock.*RPKM", colnames(hsf_raw),  value = TRUE)
mock_cols_oasf <- grep("Mock.*RPKM", colnames(oasf_raw), value = TRUE)

hsf_base <- hsf_raw |>
  transmute(symbol = Name,
            rpkm_hsf = rowMeans(across(all_of(mock_cols_hsf),
                                       as.numeric), na.rm = TRUE)) |>
  filter(!is.na(symbol)) |>
  group_by(symbol) |>
  summarise(rpkm_hsf = max(rpkm_hsf, na.rm = TRUE), .groups = "drop")

oasf_base <- oasf_raw |>
  transmute(symbol = Name,
            rpkm_oasf = rowMeans(across(all_of(mock_cols_oasf),
                                        as.numeric), na.rm = TRUE)) |>
  filter(!is.na(symbol)) |>
  group_by(symbol) |>
  summarise(rpkm_oasf = max(rpkm_oasf, na.rm = TRUE), .groups = "drop")

base_df <- votes_relaxed |>
  dplyr::select(symbol, class, mean_lfc) |>
  left_join(mdm_base,  by = "symbol") |>
  left_join(hsf_base,  by = "symbol") |>
  left_join(oasf_base, by = "symbol")

write.csv(base_df, "results/meertens_baseline_expression.csv", row.names = FALSE)


# =====================================================================
# STEP 9 (robust) — DGIdb druggability
# =====================================================================
suppressPackageStartupMessages({
  library(httr); library(jsonlite); library(dplyr)
})
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# Make sure final_hits exists
if (!exists("final_hits")) {
  base_df <- read.csv("results/meertens_baseline_expression.csv", stringsAsFactors = FALSE)
  final_hits <- base_df$symbol[base_df$symbol != "MTRNR2L5"]
}
cat("Querying DGIdb for", length(final_hits), "genes:",
    paste(final_hits, collapse = ", "), "\n")

dgidb_query <- function(genes){
  q <- sprintf('{ genes(names: [%s]) {
                    nodes {
                      name
                      interactions {
                        drug { name conceptId }
                        interactionScore
                        interactionTypes { type }
                        sources { sourceDbName }
                      } } } }',
               paste(sprintf('"%s"', genes), collapse = ","))
  r <- httr::POST("https://dgidb.org/api/graphql",
                  body = list(query = q), encode = "json",
                  httr::add_headers("Content-Type" = "application/json"))
  cat("HTTP status:", httr::status_code(r), "\n")
  txt <- httr::content(r, as = "text", encoding = "UTF-8")
  if (httr::status_code(r) >= 400) { cat("Body:", substr(txt, 1, 500), "\n"); return(NULL) }
  jsonlite::fromJSON(txt, simplifyVector = FALSE)
}

res_dg <- dgidb_query(final_hits)
nodes <- res_dg$data$genes$nodes
cat("Nodes:", length(nodes),
    "  with interactions:", sum(sapply(nodes, function(g) length(g$interactions) > 0)), "\n")

nodes <- res_dg$data$genes$nodes
cat("Nodes returned:", length(nodes), "\n")
cat("Genes with interactions:",
    sum(sapply(nodes, function(g) length(g$interactions) > 0)), "/",
    length(nodes), "\n")

# Which 3 are missing?
returned <- sapply(nodes, function(g) g$name)
missing  <- setdiff(final_hits, returned)
cat("DGIdb returned:", paste(returned, collapse = ", "), "\n")
cat("Missing      :", paste(missing,  collapse = ", "), "\n")

# Build drug_df
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
drug_df <- do.call(rbind, lapply(nodes, function(g){
  if (!length(g$interactions)) return(NULL)
  do.call(rbind, lapply(g$interactions, function(i){
    data.frame(
      gene    = g$name,
      drug    = i$drug$name %||% NA_character_,
      score   = i$interactionScore %||% NA_real_,
      types   = paste(sapply(i$interactionTypes, `[[`, "type"), collapse = ";"),
      sources = paste(sapply(i$sources, `[[`, "sourceDbName"), collapse = ";"),
      stringsAsFactors = FALSE)
  }))
}))

drug_summary <- data.frame(gene = final_hits) |>
  dplyr::left_join(
    drug_df |> dplyr::group_by(gene) |>
      dplyr::summarise(n_drugs = dplyr::n_distinct(drug),
                       top_drugs = paste(unique(drug)[seq_len(min(5, dplyr::n_distinct(drug)))],
                                         collapse = "; "),
                       .groups = "drop"),
    by = "gene") |>
  dplyr::mutate(n_drugs   = ifelse(is.na(n_drugs), 0, n_drugs),
                druggable = n_drugs > 0) |>
  dplyr::arrange(dplyr::desc(n_drugs))

write.csv(drug_summary, "results/meertens_druggability_summary.csv", row.names = FALSE)
write.csv(drug_df,      "results/meertens_druggability_full.csv",   row.names = FALSE)
print(drug_summary)


# =====================================================================
# STEP 10 — FIGURE 2 — Druggability lollipop
# =====================================================================
ds <- drug_summary |>
  mutate(status = ifelse(druggable, "Druggable", "Untapped")) |>
  arrange(status, desc(n_drugs))
ds$gene <- factor(ds$gene, levels = rev(ds$gene))

p2 <- ggplot(ds, aes(x = n_drugs, y = gene, colour = status)) +
  geom_segment(aes(x = 0, xend = n_drugs, yend = gene), linewidth = 0.8) +
  geom_point(size = 4) +
  geom_text(aes(label = n_drugs), hjust = -0.8, size = 3.4, colour = "grey20") +
  scale_colour_manual(values = c("Druggable" = "#4C72B0",
                                 "Untapped"  = "#C44E52")) +
  scale_x_continuous(limits = c(-0.3, 6), breaks = 0:5,
                     expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Annotated drug interactions (DGIdb)", y = NULL, colour = NULL,
       title = "Druggability of CHIKV chokepoints",
       subtitle = "11 Meertens 2019 hits · DGIdb v5") +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "top",
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey40"))

ggsave("results/Figure2_druggability.pdf", p2, width = 6.5, height = 4.2)


# =====================================================================
# STEP 11 — GSE89408 synovium validation
# =====================================================================
gse_syn  <- getGEO("GSE89408", GSEMatrix = TRUE, getGPL = FALSE)[[1]]
meta_syn <- pData(gse_syn)

f_syn <- "GSE89408/GSE89408_GEO_count_matrix_rename.txt.gz"
if (!file.exists(f_syn))
  getGEOSuppFiles("GSE89408", baseDir = ".")

counts_syn <- read.delim(gzfile(f_syn), row.names = 1, check.names = FALSE) |>
  as.matrix()
mode(counts_syn) <- "integer"

normalize_label <- function(x){
  x <- tolower(x)
  x <- gsub("healthy", "normal", x)
  x <- gsub("osteoarthritis", "oa", x)
  x <- gsub("rheumatoid arthritis", "ra", x)
  x <- gsub("established", "estab", x)
  x <- gsub("tissue", "", x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  gsub("_+", "_", x)
}
count_key <- normalize_label(colnames(counts_syn))
title_key <- normalize_label(meta_syn$title)
idx <- match(count_key, title_key)

coldata_syn <- data.frame(
  sample  = colnames(counts_syn),
  disease = sub("^disease: ", "", meta_syn$characteristics_ch1.2[idx]),
  stringsAsFactors = FALSE)
rownames(coldata_syn) <- coldata_syn$sample
coldata_syn$group <- dplyr::recode(coldata_syn$disease,
                                   "Normal"                             = "Healthy",
                                   "Osteoarthritis"                     = "OA",
                                   "Rheumatoid arthritis (early)"       = "RA_early",
                                   "Rheumatoid arthritis (established)" = "RA_estab",
                                   .default = NA_character_)
coldata_syn <- coldata_syn[!is.na(coldata_syn$group), ]
coldata_syn$group <- factor(coldata_syn$group,
                            levels = c("Healthy","OA","RA_early","RA_estab"))
counts_syn <- counts_syn[, coldata_syn$sample]

dds_syn <- DESeqDataSetFromMatrix(counts_syn, colData = coldata_syn, design = ~ group)
dds_syn <- dds_syn[rowSums(counts(dds_syn) >= 10) >= 10, ]
dds_syn <- estimateSizeFactors(dds_syn)
vsd_syn <- vst(dds_syn, blind = TRUE)
expr_syn <- assay(vsd_syn)


# =====================================================================
# STEP 12 — FIGURE 3 — Chokepoint expression in RA vs healthy synovium
# =====================================================================
chokepoints <- c("FURIN","YBX1","ELAVL1","ELP5","POMT2","SLC35B2",
                 "B3GAT3","COA5","FHL1","GATAD1","PAPSS1")
present <- intersect(chokepoints, rownames(expr_syn))

df_choke <- expr_syn[present, , drop = FALSE] |>
  as.data.frame() |> rownames_to_column("gene") |>
  pivot_longer(-gene, names_to = "sample", values_to = "expr") |>
  left_join(coldata_syn[, c("sample","group")], by = "sample") |>
  mutate(druggable = ifelse(gene %in% c("FURIN","YBX1","ELAVL1","ELP5",
                                        "POMT2","SLC35B2"),
                            "Druggable", "Untapped"))
df_choke$gene <- factor(df_choke$gene, levels = intersect(chokepoints, present))

p3 <- ggplot(df_choke, aes(group, expr, fill = druggable)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85) +
  facet_wrap(~ gene, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c("Druggable" = "#4C72B0",
                               "Untapped"  = "#C44E52")) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "top",
        strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold")) +
  labs(x = NULL, y = "log2 normalized expression (VST)", fill = NULL,
       title = "CHIKV chokepoints are expressed in RA and healthy synovium",
       subtitle = "GSE89408 bulk RNA-seq, 202 biopsies: Healthy 28 / OA 22 / RA-early 57 / RA-established 95")
ggsave("results/Figure3_chokepoints_synovium.pdf", p3, width = 10, height = 7)

stat_syn <- df_choke |>
  group_by(gene) |>
  summarise(
    mean_HC    = mean(expr[group == "Healthy"]),
    mean_OA    = mean(expr[group == "OA"]),
    mean_eRA   = mean(expr[group == "RA_early"]),
    mean_eeRA  = mean(expr[group == "RA_estab"]),
    p_RA_vs_HC = wilcox.test(expr[group == "RA_estab"],
                             expr[group == "Healthy"])$p.value,
    .groups = "drop") |>
  mutate(padj_RA_vs_HC = p.adjust(p_RA_vs_HC, "BH")) |>
  arrange(desc(mean_eeRA))
write.csv(stat_syn, "results/chokepoints_synovium_stats.csv", row.names = FALSE)


# =====================================================================
# STEP 13 — Karlas 2016 siRNA screen (manual download expected)
# =====================================================================
karlas_xlsx  <- "data/karlas_2016_screen.xlsx"
karlas_sheet <- "best_4_siRNAs_for proviral_hits"
if (!file.exists(karlas_xlsx))
  stop("Download Karlas 2016 Supplementary Data 1 (xlsx) from Nature Comm paper ",
       "DOI:10.1038/ncomms11320 and save to ", karlas_xlsx)

karlas_raw  <- read_excel(karlas_xlsx, sheet = karlas_sheet,
                          skip = 2, col_names = FALSE)
karlas_hits <- karlas_raw[[2]] |>
  as.character() |> na.omit() |> unique() |> toupper()
karlas_hits <- karlas_hits[karlas_hits != "" & karlas_hits != "GENE SYMBOL"]
saveRDS(karlas_hits, "data/karlas_hits.rds")


# =====================================================================
# STEP 14 — Cross-screen classification + FIGURE 4 + FIGURE 5
# =====================================================================
intersect_mk <- intersect(meertens_relaxed, karlas_hits)
union_mk     <- union(meertens_relaxed, karlas_hits)

v_karlas <- classify_hits(karlas_hits)
v_both   <- classify_hits(intersect_mk)
v_union  <- classify_hits(union_mk)

write.csv(v_karlas, "results/karlas_classified.csv",       row.names = FALSE)
write.csv(v_both,   "results/intersection_classified.csv", row.names = FALSE)
write.csv(v_union,  "results/union_classified.csv",        row.names = FALSE)

# Figure 4 — Venn
pdf("results/Figure4_screen_overlap.pdf", width = 5.5, height = 5)
grid.newpage()
draw.pairwise.venn(
  area1      = length(karlas_hits),
  area2      = length(meertens_relaxed),
  cross.area = length(intersect_mk),
  category   = c("Karlas 2016 siRNA", "Meertens 2019 CRISPR"),
  fill       = c("#4C72B0","#C44E52"),
  alpha      = 0.6, cex = 1.3, cat.cex = 1,
  cat.pos    = c(-30, 30))
dev.off()

# Figure 5 — class composition per hit set
summary_df <- bind_rows(
  v_karlas |> dplyr::count(class) |> mutate(set = "Karlas"),
  v_union  |> dplyr::count(class) |> mutate(set = "Meertens \u222a Karlas")
) |>
  mutate(class = factor(class,
                        levels = c("I_ISG_induced","U_context_specific",
                                   "II_constitutive","III_suppressed","no_data")))
p5 <- ggplot(summary_df, aes(set, n, fill = class)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = c(
    "I_ISG_induced"      = "#b2182b",
    "U_context_specific" = "#f4a582",
    "II_constitutive"    = "#4C72B0",
    "III_suppressed"     = "#2166ac",
    "no_data"            = "grey70")) +
  theme_bw() +
  labs(x = NULL, y = "Number of hits", fill = NULL,
       title = "Cross-screen classification of CHIKV host-dependency factors",
       subtitle = "Meertens 2019 CRISPR and Karlas 2016 siRNA")
ggsave("results/Figure5_crossscreen_classification.pdf", p5,
       width = 7, height = 4.5)


# =====================================================================
# STEP 15 — OpenTargets: DepMap essentiality + SM tractability
# =====================================================================
ens_ids <- mapIds(org.Hs.eg.db, final_hits, "ENSEMBL", "SYMBOL",
                  multiVals = "first")

ot_query <- function(ens){
  q <- sprintf('{
    target(ensemblId: "%s") {
      approvedSymbol
      biotype
      tractability { label modality value }
      depMapEssentiality { screens { depmapId geneEffect } }
    }
  }', ens)
  r <- httr::POST("https://api.platform.opentargets.org/api/v4/graphql",
                  body = list(query = q), encode = "json",
                  httr::add_headers("Content-Type" = "application/json"))
  if (httr::status_code(r) >= 400) {
    message("HTTP ", httr::status_code(r), " for ", ens)
    return(NULL)
  }
  jsonlite::fromJSON(
    httr::content(r, as = "text", encoding = "UTF-8"),
    simplifyVector = FALSE)
}

ot_results <- lapply(ens_ids, function(id){
  if (is.na(id)) return(NULL)
  Sys.sleep(0.3)
  ot_query(id)
})
names(ot_results) <- final_hits
saveRDS(ot_results, "results/opentargets_raw.rds")
cat("Non-null results:",
    sum(!sapply(ot_results, is.null)), "/", length(ot_results), "\n")

ess_df <- do.call(rbind, lapply(names(ot_results), function(g){
  x <- ot_results[[g]]
  if (is.null(x) || is.null(x$data$target)) return(NULL)
  dm <- x$data$target$depMapEssentiality
  if (is.null(dm) || !length(dm))
    return(data.frame(gene = g, n_lines = 0, mean_effect = NA_real_,
                      pct_dependent = NA_real_, pct_strongly_essential = NA_real_))
  effs <- unlist(lapply(dm, function(d){
    if (is.null(d$screens)) return(NULL)
    sapply(d$screens, function(s) as.numeric(s$geneEffect %||% NA))
  }))
  effs <- effs[!is.na(effs)]
  data.frame(
    gene                   = g,
    n_lines                = length(effs),
    mean_effect            = if (length(effs)) mean(effs) else NA_real_,
    pct_dependent          = if (length(effs)) 100 * mean(effs < -0.5) else NA_real_,
    pct_strongly_essential = if (length(effs)) 100 * mean(effs < -1.0) else NA_real_
  )
}))
write.csv(ess_df, "results/opentargets_essentiality.csv", row.names = FALSE)

trac_df <- do.call(rbind, lapply(names(ot_results), function(g){
  x <- ot_results[[g]]
  if (is.null(x) || is.null(x$data$target$tractability)) return(NULL)
  tr <- x$data$target$tractability
  sm <- Filter(function(t) (t$modality %||% "") == "SM", tr)
  getflag <- function(lab) any(sapply(sm, function(t)
    isTRUE(t$value) && t$label == lab))
  data.frame(gene = g,
             approved_drug      = getflag("Approved Drug"),
             advanced_clinical  = getflag("Advanced Clinical"),
             phase1_clinical    = getflag("Phase 1 Clinical"),
             structure_w_ligand = getflag("Structure with Ligand"),
             high_quality_ligand = getflag("High-Quality Ligand"),
             high_quality_pocket = getflag("High-Quality Pocket"))
}))
write.csv(trac_df, "results/opentargets_tractability.csv", row.names = FALSE)

profile <- ess_df |> full_join(trac_df, by = "gene") |>
  mutate(
    dependency_flag = case_when(
      is.na(mean_effect)   ~ "unknown",
      mean_effect < -0.75  ~ "common essential (likely toxic to inhibit)",
      mean_effect < -0.5   ~ "cell-line dependent",
      TRUE                 ~ "non-essential (tolerable KO)"),
    sm_tractability = case_when(
      approved_drug       ~ "approved drug exists",
      advanced_clinical   ~ "advanced clinical",
      phase1_clinical     ~ "phase 1",
      high_quality_pocket | high_quality_ligand | structure_w_ligand ~ "pocket/ligand evidence",
      TRUE                ~ "no SM tractability signal")
  ) |>
  arrange(mean_effect)
write.csv(profile, "results/chokepoint_target_profile.csv", row.names = FALSE)


# =====================================================================
# STEP 16 — Cross-alphavirus literature coverage (EuropePMC) + FIGURE 6
# =====================================================================
viruses <- c(
  "chikungunya"    = "chikungunya virus",
  "Sindbis"        = "Sindbis virus",
  "Semliki Forest" = "Semliki Forest virus",
  "Ross River"     = "Ross River virus",
  "Mayaro"         = "Mayaro virus",
  "O'nyong-nyong"  = "O'nyong-nyong virus",
  "VEEV"           = "Venezuelan equine encephalitis",
  "EEEV"           = "Eastern equine encephalitis"
)
fhl1_viruses <- c("Sindbis virus","Semliki Forest virus",
                  "Ross River virus","Mayaro virus","O'nyong-nyong virus",
                  "Venezuelan equine encephalitis","Eastern equine encephalitis")

fhl1_check <- do.call(rbind, lapply(fhl1_viruses, function(v){
  Sys.sleep(0.2); europepmc_titles("FHL1", v, n = 3)
}))
write.csv(fhl1_check, "results/FHL1_crossalphavirus_papers.csv", row.names = FALSE)
print(fhl1_check)
europepmc_hits <- function(gene, virus){
  q <- sprintf('"%s" AND "%s" AND (infection OR replication OR "host factor" OR entry)',
               gene, virus)
  r <- httr::GET("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                 query = list(query = q, format = "json", pageSize = 1,
                              resultType = "lite"))
  if (httr::status_code(r) >= 400) return(0L)
  dat <- jsonlite::fromJSON(
    httr::content(r, as = "text", encoding = "UTF-8"))
  n <- suppressWarnings(as.integer(dat$hitCount))
  if (is.na(n)) 0L else n
}

mat <- matrix(0L, nrow = length(final_hits), ncol = length(viruses),
              dimnames = list(final_hits, names(viruses)))
for (g in final_hits){
  for (v_name in names(viruses)){
    mat[g, v_name] <- europepmc_hits(g, viruses[[v_name]])
    Sys.sleep(0.15)
  }
}
write.csv(mat, "results/cross_alphavirus_literature.csv")

df_cross <- as.data.frame(as.table(mat))
colnames(df_cross) <- c("gene","virus","hits")
df_cross$log_hits <- log10(df_cross$hits + 1)
non_chikv_sum <- rowSums(mat[, setdiff(colnames(mat), "chikungunya"), drop = FALSE])
df_cross$gene <- factor(df_cross$gene,
                        levels = names(sort(non_chikv_sum, decreasing = TRUE)))
df_cross$virus <- factor(df_cross$virus, levels = c("chikungunya",
                                                    setdiff(names(viruses), "chikungunya")))

p6 <- ggplot(df_cross, aes(virus, gene, fill = log_hits)) +
  geom_tile(colour = "grey90") +
  geom_text(aes(label = hits), size = 3) +
  scale_fill_gradient(low = "white", high = "#b2182b",
                      name = expression(log[10]~"hits")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  labs(x = NULL, y = NULL,
       title = "Cross-alphavirus literature coverage of CHIKV chokepoints",
       subtitle = "EuropePMC publication co-mentions with infection/replication context")
ggsave("results/Figure6_crossalphavirus.pdf", p6, width = 9, height = 5)


# =====================================================================
# STEP 17 — FHL1 cross-alphavirus spot check (hand-verifiable table)
# =====================================================================
europepmc_titles <- function(gene, virus, n = 3){
  q <- sprintf('"%s" AND "%s" AND (infection OR replication OR "host factor" OR entry)',
               gene, virus)
  r <- httr::GET("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                 query = list(query = q, format = "json", pageSize = n,
                              resultType = "lite", sort = "CITED desc"))
  if (httr::status_code(r) >= 400) return(NULL)
  dat <- jsonlite::fromJSON(
    httr::content(r, as = "text", encoding = "UTF-8"),
    simplifyVector = TRUE)
  if (is.null(dat$resultList$result)) return(NULL)
  d <- dat$resultList$result
  data.frame(
    gene  = gene, virus = virus,
    title = d$title, year = d$pubYear,
    journal = d$journalTitle,
    pmid  = d$pmid %||% rep(NA, nrow(d)),
    doi   = d$doi  %||% rep(NA, nrow(d)),
    cited = d$citedByCount %||% rep(0, nrow(d)),
    stringsAsFactors = FALSE)
}

fhl1_check <- do.call(rbind, lapply(fhl1_viruses, function(v){
  Sys.sleep(0.2); europepmc_titles("FHL1", v, n = 3)
}))
write.csv(fhl1_check, "results/FHL1_crossalphavirus_papers.csv", row.names = FALSE)

# =====================================================================
# STEP 18 — Threshold sensitivity analysis + FIGURE 7
# =====================================================================
all_hits <- union(meertens_relaxed, karlas_hits)

classify_grid <- function(lfc_thr, padj_thr, min_up_datasets){
  ind <- function(lfc, padj) !is.na(lfc) & !is.na(padj) & lfc > lfc_thr & padj < padj_thr
  gene_df |> dplyr::filter(symbol %in% all_hits) |>
    dplyr::rowwise() |>
    dplyr::mutate(n_up = sum(ind(dplyr::c_across(dplyr::all_of(lfc_cols)),
                                 dplyr::c_across(dplyr::all_of(padj_cols))))) |>
    dplyr::ungroup() |>
    dplyr::mutate(class = ifelse(n_up >= min_up_datasets,
                                 "I_ISG_induced", "II_constitutive_or_other")) |>
    dplyr::count(class)
}
grid <- expand.grid(lfc_thr        = c(0.5, 0.75, 1, 1.5, 2),
                    padj_thr       = c(0.01, 0.05, 0.1),
                    min_up_datasets = c(1, 2, 3),
                    stringsAsFactors = FALSE)

res_sens <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i){
  g <- grid[i, ]
  tab <- classify_grid(g$lfc_thr, g$padj_thr, g$min_up_datasets)
  n_I   <- tab$n[tab$class == "I_ISG_induced"]  %||% 0
  n_II  <- tab$n[tab$class == "II_constitutive_or_other"] %||% 0
  data.frame(g, n_I_induced = n_I,
             n_II_constitutive = n_II,
             pct_constitutive = 100 * n_II / (n_I + n_II))
}))
print(res_sens)

p7 <- ggplot(res_sens, aes(x = factor(lfc_thr), y = pct_constitutive,
                           colour = factor(padj_thr),
                           group  = interaction(padj_thr, min_up_datasets),
                           shape  = factor(min_up_datasets))) +
  geom_point(size = 3) + geom_line() +
  facet_wrap(~ paste0("min upregulated datasets = ", min_up_datasets)) +
  labs(x = "log2FC induction threshold",
       y = "% hits classified as Class II Constitutive",
       colour = "padj threshold", shape = "min datasets",
       title = "Classification robustness across threshold choices",
       subtitle = "130 Meertens \u222a Karlas CHIKV host-dependency factors") +
  theme_bw(base_size = 11) + ylim(60, 101)
ggsave("results/Figure7_threshold_sensitivity.pdf", p7, width = 9, height = 5)


# =====================================================================
# STEP 19 — Save session info
# =====================================================================
sink("results/sessionInfo.txt")
sessionInfo()
sink()
cat("\nDone. All outputs in results/\n")
sessionInfo()