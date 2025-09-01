# ------------------------------------------------------------------------------
# DE heatmap (Snakemake)
# Writes a PNG heatmap of top DE genes for the requested contrast
# Uses species from config.yml: ref: species: <genus_species> (e.g., homo_sapiens)
# ------------------------------------------------------------------------------

# --- Snakemake logging ---
log <- file(snakemake@log[[1]], open = "wt")
sink(log)
sink(log, type = "message")

# --- Libraries ---
suppressPackageStartupMessages({
  library(cli)
  library(DESeq2)
  library(KernSmooth)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(AnnotationDbi)
  library(matrixStats)
})

# --- Species from config (dynamic OrgDb) ---
species_cfg <- tolower(snakemake@config[["ref"]][["species"]])
if (is.null(species_cfg) || !nzchar(species_cfg)) species_cfg <- "homo_sapiens"

species_to_orgpkg <- function(genus_species) {
  map <- c(
    "homo_sapiens"              = "org.Hs.eg.db",
    "mus_musculus"              = "org.Mm.eg.db",
    "rattus_norvegicus"         = "org.Rn.eg.db",
    "danio_rerio"               = "org.Dr.eg.db",
    "drosophila_melanogaster"   = "org.Dm.eg.db",
    "caenorhabditis_elegans"    = "org.Ce.eg.db",
    "saccharomyces_cerevisiae"  = "org.Sc.sgd.db",
    "arabidopsis_thaliana"      = "org.At.tair.db",
    "bos_taurus"                = "org.Bt.eg.db",
    "gallus_gallus"             = "org.Gg.eg.db",
    "macaca_mulatta"            = "org.Mmu.eg.db",
    "monodelphis_domestica"     = "org.Md.eg.db",
    "oryzias_latipes"           = "org.Ol.eg.db",
    "pan_troglodytes"           = "org.Pt.eg.db",
    "sus_scrofa"                = "org.Ss.eg.db",
    "canis_lupus_familiaris"    = "org.Cf.eg.db",
    "equus_caballus"            = "org.Ec.eg.db",
    "xenopus_tropicalis"        = "org.Xt.eg.db"
  )
  pkg <- unname(map[genus_species])
  if (is.na(pkg)) return(NULL)
  pkg
}

ORGDB_PKG <- species_to_orgpkg(species_cfg)
orgdb <- NULL
if (!is.null(ORGDB_PKG)) {
  if (suppressWarnings(require(ORGDB_PKG, character.only = TRUE, quietly = TRUE))) {
    orgdb <- get(ORGDB_PKG)
  } else {
    message("OrgDb package not installed for ", species_cfg, " (", ORGDB_PKG, "). Using IDs as labels.")
  }
} else {
  message("No OrgDb mapping rule for species '", species_cfg, "'. Using IDs as labels.")
}

# --- Inputs ---
dds <- readRDS(snakemake@input[[1]])

# --- Contrast configuration ---
contrast_config <- snakemake@config[["diffexp"]][["contrasts"]][[
  snakemake@wildcards[["contrast"]]
]]

if (length(contrast_config) == 2 && typeof(contrast_config) == "list") {
  if (!(contrast_config[["variable_of_interest"]] %in% names(
    snakemake@config[["diffexp"]][["variables_of_interest"]])
  )) {
    cli_abort(c(
      "config.yaml: All variable_of_interest entries under `diffexp: contrasts:`",
      " " = "must also exist under `diffexp: variables_of_interest:`.",
      "x" = "Could not find variable_of_interest: {contrast_config[['variable_of_interest']]}",
      " " = "It was not among the `diffexp: variables_of_interest:`",
      " " = "{names(snakemake@config[['diffexp']][['variables_of_interest']])}",
      "i" = "Check for typos in the contrasts' `variable_of_interest:` entries."
    ))
  }
  contrast <- c(
    contrast_config[["variable_of_interest"]],
    contrast_config[["level_of_interest"]],
    snakemake@config[["diffexp"]][["variables_of_interest"]][[
      contrast_config[["variable_of_interest"]]
    ]][["base_level"]]
  )
} else if (length(contrast_config) == 3 && typeof(contrast_config) == "list") {
  if (!(contrast_config[["variable_of_interest"]] %in% names(
    snakemake@config[["diffexp"]][["variables_of_interest"]])
  )) {
    cli_abort(c(
      "config.yaml: All variable_of_interest entries under `diffexp: contrasts:`",
      " " = "must also exist under `diffexp: variables_of_interest:`.",
      "x" = "Could not find variable_of_interest: {contrast_config[['variable_of_interest']]}",
      " " = "It was not among the `diffexp: variables_of_interest:`",
      " " = "{names(snakemake@config[['diffexp']][['variables_of_interest']])}",
      "i" = "Check for typos in the contrasts' `variable_of_interest:` entries."
    ))
  }
  contrast <- c(
    contrast_config[["variable_of_interest"]],
    contrast_config[["level_of_interest"]],
    contrast_config[["base_level"]]
  )
} else if (length(contrast_config) == 1 && typeof(contrast_config) == "character") {
  contrast <- eval(parse(text = contrast_config))
} else {
  cli_abort(c(
    "Invalid contrast_config structure.",
    "i" = "Provide a 2- or 3-field list, or a single character expression."
  ))
}

# --- DE results ---
res <- results(dds, contrast = contrast)
res$gene <- rownames(res)

# --- ID → SYMBOL mapping (via species-specific OrgDb if available) ---
ids_raw   <- rownames(res)
ids_clean <- sub("\\.\\d+$", "", ids_raw) # strip Ensembl version suffixes

# Broader Ensembl prefix detection (works for ENSG, ENSMUSG, ENSDARG, etc.)
guess_keytype <- function(ids) {
  if (all(grepl("^ENS[A-Z]+G", ids))) return("ENSEMBL")
  if (all(grepl("^ENS[A-Z]+T", ids))) return("ENSEMBLTRANS")
  if (all(grepl("^ENS[A-Z]+P", ids))) return("ENSEMBLPROT")
  return("SYMBOL")
}

safe_mapids <- function(db, keys, keytype) {
  if (is.null(db)) {
    # No OrgDb: return NAs; caller will fallback to IDs
    return(setNames(rep(NA_character_, length(keys)), keys))
  }
  suppressMessages(
    suppressWarnings(
      tryCatch(
        AnnotationDbi::mapIds(db,
                              keys = keys,
                              column = "SYMBOL",
                              keytype = keytype,
                              multiVals = "first"),
        error = function(e) setNames(rep(NA_character_, length(keys)), keys)
      )
    )
  )
}

kt <- guess_keytype(ids_clean)
sym <- safe_mapids(orgdb, ids_clean, kt)

# Fill with a few fallbacks if many NAs
if (mean(is.na(sym)) > 0.5 && !is.null(orgdb)) {
  for (alt in c("ENSEMBL", "ALIAS", "SYMBOL", "ENTREZID", "REFSEQ")) {
    alt_map <- safe_mapids(orgdb, ids_clean, alt)
    fill <- is.na(sym) & !is.na(alt_map)
    sym[fill] <- alt_map[fill]
  }
}

# Final fallback: cleaned ID
sym[is.na(sym) | sym == ""] <- ids_clean[is.na(sym) | sym == ""]
res$symbol <- unname(sym)

# --- Human-readable contrast name for plot title ---
if (is.character(contrast) && length(contrast) >= 3) {
  contrast_name <- paste(contrast[2], "vs", contrast[3], sep = "_")
} else {
  contrast_name <- "custom_contrast"
}

# --- Choose safe transformation: exact VST when dataset is small/sparse ---
mn <- rowMeans(counts(dds, normalized = TRUE))
n_high <- sum(mn > 5, na.rm = TRUE)

if (is.na(n_high) || n_high < 1000) {
  vsd <- varianceStabilizingTransformation(dds, blind = FALSE)
} else {
  vsd <- vst(dds, blind = FALSE, nsub = min(1000, n_high))
}

# --- Select genes for the heatmap ---
sig <- res[!is.na(res$padj) & res$padj < 0.05, ]

if (nrow(sig) >= 2) {
  sig <- sig[order(sig$padj, -abs(sig$log2FoldChange)), , drop = FALSE]
  top_ids <- head(rownames(sig), 50)
} else {
  mat_all <- assay(vsd)
  rv <- matrixStats::rowVars(mat_all)
  ord <- order(rv, decreasing = TRUE)
  keep <- head(ord[!is.na(rv[ord])], 50)
  top_ids <- rownames(mat_all)[keep]
}

# Ensure at least 2 rows for clustering
if (length(top_ids) < 2) {
  mat_all <- assay(vsd)
  rv <- matrixStats::rowVars(mat_all)
  ord <- order(rv, decreasing = TRUE)
  extra <- setdiff(rownames(mat_all)[ord], top_ids)
  top_ids <- unique(c(top_ids, head(extra, 2)))
}

mat <- assay(vsd)[top_ids, , drop = FALSE]
mat <- mat - rowMeans(mat)

# Row labels as symbols (fall back to IDs where missing); ensure uniqueness
row_syms <- ifelse(is.na(res[top_ids, "symbol"]) | res[top_ids, "symbol"] == "",
                   top_ids, res[top_ids, "symbol"])
rownames(mat) <- make.unique(row_syms)

# --- Column annotation: use the actual variable_of_interest from the contrast ---
if (is.character(contrast) && length(contrast) >= 1 && contrast[1] %in% colnames(colData(dds))) {
  var_of_interest <- contrast[1]
} else if ("condition" %in% colnames(colData(dds))) {
  var_of_interest <- "condition"
} else {
  cd <- as.data.frame(colData(dds))
  fac_cols <- names(cd)[vapply(cd, is.factor, logical(1))]
  var_of_interest <- if (length(fac_cols)) fac_cols[1] else colnames(cd)[1]
}

annotation_col <- as.data.frame(colData(dds)[, var_of_interest, drop = TRUE])
colnames(annotation_col) <- var_of_interest
row.names(annotation_col) <- colnames(dds)

# --- Plot ---
pheatmap(mat,
         annotation_col = annotation_col,
         cluster_rows = TRUE,
         show_rownames = TRUE,
         cluster_cols = TRUE,
         show_colnames = TRUE,
         fontsize_row = 7,
         fontsize_col = 10,
         filename = snakemake@output[[1]],
         width = 10,
         height = 8,
         main = paste0("Top DE genes: ", contrast_name))

# --- End logging ---
sink(type = "message"); sink()
close(log)
