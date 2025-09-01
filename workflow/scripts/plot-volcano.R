# ------------------------------------------------------------------------------
# Volcano plot with robust Ensembl mapping (biomaRt cache-safe + offline fallback)
# Uses species from config.yml: ref: species: <genus_species>
# ------------------------------------------------------------------------------

# --- Snakemake logging -------------------------------------------------------
log <- file(snakemake@log[[1]], open = "wt")
sink(log); sink(log, type = "message")

suppressPackageStartupMessages({
  library(cli)
  library(DESeq2)
  library(KernSmooth)
  library(biomaRt)
  library(ggplot2)
  library(ggrepel)
  library(BiocFileCache)
  library(AnnotationDbi)
  # NOTE: OrgDb package is loaded dynamically per species below (no fixed org.*.db here)
})

# --- Settings ----------------------------------------------------------------
KEEP_PROTEIN_CODING_ONLY <- TRUE   # set FALSE to keep all genes

# --- Species from config -----------------------------------------------------
species_cfg <- tolower(snakemake@config[["ref"]][["species"]])  # e.g., "homo_sapiens"
if (is.null(species_cfg) || !nzchar(species_cfg)) species_cfg <- "homo_sapiens"

to_ensembl_dataset <- function(genus_species) {
  # "homo_sapiens" -> "hsapiens_gene_ensembl"
  parts <- strsplit(gsub("[^a-z_]", "", tolower(genus_species)), "_")[[1]]
  if (length(parts) < 2) return("hsapiens_gene_ensembl")
  paste0(substr(parts[1], 1, 1), parts[2], "_gene_ensembl")
}

species_to_orgpkg <- function(genus_species) {
  # Map common species to OrgDb packages (extend if needed)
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
    "xenopus_tropicalis"        = "org.Xt.eg.db"  # may not be installed
  )
  pkg <- unname(map[genus_species])
  if (is.na(pkg)) return(NULL)
  pkg
}

SPECIES_DATASET <- to_ensembl_dataset(species_cfg)
ORGDB_PKG       <- species_to_orgpkg(species_cfg)

# Try loading the OrgDb package if we know it
orgdb <- NULL
if (!is.null(ORGDB_PKG)) {
  if (suppressWarnings(require(ORGDB_PKG, character.only = TRUE, quietly = TRUE))) {
    # org.*.eg.db object has the same name as the package
    orgdb <- get(ORGDB_PKG)
  } else {
    message("OrgDb package not installed for ", species_cfg, " (", ORGDB_PKG, "). Offline mapping will fall back to IDs.")
  }
} else {
  message("No OrgDb mapping rule for species '", species_cfg, "'. Offline mapping will fall back to IDs.")
}

# --- Load DESeq2 object ------------------------------------------------------
dds <- readRDS(snakemake@input[[1]])

# --- Contrast configuration --------------------------------------------------
contrast_config <- snakemake@config[["diffexp"]][["contrasts"]][[
  snakemake@wildcards[["contrast"]]
]]

if (length(contrast_config) == 2 && typeof(contrast_config) == "list") {
  if (!(contrast_config[["variable_of_interest"]] %in%
        names(snakemake@config[["diffexp"]][["variables_of_interest"]])))
  {
    cli_abort(c(
      "config.yaml: All variable_of_interest under `diffexp: contrasts:` must also exist under `diffexp: variables_of_interest:`.",
      "x" = "Missing: {contrast_config[['variable_of_interest']]}",
      "i" = "Check for typos."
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
  if (!(contrast_config[["variable_of_interest"]] %in%
        names(snakemake@config[["diffexp"]][["variables_of_interest"]])))
  {
    cli_abort(c(
      "config.yaml: All variable_of_interest under `diffexp: contrasts:` must also exist under `diffexp: variables_of_interest:`.",
      "x" = "Missing: {contrast_config[['variable_of_interest']]}",
      "i" = "Check for typos."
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
  cli_abort("Unsupported contrast specification in config.yaml.")
}

contrast_name <- if (is.character(contrast) && length(contrast) >= 3) {
  paste0(contrast[2], " vs ", contrast[3])
} else {
  "custom_contrast"
}

# --- Differential expression -------------------------------------------------
res <- results(dds, contrast = contrast)
res$gene <- rownames(res)

# --- biomaRt: safe cache, mirrors, retries ----------------------------------
bm_cache <- file.path(tempdir(), "biomart_cache")
dir.create(bm_cache, showWarnings = FALSE, recursive = TRUE)
options(biomaRt.cache = bm_cache)

if (exists("biomartCacheClear")) {
  try(biomartCacheClear(), silent = TRUE)
}

purge_ssl_duplicates <- function(cache_dir) {
  bfc <- BiocFileCache::BiocFileCache(cache = cache_dir, ask = FALSE)
  q <- BiocFileCache::bfcquery(bfc, "ensembl-ssl-settings", field = "rname")
  if (nrow(q) > 1) BiocFileCache::bfcdelete(bfc, q$rid)
  invisible(TRUE)
}

get_ensembl <- function(dataset) {
  purge_ssl_duplicates(bm_cache)
  tryCatch({
      useEnsembl(biomart = "ensembl", dataset = dataset)
    }, error = function(e1) {
      message("Primary Ensembl failed: ", conditionMessage(e1), " — trying mirrors...")
      purge_ssl_duplicates(bm_cache)
      for (m in c("useast", "uswest", "asia")) {
        out <- try(useEnsembl(biomart = "ensembl", dataset = dataset, mirror = m), silent = TRUE)
        if (!inherits(out, "try-error")) return(out)
      }
      stop(e1)
    }
  )
}

map_with_biomart <- function(gene_ids, dataset) {
  ensembl <- get_ensembl(dataset)
  ids_clean <- unique(sub("\\.\\d+$", "", gene_ids))
  for (i in 1:3) {
    res <- try(getBM(
      attributes = c("ensembl_gene_id", "external_gene_name", "gene_biotype"),
      filters    = "ensembl_gene_id",
      values     = ids_clean,
      mart       = ensembl
    ), silent = TRUE)
    if (!inherits(res, "try-error")) return(res)
    Sys.sleep(1.5 * i)
    purge_ssl_duplicates(bm_cache)
  }
  stop("biomaRt mapping failed after retries.")
}

# Try online mapping; if it fails, switch to robust offline mapping
mapping <- NULL
online_ok <- TRUE
try({ mapping <- map_with_biomart(rownames(res), SPECIES_DATASET) }, silent = TRUE)

# --- Offline mapping: robust multi-keytype, no-crash -------------------------
if (is.null(mapping)) {
  online_ok <- FALSE
  message("biomaRt unavailable; attempting offline mapping via OrgDb for ", species_cfg, ".")

  ids_raw   <- rownames(res)
  ids_clean <- sub("\\.\\d+$", "", ids_raw)

  if (!is.null(orgdb)) {
    try_keytypes <- c("ENSEMBL", "ENSEMBLTRANS", "ENSEMBLPROT",
                      "SYMBOL", "ALIAS", "ENTREZID", "REFSEQ")

    uniq_ids <- unique(ids_clean)
    best_sym <- setNames(rep(NA_character_, length(uniq_ids)), uniq_ids)

    for (kt in try_keytypes) {
      candidates <- switch(
        kt,
        ENSEMBL = uniq_ids,
        ENSEMBLTRANS = uniq_ids,
        ENSEMBLPROT = uniq_ids,
        ENTREZID = uniq_ids,
        REFSEQ = uniq_ids,
        SYMBOL = unique(c(ids_clean, ids_raw)),
        ALIAS  = unique(c(ids_clean, ids_raw)),
        uniq_ids
      )

      valid <- try(AnnotationDbi::keys(orgdb, keytype = kt), silent = TRUE)
      if (inherits(valid, "try-error") || length(valid) == 0) next
      cand_in <- intersect(candidates, valid)
      if (length(cand_in) == 0) next

      cand_map <- try(suppressWarnings(AnnotationDbi::mapIds(
        orgdb,
        keys      = cand_in,
        column    = "SYMBOL",
        keytype   = kt,
        multiVals = "first"
      )), silent = TRUE)
      if (inherits(cand_map, "try-error")) next

      cand_map <- cand_map[!is.na(cand_map)]
      if (length(cand_map) == 0) next

      fill_mask <- is.na(best_sym)
      if (any(fill_mask)) {
        to_fill <- names(best_sym)[fill_mask]
        if (kt %in% c("SYMBOL", "ALIAS")) {
          direct_hits <- intersect(to_fill, names(cand_map))
          if (length(direct_hits)) best_sym[direct_hits] <- unname(cand_map[direct_hits])
        } else {
          hits <- intersect(to_fill, names(cand_map))
          if (length(hits)) best_sym[hits] <- unname(cand_map[hits])
        }
      }
      if (mean(!is.na(best_sym)) >= 0.30 || sum(!is.na(best_sym)) >= 10) break
    }

    best_sym[is.na(best_sym) | best_sym == ""] <- names(best_sym)[is.na(best_sym) | best_sym == ""]
    mapping <- data.frame(
      ensembl_gene_id    = names(best_sym),
      external_gene_name = unname(best_sym),
      gene_biotype       = NA_character_,
      stringsAsFactors   = FALSE
    )
  } else {
    # No OrgDb available: fallback to identity labels
    message("No OrgDb available; using cleaned IDs as labels.")
    mapping <- data.frame(
      ensembl_gene_id    = unique(ids_clean),
      external_gene_name = unique(ids_clean),
      gene_biotype       = NA_character_,
      stringsAsFactors   = FALSE
    )
  }
}

# --- Optional protein-coding-only filter (online only, needs biotypes) -------
if (KEEP_PROTEIN_CODING_ONLY && online_ok) {
  keep_ids <- mapping$ensembl_gene_id[mapping$gene_biotype == "protein_coding"]
  res <- res[sub("\\.\\d+$", "", rownames(res)) %in% keep_ids, , drop = FALSE]
  mapping <- mapping[mapping$ensembl_gene_id %in% sub("\\.\\d+$", "", rownames(res)), , drop = FALSE]
} else if (KEEP_PROTEIN_CODING_ONLY && !online_ok) {
  message("Protein-coding filter skipped (offline mapping / no biotypes).")
}

# --- Attach symbols to results (fallback to Ensembl if missing) --------------
ens2sym <- setNames(mapping$external_gene_name, mapping$ensembl_gene_id)
res$symbol <- ens2sym[sub("\\.\\d+$", "", rownames(res))]
res$symbol[is.na(res$symbol) | res$symbol == ""] <- sub("\\.\\d+$", "", rownames(res))

# --- Volcano thresholds ------------------------------------------------------
res$threshold <- "No change"
ok <- !is.na(res$padj) & !is.na(res$log2FoldChange)
res$threshold[ ok & res$padj < 0.05 & res$log2FoldChange >  1] <- "Upregulated"
res$threshold[ ok & res$padj < 0.05 & res$log2FoldChange < -1] <- "Downregulated"

highlight <- res[ ok & res$padj < 0.05 & abs(res$log2FoldChange) > 1, , drop = FALSE]
topN <- head(highlight[order(abs(highlight$log2FoldChange), decreasing = TRUE), ], 25)

# --- Plots -------------------------------------------------------------------
p_lab <- ggplot(res, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = threshold), alpha = 0.5) +
  geom_text_repel(
    data = topN,
    aes(label = symbol),
    size = 3,
    max.overlaps = 20
  ) +
  scale_color_manual(values = c("Upregulated" = "blue",
                                "Downregulated" = "red",
                                "No change" = "gray")) +
  theme_bw(base_size = 14) +
  labs(title = paste0("Volcano: ", contrast_name),
       x = "log2 Fold Change",
       y = "-log10 adjusted p-value") +
  theme(
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_blank(),
    legend.position = "right"
  )

ggsave(filename = snakemake@output[[2]], plot = p_lab, width = 6, height = 5)

p_unlab <- ggplot(res, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = threshold), alpha = 0.5) +
  scale_color_manual(values = c("Upregulated" = "blue",
                                "Downregulated" = "red",
                                "No change" = "gray")) +
  theme_bw(base_size = 14) +
  labs(title = paste0("Volcano: ", contrast_name),
       x = "log2 Fold Change",
       y = "-log10 adjusted p-value") +
  theme(
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.title = element_blank(),
    legend.position = "right"
  )

ggsave(filename = snakemake@output[[1]], plot = p_unlab, width = 6, height = 5)

# --- Close logs --------------------------------------------------------------
sink(type = "message"); sink()
close(log)
