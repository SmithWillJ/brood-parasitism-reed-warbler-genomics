###########################################################
# Reed warbler parasitism

# 1. Candidate SNPs per method (LFMM, RDA, pRDA) and overlap
# 2. Overlap between methods for every predictor
# 3. Candidate gene names
# 4. Manhattan plot coloured by method
# 5. Genotypes and site-level allele frequencies
# 6. Allele-frequency diagnostics (reviewer request)
# 7. Figure: A = Manhattan, B/C = pRDA ordinations
###########################################################

library(tidyverse)
library(LEA)
library(vegan)
library(patchwork)

root <- "/filepath/RDA_inputs"
het  <- "0.5"
d    <- file.path(root, paste0("het_", het))

f_geno     <- file.path(d, "populations.snps.chromfilt.ABfilt.maxmiss0.8.recode.geno")
f_vcf_ids  <- file.path(root, paste0("vcf_samples_", het, ".txt"))
f_sample   <- file.path(d, "sample_info2_with_climate.csv")
f_manh     <- file.path(d, "manhattan_data.csv")
f_lfmm     <- file.path(d, "candidates_with_permutation_support.csv")
f_rda      <- file.path(d, "RDA_out/RDA_candidates.csv")
f_prda     <- file.path(d, "RDA_out/pRDA_candidates.csv")
f_gff      <- "/filepath/acrocephalus_scirpaceus.gff3"
f_vcf      <- file.path(d, "populations.snps.chromfilt.ABfilt.maxmiss0.8.recode.vcf")
f_scafmap  <- file.path(root, "scaffold_map.tsv")
out_dir    <- file.path(d, "genes_AF_out")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

focus_pred   <- "parasit"
flank_bp     <- 0
n_top_snps   <- 16
bin_col      <- "parasit_yes"
win_bp       <- 1e6
loc_col      <- "loc"
f_map        <- "/filepath/map_info.csv"
preds        <- c("bio13", "bio15", "bio4", "bio8", "lat", "parasit")
n_pcs        <- 3
f_prda_model <- file.path(d, "RDA_out/pRDA_model.rds")

method_cols <- c(
  LFMM = "#1b9e77",
  RDA = "#d95f02",
  pRDA = "#7570b3",
  Shared = "black"
)

#### SNP table ####

manh <- read.csv(f_manh, check.names = FALSE)

snp_tab <- manh %>%
  transmute(
    snp = as.integer(SNP),
    scaffold = V1,
    bp = V2,
    chr_idx = V3,
    p_focus = if (is.null(focus_pred)) NA_real_ else .data[[focus_pred]]
  )

stopifnot(nrow(snp_tab) == 17519, !anyNA(snp_tab$snp))
n_snps_total <- nrow(snp_tab)

lfmm <- read.csv(f_lfmm) %>%
  filter(fdr_candidate) %>%
  transmute(
    snp = snp_index,
    predictor,
    method = "LFMM",
    joint_support
  )

rda <- read.csv(f_rda) %>%
  transmute(snp, predictor, method = "RDA")

prda <- read.csv(f_prda) %>%
  transmute(snp, predictor, method = "pRDA")

cand_all <- bind_rows(lfmm, rda, prda)

cand <- if (is.null(focus_pred)) {
  cand_all
} else {
  filter(cand_all, predictor == focus_pred)
}

cand_sum <- cand %>%
  group_by(snp) %>%
  summarise(
    methods = paste(sort(unique(method)), collapse = "+"),
    n_methods = n_distinct(method),
    predictors = paste(sort(unique(predictor)), collapse = ","),
    LFMM_joint_perm_support = any(joint_support %in% TRUE),
    .groups = "drop"
  ) %>%
  left_join(snp_tab, by = "snp") %>%
  arrange(desc(n_methods), scaffold, bp)

write.csv(
  cand_sum,
  file.path(out_dir, "candidate_snps_by_method.csv"),
  row.names = FALSE
)

cat("\nCandidates per method (focus =", ifelse(is.null(focus_pred), "all", focus_pred), "):\n")
print(cand %>% distinct(snp, method) %>% count(method))
print(cand_sum %>% count(methods, name = "n_snps") %>% arrange(desc(n_snps)))


#### overlap between methods for every predictor ####

overlap_by_pred <- cand_all %>%
  distinct(snp, predictor, method) %>%
  group_by(predictor) %>%
  summarise(
    LFMM = n_distinct(snp[method == "LFMM"]),
    RDA = n_distinct(snp[method == "RDA"]),
    pRDA = n_distinct(snp[method == "pRDA"]),
    LFMM_RDA = length(intersect(snp[method == "LFMM"], snp[method == "RDA"])),
    LFMM_pRDA = length(intersect(snp[method == "LFMM"], snp[method == "pRDA"])),
    RDA_pRDA = length(intersect(snp[method == "RDA"], snp[method == "pRDA"])),
    .groups = "drop"
  ) %>%
  mutate(
    exp_LFMM_RDA = round(LFMM * RDA / n_snps_total, 2),
    exp_LFMM_pRDA = round(LFMM * pRDA / n_snps_total, 2),
    exp_RDA_pRDA = round(RDA * pRDA / n_snps_total, 2)
  )

cat("\nCandidates and between-method overlap per predictor:\n")
print(as.data.frame(overlap_by_pred))

write.csv(
  overlap_by_pred,
  file.path(out_dir, "overlap_by_predictor.csv"),
  row.names = FALSE
)

#### gene names ####

smap <- read_tsv(f_scafmap, show_col_types = FALSE)

stopifnot(all(unique(snp_tab$scaffold) %in% smap$genbank))

gff_genes <- read_tsv(
  f_gff,
  comment = "##",
  col_names = FALSE,
  show_col_types = FALSE,
  col_select = c(X1, X3, X4, X5, X9)
) %>%
  filter(X3 == "gene") %>%
  transmute(
    name = X1,
    g_start = X4,
    g_end = X5,
    gene_id = str_match(X9, "(?:^|;)ID=([^;]+)")[, 2],
    gene_name = str_match(X9, "(?:^|;)gene_name=([^;]+)")[, 2],
    biotype = str_match(X9, "(?:^|;)gene_biotype=([^;]+)")[, 2]
  )

snp_gene <- cand_sum %>%
  dplyr::select(snp, scaffold, bp, methods, n_methods) %>%
  left_join(
    smap %>% dplyr::select(genbank, name),
    by = c("scaffold" = "genbank")
  ) %>%
  inner_join(gff_genes, by = "name", relationship = "many-to-many") %>%
  filter(bp >= g_start - flank_bp, bp <= g_end + flank_bp) %>%
  mutate(annotated = !str_detect(gene_name, "^LOC\\d+$"))

write.csv(
  snp_gene,
  file.path(out_dir, "candidate_snp_gene_table.csv"),
  row.names = FALSE
)

gene_sum <- snp_gene %>%
  group_by(gene_name, gene_id, biotype, annotated) %>%
  summarise(
    n_snps = n_distinct(snp),
    snps = paste(sort(unique(snp)), collapse = ","),
    methods = paste(
      sort(unique(unlist(str_split(methods, "\\+")))),
      collapse = "+"
    ),
    max_methods_per_snp = max(n_methods),
    .groups = "drop"
  ) %>%
  arrange(desc(max_methods_per_snp), desc(n_snps))

write.csv(
  gene_sum,
  file.path(out_dir, "candidate_genes_summary.csv"),
  row.names = FALSE
)

cat(
  "\nCandidate SNPs:", nrow(cand_sum),
  "| in a gene:", n_distinct(snp_gene$snp),
  "| named (non-LOC) genes:", sum(gene_sum$annotated), "\n"
)

gene_methods <- snp_gene %>%
  separate_rows(methods, sep = "\\+") %>%
  distinct(gene_name, methods)

shared_genes <- gene_methods %>%
  count(gene_name, name = "n_methods") %>%
  filter(n_methods >= 2)

write.csv(
  shared_genes,
  file.path(out_dir, "genes_shared_across_methods.csv"),
  row.names = FALSE
)

joint_snps <- cand_all %>%
  filter(method == "LFMM", joint_support %in% TRUE) %>%
  group_by(snp) %>%
  summarise(
    joint_predictor = paste(unique(predictor), collapse = ","),
    .groups = "drop"
  )

snp_method_gene <- cand %>%
  distinct(snp, method, predictor) %>%
  left_join(
    snp_tab %>% dplyr::select(snp, scaffold, bp),
    by = "snp"
  ) %>%
  left_join(
    snp_gene %>% distinct(snp, gene_name, gene_id, biotype, annotated),
    by = "snp"
  ) %>%
  left_join(joint_snps, by = "snp") %>%
  mutate(
    gene_status = case_when(
      is.na(gene_name) ~ "intergenic",
      annotated ~ "named",
      TRUE ~ "unnamed (LOC)"
    ),
    LFMM_joint_support = method == "LFMM" & !is.na(joint_predictor)
  ) %>%
  arrange(method, desc(LFMM_joint_support), gene_status, gene_name)

write.csv(
  snp_method_gene,
  file.path(out_dir, "candidate_snps_genes_by_method.csv"),
  row.names = FALSE
)

genes_by_method <- snp_method_gene %>%
  filter(gene_status != "intergenic") %>%
  group_by(method, gene_name, gene_id, biotype, gene_status) %>%
  summarise(
    n_snps = n_distinct(snp),
    snps = paste(sort(unique(snp)), collapse = ","),
    LFMM_joint_support = any(LFMM_joint_support),
    .groups = "drop"
  ) %>%
  arrange(method, desc(LFMM_joint_support), gene_status, gene_name)

write.csv(
  genes_by_method,
  file.path(out_dir, "genes_by_method.csv"),
  row.names = FALSE
)

cat("\nGenes per method and name status:\n")
print(genes_by_method %>% count(method, gene_status))

cat("\nLFMM strong-support (joint permutation) SNP(s):\n")
print(
  snp_method_gene %>%
    filter(LFMM_joint_support) %>%
    dplyr::select(
      snp, predictor, joint_predictor,
      scaffold, bp, gene_name, gene_status
    )
)

#### manhattan plot ####

chr_info <- snp_tab %>%
  group_by(scaffold) %>%
  summarise(len = max(bp), .groups = "drop") %>%
  left_join(
    smap %>% dplyr::select(genbank, chr),
    by = c("scaffold" = "genbank")
  ) %>%
  mutate(chr_idx = suppressWarnings(as.numeric(chr))) %>%
  arrange(chr_idx) %>%
  mutate(
    offset = lag(cumsum(len + 5e6), default = 0),
    shade = chr_idx %% 2
  )

man <- snp_tab %>%
  left_join(
    chr_info %>% dplyr::select(scaffold, offset, shade),
    by = "scaffold"
  ) %>%
  mutate(
    x = bp + offset,
    y = -log10(p_focus)
  ) %>%
  left_join(
    cand_sum %>% dplyr::select(snp, methods, n_methods),
    by = "snp"
  ) %>%
  mutate(
    grp = case_when(
      methods == "LFMM+pRDA+RDA" ~ "LFMM + RDA + pRDA",
      !is.na(methods) ~ "RDA and/or pRDA",
      TRUE ~ "none"
    )
  )

axis_df <- chr_info %>%
  mutate(
    mid = offset + len / 2,
    axis_lab = ifelse(
      !is.na(chr_idx) & chr_idx <= 25,
      as.character(chr_idx),
      ""
    )
  )

snp_label <- snp_gene %>%
  filter(annotated) %>%
  group_by(snp) %>%
  summarise(
    gene_lab = paste(unique(gene_name), collapse = "/"),
    .groups = "drop"
  )

man_lab <- man %>%
  filter(grp != "none") %>%
  inner_join(snp_label, by = "snp")

x_lim <- c(0, max(chr_info$offset + chr_info$len))

win <- snp_tab %>%
  left_join(
    chr_info %>% dplyr::select(scaffold, offset),
    by = "scaffold"
  ) %>%
  mutate(w = floor(bp / win_bp)) %>%
  count(scaffold, offset, w, name = "n_snps")

win_all <- chr_info %>%
  dplyr::select(scaffold, offset, len) %>%
  mutate(w = purrr::map(len, ~ 0:floor(.x / win_bp))) %>%
  unnest(w) %>%
  left_join(
    win %>% dplyr::select(scaffold, w, n_snps),
    by = c("scaffold", "w")
  ) %>%
  mutate(
    n_snps = replace_na(n_snps, 0),
    x = offset + (w + 0.5) * win_bp
  )

write.csv(
  win_all %>% dplyr::select(scaffold, w, n_snps),
  file.path(out_dir, "snps_per_window.csv"),
  row.names = FALSE
)

heat_plot <- ggplot(win_all, aes(x, y = 1, fill = n_snps)) +
  geom_tile(width = win_bp, height = 1) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "yellow",
    midpoint = median(win_all$n_snps[win_all$n_snps > 0]),
    name = "SNP count"
  ) +
  scale_x_continuous(
    breaks = axis_df$mid,
    labels = axis_df$axis_lab,
    limits = x_lim,
    expand = c(0, 0)
  ) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.text.x = element_text(size = 6),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y = element_blank()
  ) +
  xlab("Chromosome")

if (!is.null(focus_pred)) {
  
  add_labels <- if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_text_repel(
      data = man_lab,
      aes(x, y, label = gene_lab),
      size = 2.5,
      fontface = "italic",
      min.segment.length = 0,
      segment.size = 0.2,
      max.overlaps = Inf,
      seed = 1
    )
  } else {
    geom_text(
      data = man_lab,
      aes(x, y, label = gene_lab),
      size = 2.5,
      fontface = "italic",
      vjust = -0.8
    )
  }
  
  man_plot <- ggplot() +
    geom_point(
      data = filter(man, grp == "none", shade == 0),
      aes(x, y),
      colour = "grey75",
      size = 0.4
    ) +
    geom_point(
      data = filter(man, grp == "none", shade == 1),
      aes(x, y),
      colour = "grey45",
      size = 0.4
    ) +
    geom_point(
      data = filter(man, grp == "LFMM + RDA + pRDA"),
      aes(x, y),
      colour = "#d95f02",
      size = 2.5
    ) +
    geom_point(
      data = filter(man, grp == "RDA and/or pRDA"),
      aes(x, y),
      colour = "#7570b3",
      size = 1.8
    ) +
    add_labels +
    scale_x_continuous(limits = x_lim, expand = c(0, 0)) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank()
    ) +
    ylab(bquote(-log[10](italic(p)[LFMM]) ~ "(" * .(focus_pred) * ")")) +
    geom_point(
      data = tibble(
        x = NA_real_,
        y = NA_real_,
        category = factor(
          c("LFMM + RDA + pRDA", "RDA and/or pRDA"),
          levels = c("LFMM + RDA + pRDA", "RDA and/or pRDA")
        )
      ),
      aes(x, y, colour = category),
      inherit.aes = FALSE
    ) +
    scale_colour_manual(
      name = "Candidate category",
      values = c(
        "LFMM + RDA + pRDA" = "#d95f02",
        "RDA and/or pRDA" = "#7570b3"
      )
    )
  
  panel_A <- man_plot / heat_plot +
    plot_layout(heights = c(10, 1))
  
  ggsave(
    file.path(out_dir, "manhattan_by_method.png"),
    panel_A,
    width = 13,
    height = 5,
    dpi = 300
  )
  
  ggsave(
    file.path(out_dir, "manhattan_by_method.pdf"),
    panel_A,
    width = 13,
    height = 5,
    device = cairo_pdf
  )
}

#### genotypes, sites, site-level allele frequencies ####

geno <- read.geno(f_geno)
geno[geno == 9] <- NA

vcf_ids <- readLines(f_vcf_ids)
vcf_ids <- vcf_ids[nzchar(vcf_ids)]

stopifnot(
  nrow(geno) == length(vcf_ids),
  ncol(geno) == nrow(snp_tab)
)

rownames(geno) <- vcf_ids
colnames(geno) <- seq_len(ncol(geno))

vcf <- read_tsv(
  f_vcf,
  comment = "##",
  show_col_types = FALSE,
  col_types = cols(.default = "c")
)

stopifnot(
  nrow(vcf) == nrow(snp_tab),
  all(vcf[["#CHROM"]] == snp_tab$scaffold),
  all(as.integer(vcf$POS) == snp_tab$bp),
  identical(colnames(vcf)[-(1:9)], vcf_ids)
)

chk <- 1:500

alt_dose <- sapply(chk, function(i) {
  gt <- substr(unlist(vcf[i, -(1:9)]), 1, 3)
  ifelse(
    grepl("\\.", gt),
    NA,
    lengths(regmatches(gt, gregexpr("1", gt)))
  )
})

r <- sapply(seq_along(chk), function(j) {
  suppressWarnings(
    cor(alt_dose[, j], geno[, chk[j]], use = "complete.obs")
  )
})

r <- r[!is.na(r)]

cat(
  "\n.geno vs VCF ALT dosage, correlation over first SNPs: min",
  min(r),
  "max",
  max(r),
  "\n"
)

if (all(r > 0.999)) {
  cat(".geno counts the ALT allele\n")
} else if (all(r < -0.999)) {
  cat(".geno counts the REF allele; converting to ALT dosage\n")
  geno <- 2 - geno
} else {
  stop("Cannot reconcile .geno with the VCF; check SNP/sample order")
}

rm(vcf)

env <- read.csv(f_sample, fileEncoding = "UTF-8-BOM")
names(env)[1] <- "IND"

env <- env[match(vcf_ids, env$IND), ]

stopifnot(identical(as.character(env$IND), vcf_ids))

env$site <- paste(env$lon, env$lat, sep = "_")

map_info <- read.csv(
  f_map,
  fileEncoding = "UTF-8-BOM"
) %>%
  dplyr::select(SITE, LAT, LONG) %>%
  filter(!is.na(LAT))

site_xy <- distinct(env, site, lat, lon)

site_xy$loc <- NA_character_
site_xy$dist <- NA_real_

for (i in seq_len(nrow(site_xy))) {
  
  dd <- sqrt(
    (map_info$LAT - site_xy$lat[i])^2 +
      (map_info$LONG - site_xy$lon[i])^2
  )
  
  site_xy$loc[i] <- map_info$SITE[which.min(dd)]
  site_xy$dist[i] <- min(dd)
}

cat("\nSite code matching (dist = degrees to nearest map_info site):\n")
print(as.data.frame(site_xy))

stopifnot(
  max(site_xy$dist) < 0.1,
  !anyDuplicated(site_xy$loc)
)

env <- env %>%
  dplyr::select(-matches("^loc(\\.|$)")) %>%
  left_join(
    site_xy %>% dplyr::select(site, loc),
    by = "site"
  )

stopifnot(
  loc_col %in% names(env),
  !anyNA(env[[loc_col]])
)

cat("\nSite codes assigned to individuals:\n")
print(table(env[[loc_col]]))

env$status <- ifelse(
  env[[bin_col]] == 1,
  "Parasitised",
  "Unparasitised"
)

cat("\nSites per status:\n")
print(table(distinct(env, site, status)$status))

# allele frequency
cs <- unique(cand_sum$snp)

site_freq <- as.data.frame(geno[, cs, drop = FALSE]) %>%
  mutate(site = env$site) %>%
  pivot_longer(
    -site,
    names_to = "snp",
    values_to = "gt"
  ) %>%
  mutate(snp = as.integer(snp)) %>%
  group_by(snp, site) %>%
  summarise(
    AF = mean(gt, na.rm = TRUE) / 2,
    n = sum(!is.na(gt)),
    .groups = "drop"
  ) %>%
  left_join(
    env %>% distinct(site, parasit, status),
    by = "site"
  )

cor_snp <- site_freq %>%
  group_by(snp) %>%
  summarise(
    COR = suppressWarnings(cor(parasit, AF, use = "complete.obs")),
    .groups = "drop"
  )


#### allele-frequency diagnostic plots: for SNPs within the genes detected by all methods ####

shared_six_genes <- c(
  "BRE", "DOCK3", "FHIT", "FMNL1", "MNT", "NRP2"
)

six_gene_snps <- snp_gene %>%
  filter(gene_name %in% shared_six_genes) %>%
  distinct(snp, gene_name, methods)

cat("\nCandidate SNPs in the six shared genes:\n")
print(six_gene_snps %>% count(gene_name, name = "n_snps"))

top <- cand_sum %>%
  inner_join(
    six_gene_snps,
    by = c("snp", "methods")
  ) %>%
  left_join(cor_snp, by = "snp") %>%
  mutate(
    label = paste0(gene_name, "\nSNP ", snp, " (", methods, ")")
  ) %>%
  arrange(match(gene_name, shared_six_genes), snp)

loo <- function(x) {
  
  x <- x[!is.na(x$AF), ]
  
  r <- sapply(
    seq_len(nrow(x)),
    function(i) {
      suppressWarnings(cor(x$parasit[-i], x$AF[-i]))
    }
  )
  
  tibble(
    site_r = cor(x$parasit, x$AF),
    loo_min = min(r, na.rm = TRUE),
    loo_max = max(r, na.rm = TRUE)
  )
}

loo_tab <- site_freq %>%
  filter(snp %in% top$snp) %>%
  group_by(snp) %>%
  group_modify(~ loo(.x)) %>%
  ungroup()

top <- left_join(top, loo_tab, by = "snp") %>%
  mutate(label_flat = gsub("\n", " ", label))

write.csv(
  top,
  file.path(out_dir, "six_shared_genes_AF_diagnostics.csv"),
  row.names = FALSE
)

pd <- site_freq %>%
  inner_join(
    top %>% dplyr::select(snp, gene_name, label),
    by = "snp"
  ) %>%
  mutate(
    gene_name = factor(gene_name, levels = shared_six_genes),
    label = factor(label, levels = top$label)
  )

r2 <- pd %>%
  group_by(label) %>%
  summarise(
    r2 = suppressWarnings(
      cor(parasit, AF, use = "complete.obs")^2
    ),
    .groups = "drop"
  ) %>%
  mutate(
    lab = paste0(
      "R\u00b2 = ",
      formatC(r2, format = "f", digits = 2)
    )
  )

write.csv(
  r2 %>% mutate(label = gsub("\n", " ", label)),
  file.path(out_dir, "AF_vs_parasitism_R2_six_genes.csv"),
  row.names = FALSE
)

p_cont <- ggplot(pd, aes(parasit, AF)) +
  geom_point(aes(size = n), alpha = 0.8) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    colour = "firebrick",
    linewidth = 0.6
  ) +
  geom_text(
    data = r2,
    aes(x = -Inf, y = Inf, label = lab),
    hjust = -0.1,
    vjust = 1.5,
    size = 2.5,
    inherit.aes = FALSE
  ) +
  facet_wrap(~ label, ncol = 4) +
  scale_size_continuous(
    name = "Individuals",
    range = c(0.8, 3)
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(size = 6)
  ) +
  xlab("Site-level parasitism rate (%)") +
  ylab("Allele frequency")

ggsave(
  file.path(out_dir, "AF_vs_parasitism_sites_six_genes.pdf"),
  p_cont,
  width = 11,
  height = 11
)

# Wilcoxon tests
wt <- pd %>%
  group_by(label) %>%
  summarise(
    p = tryCatch(
      wilcox.test(AF ~ status, exact = FALSE)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    lab = paste0("Wilcoxon p = ", signif(p, 2))
  )

p_bin <- ggplot(pd, aes(status, AF)) +
  geom_boxplot(
    outlier.shape = NA,
    fill = NA
  ) +
  geom_jitter(
    aes(size = n),
    width = 0.15,
    alpha = 0.7
  ) +
  geom_text(
    data = wt,
    aes(x = 1.5, y = Inf, label = lab),
    vjust = 1.5,
    size = 2.5,
    inherit.aes = FALSE
  ) +
  facet_wrap(~ label, ncol = 4) +
  scale_size_continuous(
    name = "Individuals",
    range = c(0.8, 3)
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(size = 6),
    axis.text.x = element_text(angle = 30, hjust = 1)
  ) +
  xlab("") +
  ylab("Allele frequency")

ggsave(
  file.path(out_dir, "AF_parasitised_vs_unparasitised_six_genes.pdf"),
  p_bin,
  width = 11,
  height = 11
)


#### Figure: A = Manhattan + SNP density, B/C = pRDA ordinations ####

stopifnot(
  loc_col %in% names(env),
  all(preds %in% names(env))
)

G <- read.geno(f_geno)
G[G == 9] <- NA

colnames(G) <- seq_len(ncol(G))
rownames(G) <- vcf_ids

G <- G[
  ,
  apply(
    G,
    2,
    function(x) length(unique(x[!is.na(x)])) > 1
  ),
  drop = FALSE
]

G <- apply(
  G,
  2,
  function(x) {
    x[is.na(x)] <- as.numeric(names(which.max(table(x))))
    x
  }
)

stopifnot(
  !anyNA(G),
  identical(rownames(G), vcf_ids)
)

pred_df <- env[, c("parasit", "lat", "bio4", "bio8", "bio13", "bio15")]

rda_mod <- rda(
  G ~ .,
  data = pred_df,
  scale = TRUE
)

dat_p <- data.frame(
  env[, c("parasit", "bio4", "bio8", "bio13", "bio15", "lat")],
  PC1 = scores(
    prcomp(G, scale. = TRUE),
    choices = 1,
    display = "sites",
    scaling = 0
  )[, 1]
)

prda_mod <- rda(
  G ~ parasit + bio4 + bio8 + bio13 + bio15 + lat + Condition(PC1),
  data = dat_p,
  scale = TRUE
)

cat(
  "\nCheck: constrained-axis % below should match the pRDA/RDA output of the rerun (fixed) RDA script\n"
)

rm(G)

arrow_size <- 5
arrow_lwd <- 1.1

ord_plot <- function(
    mod,
    hl_snps = character(0),
    hl_col = "black",
    axes = c(1, 2)
) {
  
  pct <- 100 * mod$CCA$eig / sum(mod$CCA$eig)
  
  cat(
    "Axis % of constrained variance:",
    round(pct[1:5], 1),
    "\n"
  )
  
  sc_ind <- as.data.frame(
    scores(
      mod,
      display = "sites",
      choices = axes,
      scaling = 3
    )
  )
  
  sc_ind$loc <- env[[loc_col]]
  
  sc_snp <- as.data.frame(
    scores(
      mod,
      display = "species",
      choices = axes,
      scaling = 3
    )
  )
  
  sc_snp$snp <- rownames(sc_snp)
  
  sc_arr <- as.data.frame(
    scores(
      mod,
      display = "bp",
      choices = axes,
      scaling = 3
    )
  )
  
  sc_arr <- sc_arr *
    0.8 * max(abs(sc_ind[, 1:2])) / max(abs(sc_arr))
  
  sc_arr$lab <- recode(
    rownames(sc_arr),
    parasit = "Parasitism",
    lat = "LAT",
    .default = toupper(rownames(sc_arr))
  )
  
  names(sc_ind)[1:2] <- c("x", "y")
  names(sc_snp)[1:2] <- c("x", "y")
  names(sc_arr)[1:2] <- c("x", "y")
  
  ggplot() +
    geom_point(
      data = sc_snp,
      aes(x, y),
      colour = "grey80",
      shape = 3,
      size = 1
    ) +
    geom_point(
      data = filter(sc_snp, snp %in% hl_snps),
      aes(x, y),
      colour = hl_col,
      size = 2
    ) +
    geom_point(
      data = sc_ind,
      aes(x, y, colour = loc),
      size = 1.8,
      alpha = 0.55
    ) +
    geom_segment(
      data = sc_arr,
      aes(x = 0, y = 0, xend = x, yend = y),
      colour = "white",
      arrow = arrow(length = unit(0.35, "cm")),
      linewidth = arrow_lwd + 1.2
    ) +
    geom_segment(
      data = sc_arr,
      aes(x = 0, y = 0, xend = x, yend = y),
      arrow = arrow(length = unit(0.3, "cm")),
      linewidth = arrow_lwd,
      colour = "black"
    ) +
    ggrepel::geom_text_repel(
      data = sc_arr,
      aes(x, y, label = lab),
      colour = "black",
      nudge_x = sc_arr$x * 0.12,
      nudge_y = sc_arr$y * 0.12,
      fontface = "bold",
      size = arrow_size,
      bg.color = "white",
      bg.r = 0.2,
      box.padding = 0.3,
      point.padding = 0.2,
      force = 1,
      max.overlaps = Inf,
      segment.color = "black",
      segment.size = 0.4,
      min.segment.length = 0,
      seed = 1
    ) +
    scale_colour_discrete(name = "Location") +
    guides(colour = guide_legend(nrow = 3)) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      legend.position = "bottom"
    ) +
    xlab(
      sprintf(
        "RDA%d (%.2f%%)",
        axes[1],
        pct[axes[1]]
      )
    ) +
    ylab(
      sprintf(
        "RDA%d (%.2f%%)",
        axes[2],
        pct[axes[2]]
      )
    )
}

hl_snps <- if (is.null(focus_pred)) {
  character(0)
} else {
  as.character(
    read.csv(f_prda) %>%
      filter(predictor == focus_pred) %>%
      pull(snp)
  )
}

panel_B <- ord_plot(
  prda_mod,
  hl_snps,
  method_cols[["pRDA"]],
  axes = c(1, 2)
)

panel_C <- ord_plot(
  prda_mod,
  hl_snps,
  method_cols[["pRDA"]],
  axes = c(2, 3)
)

panel_BC <- (
  (panel_B + labs(tag = "B")) |
    (panel_C + labs(tag = "C"))
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

fig <- (
  (man_plot + labs(tag = "A")) /
    heat_plot /
    panel_BC
) +
  plot_layout(heights = c(10, 1, 16)) &
  theme(plot.tag = element_text(face = "bold", size = 16))

ggsave(
  file.path(out_dir, "Figure_Manhattan_pRDA.png"),
  fig,
  width = 13,
  height = 13,
  dpi = 300
)

ggsave(
  file.path(out_dir, "Figure_Manhattan_pRDA.pdf"),
  fig,
  width = 13,
  height = 13,
  device = cairo_pdf
)

# supplementary: RDA ordination
rda_plot <- ord_plot(rda_mod)

ggsave(
  file.path(out_dir, "Supp_RDA_ordination.png"),
  rda_plot,
  width = 8,
  height = 7,
  dpi = 300
)

ggsave(
  file.path(out_dir, "Supp_RDA_ordination.pdf"),
  rda_plot,
  width = 8,
  height = 7,
  device = cairo_pdf
)
