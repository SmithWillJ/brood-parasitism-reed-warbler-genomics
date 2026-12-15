###################################################################################
# (p)RDA ANALYSIS - Reed Warbler parasitism
###################################################################################

library(tidyverse)
library(psych)
library(vegan).
library(LEA)
library(parallel)

base <- "/filepath/RDA_inputs"
het_filters <- c("0.5")
geno_name   <- "populations.snps.chromfilt.ABfilt.maxmiss0.8.recode.geno"
pred_names  <- c("parasit", "lat", "bio4", "bio8", "bio13", "bio15")

n_perms       <- 1000   # permutations per test
n_cores       <- max(1, detectCores() - 1)
run_perm_RDA  <- TRUE   # candidate-SNP permutation test for RDA
run_perm_pRDA <- TRUE   # candidate-SNP permutation test for pRDA
axis_alpha    <- 0.05   # constrained axes are retained while their sequential test has P < axis_alpha
z_cut         <- 3      # SNP is a candidate if its loading is > z_cut SD from the axis mean

# Number of leading constrained axes that are significant in anova.cca(by = "axis").
# Tests are sequential, so counting stops at the first non-significant axis.
n_sig_axes <- function(ax, alpha = 0.05) {
  p <- ax[["Pr(>F)"]]; p <- p[!is.na(p)]
  nonsig <- which(p >= alpha)
  n <- if (length(nonsig) == 0) length(p) else nonsig[1] - 1
  if (n < 1) stop("No significant constrained axes; cannot define candidate SNPs.")
  n
}

# Candidate SNPs: for each of the first n_axes axes, keep SNPs whose loading lies
# more than z SD from the mean loading, then assign each SNP to the predictor
# with which its genotypes correlate most strongly.
get_rda_candidates <- function(model, snp, pred, n_axes, z = 3, verbose = TRUE) {
  load <- scores(model, choices = 1:n_axes, display = "species")   # SNP loadings per axis
  cand <- do.call(rbind, lapply(1:n_axes, function(a) {
    x <- load[, a]
    lims <- mean(x) + c(-1, 1) * z * sd(x)
    hit <- x[x < lims[1] | x > lims[2]]
    if (length(hit) == 0) return(NULL)
    data.frame(axis = a, snp = as.numeric(gsub("col", "", names(hit))), loading = unname(hit))
  }))
  if (is.null(cand)) return(data.frame(axis = integer(), snp = numeric(), loading = numeric(),
                                       predictor = character(), correlation = numeric()))
  if (verbose) cat("  total outliers:", nrow(cand), "| duplicates:", sum(duplicated(cand$snp)), "\n")
  cand <- cand[!duplicated(cand$snp), ]
  cors <- cor(snp[, paste0("col", cand$snp), drop = FALSE], as.matrix(pred))
  best <- apply(abs(cors), 1, which.max)
  cand <- cbind(cand, cors)
  cand$predictor   <- colnames(cors)[best]
  cand$correlation <- abs(cors)[cbind(seq_len(nrow(cors)), best)]
  cand
}

# Number of candidate SNPs assigned to each predictor:
count_by_pred <- function(cand, pred_names) {
  as.integer(table(factor(cand$predictor, levels = pred_names))) |> setNames(pred_names)
}

# Ordination plot with candidate SNPs coloured by the predictor they are associated with:
plot_cands_base <- function(model, cand, choices = c(1, 2)) {
  cols <- c(parasit = "red", bio4 = "forestgreen", bio8 = "green",
            bio13 = "lightgreen", bio15 = "darkgreen", lat = "limegreen")
  col.pred <- rownames(model$CCA$v)
  idx <- match(paste0("col", cand$snp), col.pred)
  col.pred[idx] <- cols[cand$predictor]
  col.pred[grep("col", col.pred)] <- "#f1eef6"
  empty <- col.pred; empty[empty == "#f1eef6"] <- rgb(0, 1, 0, alpha = 0)
  empty.outline <- ifelse(empty == "#00FF0000", "#00FF0000", "gray32")
  plot(model, type = "n", scaling = 3, xlim = c(-1, 1), ylim = c(-1, 1), choices = choices)
  points(model, display = "species", pch = 21, cex = 1, col = "gray32", bg = col.pred, scaling = 3, choices = choices)
  points(model, display = "species", pch = 21, cex = 1, col = empty.outline, bg = empty, scaling = 3, choices = choices)
  text(model, scaling = 3, display = "bp", col = "#0868ac", cex = 1, choices = choices)
  legend("bottomright", legend = names(cols), bty = "n", col = "gray32", pch = 21, pt.bg = cols)
}

# Fit an RDA (or pRDA if `cond` is given) on one set of predictors and return the number of candidate SNPs per predictor variable:
fit_and_count <- function(snp, pred, cond = NULL, n_axes, z = 3) {
  dat <- pred
  if (is.null(cond)) {
    f <- as.formula(paste("snp ~", paste(colnames(pred), collapse = " + ")))
  } else {
    dat$PC1 <- cond                                  # genetic PC1 as the conditioning term
    f <- as.formula(paste("snp ~", paste(colnames(pred), collapse = " + "), "+ Condition(PC1)"))
  }
  m <- rda(f, data = dat, scale = TRUE)
  cand <- get_rda_candidates(m, snp, pred, n_axes, z, verbose = FALSE)
  count_by_pred(cand, colnames(pred))
}

# Site structure used for permutations. A site = a unique lon/lat combination.

make_site_perm <- function(env, pred_names) {
  site <- paste(env$lon, env$lat, sep = "_")
  site_f <- factor(site, levels = unique(site))
  site_env <- aggregate(env[, pred_names], by = list(site = site_f), FUN = mean)
  list(site_f = site_f, site_env = site_env)
}

# One site-level permutation: shuffle the complete set of predictor values among sites (keeping predictors together, so correlations between them are preserved),
# then give every bird the shuffled values of its own site.
permute_pred <- function(sp) {
  perm <- sample(nrow(sp$site_env))
  out <- as.data.frame(sp$site_env[perm, -1, drop = FALSE])[as.integer(sp$site_f), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Candidate-SNP permutation test. For every permutation, refit the model on the
# site-shuffled predictors and count candidate SNPs per predictor (using the same
# number of axes as the observed model). The observed count is compared with that
# null distribution:
#   p = (1 + number of permuted counts >= observed) / (1 + n_perms)
run_perm_test <- function(label, obs, snp, cond, n_axes, sp, n_perms, n_cores, out, het) {
  cat("  Permutation test:", label, "(", n_perms, "permutations, all predictors )\n")
  res <- mclapply(seq_len(n_perms), function(i) {
    set.seed(1000 + i)                               # reproducible permutations
    fit_and_count(snp, permute_pred(sp), cond = cond, n_axes = n_axes, z = z_cut)
  }, mc.cores = n_cores)
  bad <- sapply(res, function(x) inherits(x, "try-error") || is.null(x))
  if (any(bad)) stop("Some permutations failed (", sum(bad), "). Try n_cores <- 1 to see the error.")
  null <- do.call(rbind, res)                        # n_perms x predictors matrix of null counts
  colnames(null) <- names(obs)
  
  summ <- do.call(rbind, lapply(names(obs), function(v) {
    p <- (1 + sum(null[, v] >= obs[v])) / (1 + n_perms)
    data.frame(filter = het, model = label, predictor = v, observed = unname(obs[v]),
               null_mean = round(mean(null[, v]), 2), null_95pct = unname(quantile(null[, v], 0.95)),
               perm_p = p, significant = p < 0.05)
  }))
  rownames(summ) <- NULL
  print(summ)
  
  # save the null distributions and a histogram per predictor (red = observed, blue = null mean)
  write.csv(null, file.path(out, paste0("permutation_", label, "_all_predictors.csv")), row.names = FALSE)
  png(file.path(out, paste0("permutation_", label, "_all_predictors.png")), width = 1400, height = 900)
  par(mfrow = c(2, 3))
  for (v in names(obs)) {
    hist(null[, v], breaks = 30, col = "grey80", border = "black",
         main = paste0(label, " - ", v, "\nobserved = ", obs[v], ", p = ",
                       round(summ$perm_p[summ$predictor == v], 4)),
         xlab = "# candidate SNPs", xlim = range(c(null[, v], obs[v])))
    abline(v = obs[v], col = "red", lwd = 3, lty = 2)
    abline(v = mean(null[, v]), col = "blue", lwd = 2, lty = 3)
  }
  dev.off()
  summ
}

#### SITE-LEVEL MARGINAL TERM TEST ####
# Marginal F per term: the variance explained by a term after the other terms (and,
# for the pRDA, after PC1) are accounted for. This is the same statistic as
# anova.cca(by = "margin"). The null is built by shuffling whole sites' predictor sets
# (as in permute_pred), so predictors stay constant within a site.

# Pre-compute the parts that do not change between permutations: the standardised
# genotype matrix (rda(scale = TRUE) standardises SNPs), with the intercept and any
# conditioning variable (PC1) projected out.
prep_margin <- function(snp, cond = NULL) {
  Ys <- scale(snp)
  Ys[, attr(Ys, "scaled:scale") == 0] <- 0
  Z <- if (is.null(cond)) matrix(1, nrow(Ys), 1) else cbind(1, cond)
  Qz <- qr.Q(qr(Z))
  list(Yr = Ys - Qz %*% crossprod(Qz, Ys), Qz = Qz, q = ncol(Z) - 1)
}

# Marginal F for every column of `pred`: (SS explained by the full model minus SS explained without that term) / residual mean square.
margin_F <- function(prep, pred) {
  X <- as.matrix(pred)
  Xr <- X - prep$Qz %*% crossprod(prep$Qz, X)
  ss <- function(M) sum(crossprod(qr.Q(qr(M)), prep$Yr)^2)
  p <- ncol(Xr)
  ss_full <- ss(Xr)
  ss_tot <- sum(prep$Yr^2)
  df_res <- nrow(Xr) - 1 - prep$q - p
  ss_res <- ss_tot - ss_full
  sapply(seq_len(p), function(j) (ss_full - ss(Xr[, -j, drop = FALSE])) / (ss_res / df_res))
}

# Observed marginal F per term, compared with F from site-shuffled predictors:
#   p = (1 + number of null F >= observed F) / (1 + n_perms)
# `check_F` holds F values from vegan's anova.cca(by = "margin")
         
run_site_margin <- function(label, prep, pred, sp, n_perms, n_cores, het, check_F) {
  obs_F <- setNames(margin_F(prep, pred), colnames(pred))
  if (!isTRUE(all.equal(unname(obs_F), unname(check_F[colnames(pred)]), tolerance = 1e-4)))
    stop("Marginal F does not match anova.cca for ", label, " (het ", het, ")")
  cat("  Site-level marginal test:", label, "(", n_perms, "permutations )\n")
  res <- mclapply(seq_len(n_perms), function(i) {
    set.seed(5000 + i)
    margin_F(prep, permute_pred(sp))
  }, mc.cores = n_cores)
  bad <- sapply(res, function(x) inherits(x, "try-error") || is.null(x))
  if (any(bad)) stop("Some site-level marginal permutations failed (", sum(bad), ").")
  null <- do.call(rbind, res)
  colnames(null) <- colnames(pred)
  d <- do.call(rbind, lapply(colnames(pred), function(v) {
    data.frame(filter = het, model = label, term = v, F_obs = unname(obs_F[v]),
               F_null_mean = mean(null[, v]), F_null_95pct = unname(quantile(null[, v], 0.95)),
               Pr_site_perm = (1 + sum(null[, v] >= obs_F[v])) / (1 + n_perms))
  }))
  rownames(d) <- NULL
  print(d)
  d
}

all_summary <- list()
perm_summaries <- list()
site_margin_list <- list()

for (het in het_filters) {
  cat("\n###################################################\n### HET FILTER", het, "\n###################################################\n")
  dir <- file.path(base, paste0("het_", het))
  out <- file.path(dir, "RDA_out"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
  
  ## --- Load data ---
  snp <- read.geno(file.path(dir, geno_name))
  snp[snp == 9] <- NA
  env <- read.csv(file.path(dir, "sample_info2_with_climate.csv"), fileEncoding = "UTF-8-BOM")
  if (!"Selected" %in% names(env)) names(env)[1] <- "Selected"   # first column = sample ID
  env$Selected <- as.character(env$Selected)
  
  ## reorder env to match .geno sample order

  vcf_file <- file.path(base, paste0("vcf_samples_", het, ".txt"))
  stopifnot(file.exists(vcf_file))
  vcf_ids <- readLines(vcf_file)
  vcf_ids <- vcf_ids[nzchar(vcf_ids)]
  stopifnot(!anyDuplicated(vcf_ids), !anyDuplicated(env$Selected),
            setequal(vcf_ids, env$Selected), length(vcf_ids) == nrow(snp))

  vcf_path <- file.path(dir, sub("\\.geno$", ".vcf", geno_name))
  if (!file.exists(vcf_path)) stop("Source VCF not found, cannot verify sample order: ", vcf_path)
  hdr <- readLines(pipe(paste("grep -m1 '^#CHROM'", shQuote(vcf_path))))
  vcf_hdr_ids <- strsplit(hdr, "\t")[[1]][-(1:9)]
  if (!identical(vcf_hdr_ids, vcf_ids))
    stop("vcf_samples_", het, ".txt does not match the sample order in ", basename(vcf_path),
         "; genotype rows would be misaligned with predictors.")
  
  n_moved <- sum(vcf_ids != env$Selected)
  env <- env[match(vcf_ids, env$Selected), ]
  rownames(env) <- NULL
  stopifnot(identical(env$Selected, vcf_ids))
  cat("Reordered env to VCF order; rows that moved:", n_moved, "\n")
  
  need <- c("Selected", "lon", "lat", "bio1", pred_names)
  stopifnot(all(need %in% names(env)))
  stopifnot(nrow(snp) == nrow(env))
  rownames(snp) <- env$Selected
  colnames(snp) <- paste0("col", seq_len(ncol(snp)))
  
  cat("Missing genotypes:", round(100 * mean(is.na(snp)), 2), "%\n")
  # drop SNPs that are all-NA or monomorphic once missing values are excluded
  keep <- apply(snp, 2, function(x) length(unique(x[!is.na(x)])) > 1)
  cat("SNPs dropped (all-NA or monomorphic):", sum(!keep), "\n")
  snp <- snp[, keep, drop = FALSE]
  # impute remaining NAs with the most common genotype at that SNP
  snp <- apply(snp, 2, function(x) {
    x[is.na(x)] <- as.numeric(names(which.max(table(x))))
    x
  })
  stopifnot(!anyNA(snp))
  cat("SNP matrix:", dim(snp), "\n")
  
  # correlations among all bioclim variables
  bio_cols <- grep("^bio", names(env), value = TRUE)
  pdf(file.path(out, "pairs_panels.pdf"), width = 14, height = 14)
  pairs.panels(env[, bio_cols], scale = TRUE)
  dev.off()
  
  pred <- env[, pred_names]
  
  # site structure for the permutations, plus a check that predictors really are constant within site
                
  sp <- make_site_perm(env, pred_names)
  cat("Number of sites:", nlevels(sp$site_f), "\n")
  within_sd <- sapply(pred_names, function(v) max(tapply(env[[v]], sp$site_f, sd, na.rm = TRUE), na.rm = TRUE))
  if (any(within_sd > 1e-8)) warning("Predictors vary within site (site means used for permutations): ",
                                     paste(names(within_sd)[within_sd > 1e-8], collapse = ", "))
  
  ## RDA
  set.seed(1)
  test.rda <- rda(snp ~ ., data = pred, scale = TRUE)
  print(test.rda); print(RsquareAdj(test.rda))
  print(summary(eigenvals(test.rda, model = "constrained")))
  png(file.path(out, "RDA_screeplot.png")); screeplot(test.rda); dev.off()
  print(anova.cca(test.rda, parallel = getOption("mc.cores")))
  
  # sequential test of each constrained axis
  set.seed(1)
  ax_rda <- anova.cca(test.rda, by = "axis", parallel = getOption("mc.cores"))
  print(ax_rda)
  n_axes_RDA <- n_sig_axes(ax_rda, axis_alpha)
  cat("Significant RDA axes used for candidates:", n_axes_RDA, "\n")
  print(vif.cca(test.rda))
  
  # Site-level marginal tests, RDA
  set.seed(1)
  chk_rda <- anova.cca(test.rda, by = "margin", permutations = 99)
  site_margin_list[[paste0(het, "_RDA")]] <- run_site_margin(
    "RDA", prep_margin(snp), pred, sp, n_perms, n_cores, het,
    check_F = setNames(chk_rda$F[seq_along(pred_names)], rownames(chk_rda)[seq_along(pred_names)]))
  
  # candidate SNPs from RDA
  cand_rda <- get_rda_candidates(test.rda, snp, pred, n_axes = n_axes_RDA, z = z_cut)
  obs_RDA <- count_by_pred(cand_rda, pred_names)
  cat("RDA candidates per predictor:\n"); print(obs_RDA)
  values <- unique(cand_rda$snp[cand_rda$predictor == "parasit"])    # parasitism candidates
  write.csv(cand_rda, file.path(out, "RDA_candidates.csv"), row.names = FALSE)
  
  pdf(file.path(out, "RDA_candidate_ordination.pdf"), width = 8, height = 8)
  plot_cands_base(test.rda, cand_rda, c(1, 2))
  plot_cands_base(test.rda, cand_rda, c(1, 3))
  dev.off()
  
  ## pRDA (controls for population structure via genetic PC1)
  gen_data <- prcomp(snp, scale. = TRUE)
  png(file.path(out, "PCA_screeplot.png")); screeplot(gen_data); dev.off()
  PCs <- as.data.frame(scores(gen_data, choices = 1, display = "sites", scaling = 0)) %>%
    rownames_to_column("Selected")
  env_gen <- left_join(env, PCs, by = "Selected")
  stopifnot(identical(env_gen$Selected, env$Selected))
  
  # variance partitioning: predictors vs PC1
  pRDAfull <- rda(snp ~ PC1 + parasit + bio1 + bio4 + bio8 + bio13 + bio15, env_gen)
  print(RsquareAdj(pRDAfull)); print(anova(pRDAfull))
  pRDAstruct <- rda(snp ~ PC1 + Condition(parasit + bio1 + bio4 + bio8 + bio13 + bio15), env_gen)
  print(RsquareAdj(pRDAstruct)); print(anova(pRDAstruct))
  
  # the pRDA used for candidate detection: predictors conditioned on PC1
  set.seed(1)
  RDA_env <- rda(snp ~ parasit + bio4 + bio8 + bio13 + bio15 + lat + Condition(PC1),
                 env_gen, scale = TRUE)
  print(RDA_env); print(RsquareAdj(RDA_env))
  print(summary(eigenvals(RDA_env, model = "constrained")))
  png(file.path(out, "pRDA_screeplot.png")); screeplot(RDA_env, main = "Eigenvalues of constrained axes, pRDA"); dev.off()
  print(anova.cca(RDA_env, parallel = getOption("mc.cores")))
  
  set.seed(1)
  ax_prda <- anova.cca(RDA_env, by = "axis", parallel = getOption("mc.cores"))
  print(ax_prda)
  n_axes_pRDA <- n_sig_axes(ax_prda, axis_alpha)
  cat("Significant pRDA axes used for candidates:", n_axes_pRDA, "\n")
  print(vif.cca(RDA_env))
  
  # Site-level marginal tests, pRDA
  set.seed(1)
  chk_prda <- anova.cca(RDA_env, by = "margin", permutations = 99)
  pred_prda <- pred[, c("parasit", "bio4", "bio8", "bio13", "bio15", "lat")]
  sp_prda <- make_site_perm(env, colnames(pred_prda))
  site_margin_list[[paste0(het, "_pRDA")]] <- run_site_margin(
    "pRDA", prep_margin(snp, cond = env_gen$PC1), pred_prda, sp_prda, n_perms, n_cores, het,
    check_F = setNames(chk_prda$F[seq_along(colnames(pred_prda))], rownames(chk_prda)[seq_along(colnames(pred_prda))]))

  write.csv(bind_rows(site_margin_list),
            file.path(base, "MARGINAL_TERM_TESTS_het0.5.csv"), row.names = FALSE)
  
  # candidate SNPs from pRDA
  cand_prda <- get_rda_candidates(RDA_env, snp, pred, n_axes = n_axes_pRDA, z = z_cut)
  obs_pRDA <- count_by_pred(cand_prda, pred_names)
  cat("pRDA candidates per predictor:\n"); print(obs_pRDA)
  valuesB <- unique(cand_prda$snp[cand_prda$predictor == "parasit"])
  write.csv(cand_prda, file.path(out, "pRDA_candidates.csv"), row.names = FALSE)
  
  ## site-level permutation tests on candidate-SNP counts for all predictors
  psum <- list()
  if (run_perm_RDA)
    psum$RDA <- run_perm_test("RDA", obs_RDA, snp, cond = NULL, n_axes = n_axes_RDA,
                              sp = sp, n_perms = n_perms, n_cores = n_cores, out = out, het = het)
  if (run_perm_pRDA)
    psum$pRDA <- run_perm_test("pRDA", obs_pRDA, snp, cond = env_gen$PC1, n_axes = n_axes_pRDA,
                               sp = sp, n_perms = n_perms, n_cores = n_cores, out = out, het = het)
  perm_df <- bind_rows(psum)
  if (nrow(perm_df) > 0) {
    write.csv(perm_df, file.path(out, "permutation_summary.csv"), row.names = FALSE)
    perm_summaries[[het]] <- perm_df
  }
  # permutation p for the parasitism predictor in a given model
  getp <- function(m) if (!is.null(psum[[m]])) psum[[m]]$perm_p[psum[[m]]$predictor == "parasit"] else NA_real_
  
  # SNP numbers (column positions in the original geno file) of parasitism candidates from either model
  write_delim(data.frame(snpID = sort(unique(c(values, valuesB)))),
              file.path(out, "RDA_pRDA_parasit_snps.txt"), delim = " ")
  
  all_summary[[het]] <- data.frame(
    filter = het, n_snps = ncol(snp), n_sites = nlevels(sp$site_f), n_perms = n_perms,
    n_axes_RDA = n_axes_RDA, n_axes_pRDA = n_axes_pRDA,
    RDA_parasit = length(values), RDA_parasit_perm_p = getp("RDA"),
    pRDA_parasit = length(valuesB), pRDA_parasit_perm_p = getp("pRDA"),
    shared = length(intersect(values, valuesB)))
}

#### outputs ####
summary_df <- bind_rows(all_summary)
print(summary_df)
write.csv(summary_df, file.path(base, "RDA_COMPARISON_het0.5.csv"), row.names = FALSE)

perm_all <- bind_rows(perm_summaries)
if (nrow(perm_all) > 0) {
  print(perm_all)
  write.csv(perm_all, file.path(base, "PERMUTATION_SUMMARY_het0.5.csv"), row.names = FALSE)
}

margin_all <- bind_rows(site_margin_list)
print(margin_all)
write.csv(margin_all, file.path(base, "MARGINAL_TERM_TESTS_het0.5.csv"), row.names = FALSE)

anova.cca(test.rda
anova.cca(RDA_env)
summary(eigenvals(test.rda, model = "constrained"))
summary(eigenvals(RDA_env, model = "constrained"))
vif.cca(test.rda)
vif.cca(RDA_env)
cat("Missing %:", round(100 * mean(is.na(read.geno(file.path(dir, geno_name)) == 9)), 2), "\n")
