# Appendix F2 — Partial-correlation robustness (low-bias / unregularized estimator)
# -----------------------------------------------------------------------------
# Reviewer concern: EBICglasso's shrinkage depends on N and on the correlation
# matrix, so the W6->W7 edge changes may partly reflect regularization
# differences rather than real structure. Here we use an UNREGULARIZED
# estimator: partial correlations from the weighted-polychoric correlation
# matrix (matrix inversion, no LASSO). Edge weights on a directly comparable
# (correlation) scale, zero shrinkage.
#
#   pcor_ij = -P_ij / sqrt(P_ii * P_jj),  P = solve(cor_matrix)
# (standard qgraph::cor2pcor formulation.)
#
# We then re-run the 21-edge paired-change test and the GT-vs-nonGT contrast on
# partial-corr weights and compare sign/significance against EBICglasso.
# Output: tables/TableF3_partial_corr_robustness.csv
# -----------------------------------------------------------------------------

library(qgraph)
library(wCorr)
library(Matrix)

set.seed(12345)

args <- commandArgs(trailingOnly=TRUE)
if(length(args)<2) stop("Usage: Rscript code/estimate_partial.R PRIVATE_DATA_DIR OUTPUT_DIR")
base_path <- normalizePath(args[1]); out_dir <- args[2]
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
pkg_root <- normalizePath(file.path(dirname(sub("^--file=", "", commandArgs()[grep("^--file=",commandArgs())])), ".."))
wvs6 <- read.csv(file.path(base_path, 'wvs6_trust_weighted.csv'))
wvs7 <- read.csv(file.path(base_path, 'wvs7_trust_weighted.csv'))
common <- read.csv(file.path(pkg_root,'data/derived/common_countries.csv'))$country
common <- sort(as.integer(common))

vars <- c('GT', 'Family', 'Neighborhood', 'Know', 'Stranger', 'OtherReligion', 'OtherNationality')

country_names <- c(
  '32'='Argentina','36'='Australia','51'='Armenia','76'='Brazil','152'='Chile','156'='China',
  '158'='Taiwan','170'='Colombia','196'='Cyprus','218'='Ecuador','276'='Germany','344'='Hong Kong',
  '356'='India','368'='Iraq','392'='Japan','398'='Kazakhstan','400'='Jordan','410'='South Korea',
  '417'='Kyrgyzstan','422'='Lebanon','434'='Libya','458'='Malaysia','484'='Mexico','504'='Morocco',
  '528'='Netherlands','566'='Nigeria','586'='Pakistan','604'='Peru','608'='Philippines',
  '642'='Romania','643'='Russia','702'='Singapore','716'='Zimbabwe','764'='Thailand',
  '788'='Tunisia','792'='Turkey','804'='Ukraine','818'='Egypt','840'='United States',
  '858'='Uruguay','860'='Uzbekistan')

# ============================ Weighted polychoric correlation matrix ==========
weighted_cor_auto <- function(data, vars, weights) {
  cm <- matrix(0, length(vars), length(vars))
  rownames(cm) <- vars; colnames(cm) <- vars
  for (i in 1:length(vars)) {
    for (j in 1:length(vars)) {
      if (i == j) { cm[i, j] <- 1 }
      else if (i < j) {
        x <- data[[vars[i]]]; y <- data[[vars[j]]]; w <- weights
        valid <- !is.na(x) & !is.na(y) & !is.na(w)
        x <- x[valid]; y <- y[valid]; w <- w[valid]
        if (length(x) < 10) { cm[i, j] <- NA; cm[j, i] <- NA; next }
        r <- tryCatch(as.numeric(weightedCorr(x, y, weights = w, method = 'polychoric')),
                      error = function(e) as.numeric(weightedCorr(x, y, weights = w, method = 'spearman')))
        if (!is.finite(r)) r <- NA
        cm[i, j] <- r; cm[j, i] <- r
      }
    }
  }
  cm
}

# Partial-correlation matrix from a correlation matrix (unregularized).
pcor_from_cor <- function(cm) {
  P <- tryCatch(solve(cm), error = function(e) NULL)
  if (is.null(P)) {
    # nearPD fallback if singular
    cm <- as.matrix(Matrix::nearPD(cm)$mat)
    P <- solve(cm)
  }
  d <- sqrt(diag(P))
  pc <- -P / outer(d, d)
  diag(pc) <- 1
  rownames(pc) <- rownames(cm); colnames(pc) <- colnames(cm)
  pc
}

# Extract named lower-triangular edge vector (partial correlations)
edge_vec_pcor <- function(data) {
  if (nrow(data) < 50) return(NULL)
  if (any(sapply(data[, vars], sd) == 0)) return(NULL)
  cm <- weighted_cor_auto(data, vars, data$weight)
  if (any(is.na(cm))) return(NULL)
  if (any(eigen(cm, symmetric = TRUE, only.values = TRUE)$values < 0)) {
    cm <- as.matrix(Matrix::nearPD(cm)$mat)
  }
  pc <- pcor_from_cor(cm)
  ev <- pc[lower.tri(pc)]
  nm <- apply(expand.grid(colnames(pc), rownames(pc))[lower.tri(pc), ],
             1, function(x) paste(x[2], x[1], sep = '-'))
  names(ev) <- nm
  ev
}

# ============================ Run over all country-waves =====================
cat("Computing partial-correlation edge weights (unregularized)...\n")
edges_w6 <- list(); edges_w7 <- list()
for (c in common) {
  d6 <- wvs6[wvs6$country == c, ]; d7 <- wvs7[wvs7$country == c, ]
  e6 <- edge_vec_pcor(d6); e7 <- edge_vec_pcor(d7)
  if (!is.null(e6)) edges_w6[[as.character(c)]] <- e6
  if (!is.null(e7)) edges_w7[[as.character(c)]] <- e7
}
common_ok <- intersect(names(edges_w6), names(edges_w7))
cat(sprintf("Countries with partial-corr networks in both waves: %d\n", length(common_ok)))

# Canonical edge order
edge_order <- names(edges_w6[[common_ok[1]]])

# Build long data frame of partial-corr edge weights
pc <- do.call(rbind, lapply(common_ok, function(c) {
  data.frame(country = as.integer(c),
             country_name = country_names[as.character(c)],
             edge = edge_order,
             wvs6 = as.numeric(edges_w6[[c]][edge_order]),
             wvs7 = as.numeric(edges_w7[[c]][edge_order]))
}))
pc$diff <- pc$wvs7 - pc$wvs6
write.csv(pc, file.path(out_dir, 'partial_corr_edge_weights.csv'), row.names = FALSE)

