# Per-country bootstrap 95% CI of the GT-Stranger EBICglasso edge weight (R1: weighted polychoric)
# For each country x wave: resample respondents with replacement, refit weighted-polychoric
# EBICglasso, extract GT-Stranger edge, take percentile CI.
# Output: R1/gt_stranger_bootstrap_ci.csv

library(qgraph)
library(wCorr)
library(Matrix)
library(parallel)

set.seed(12345)

args <- commandArgs(trailingOnly=TRUE)
if (length(args)<2) stop("Usage: Rscript code/bootstrap_gt_stranger.R PRIVATE_DATA_DIR OUTPUT_DIR")
base_path <- normalizePath(args[1]); out_dir <- args[2]
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

wvs6 <- read.csv(file.path(base_path, 'wvs6_trust_weighted.csv'))
wvs7 <- read.csv(file.path(base_path, 'wvs7_trust_weighted.csv'))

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

# Weighted polychoric correlation matrix
weighted_cor_auto <- function(data, vars, weights) {
  cm <- matrix(0, length(vars), length(vars))
  rownames(cm) <- vars; colnames(cm) <- vars
  for (i in 1:length(vars)) {
    for (j in 1:length(vars)) {
      if (i == j) { cm[i,j] <- 1 }
      else if (i < j) {
        x <- data[[vars[i]]]; y <- data[[vars[j]]]; w <- weights
        valid <- !is.na(x) & !is.na(y) & !is.na(w)
        x <- x[valid]; y <- y[valid]; w <- w[valid]
        if (length(x) < 10) { cm[i,j] <- NA; cm[j,i] <- NA; next }
        r <- tryCatch(as.numeric(weightedCorr(x, y, weights=w, method='polychoric')),
                      error=function(e) as.numeric(weightedCorr(x, y, weights=w, method='spearman')))
        if (!is.finite(r)) r <- NA
        cm[i,j] <- r; cm[j,i] <- r
      }
    }
  }
  cm
}

gt_stranger_edge <- function(data) {
  cm <- weighted_cor_auto(data, vars, data$weight)
  if (any(is.na(cm))) return(NA)
  if (any(eigen(cm)$values < 0)) cm <- as.matrix(Matrix::nearPD(cm)$mat)
  net <- tryCatch(EBICglasso(cm, n=nrow(data), gamma=0.5), error=function(e) NULL)
  if (is.null(net)) return(NA)
  net['GT', 'Stranger']
}

# One wave bootstrap CI for a single country
boot_ci_one <- function(data, n_boot=200) {
  n <- nrow(data)
  orig <- gt_stranger_edge(data)
  if (is.na(orig)) return(c(orig, NA, NA))
  # fix rng per call via sample()
  boots <- replicate(n_boot, {
    idx <- sample.int(n, size=n, replace=TRUE)
    gt_stranger_edge(data[idx, ])
  })
  boots <- boots[is.finite(boots)]
  if (length(boots) < 20) return(c(orig, NA, NA))
  c(orig, quantile(boots, 0.025), quantile(boots, 0.975))
}

common <- sort(intersect(unique(wvs6$country), unique(wvs7$country)))
cat(sprintf("Bootstrapping GT-Stranger CI for %d countries (200 reps each)...\n", length(common)))

n_boot <- 200
res <- mclapply(common, function(c) {
  cname <- country_names[as.character(c)]
  if (is.na(cname)) cname <- as.character(c)
  d6 <- wvs6[wvs6$country == c, ]; d7 <- wvs7[wvs7$country == c, ]
  if (nrow(d6) < 50 || nrow(d7) < 50) return(NULL)
  r6 <- boot_ci_one(d6, n_boot)
  r7 <- boot_ci_one(d7, n_boot)
  cat(sprintf("  %s done\n", cname))
  data.frame(country=c, country_name=cname,
             wvs6=r6[1], wvs6_ci_lower=r6[2], wvs6_ci_upper=r6[3],
             wvs7=r7[1], wvs7_ci_lower=r7[2], wvs7_ci_upper=r7[3])
}, mc.cores=4)

res <- do.call(rbind, res[!sapply(res, is.null)])
write.csv(res, file.path(out_dir, 'gt_stranger_bootstrap_ci.csv'), row.names=FALSE)
cat(sprintf("\nSaved: %s (%d countries)\n", file.path(out_dir,'gt_stranger_bootstrap_ci.csv'), nrow(res)))
print(head(res))
cat("\n=== DONE ===\n")
