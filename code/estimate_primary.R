# Network Analysis with Survey Weights (R1: weighted polychoric correlation)
# Difference from original 02: weighted correlation now uses wCorr::weightedCorr
# with method="polychoric" (falls back to weighted Spearman on failure),
# instead of weights::wtd.cors (weighted Pearson).
# Method follows 09_new_weighted.R.

library(qgraph)
library(igraph)
library(dplyr)
library(tidyr)
library(wCorr)   # weighted polychoric correlation
library(Matrix)

set.seed(12345)

# Set working directory
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<2) stop("Usage: Rscript code/estimate_primary.R PRIVATE_DATA_DIR OUTPUT_DIR")
private_dir <- normalizePath(args[1]); out_dir <- args[2]
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
pkg_root <- normalizePath(file.path(dirname(sub("^--file=", "", commandArgs()[grep("^--file=",commandArgs())])), ".."))

# Load data
cat("Loading data...\n")
wvs6 <- read.csv(file.path(private_dir, 'wvs6_trust_weighted.csv'))
wvs7 <- read.csv(file.path(private_dir, 'wvs7_trust_weighted.csv'))
common_countries <- read.csv(file.path(pkg_root, 'data/derived/common_countries.csv'))
country_region <- read.csv(file.path(pkg_root, 'data/derived/country_region.csv'))

# Variable names for network
vars <- c('GT', 'Family', 'Neighborhood', 'Know', 'Stranger', 'OtherReligion', 'OtherNationality')

# Country names mapping
country_names <- c(
    '32' = 'Argentina', '36' = 'Australia', '51' = 'Armenia', '76' = 'Brazil',
    '152' = 'Chile', '156' = 'China', '158' = 'Taiwan', '170' = 'Colombia',
    '196' = 'Cyprus', '218' = 'Ecuador', '276' = 'Germany', '344' = 'Hong Kong',
    '356' = 'India', '368' = 'Iraq', '392' = 'Japan', '398' = 'Kazakhstan',
    '400' = 'Jordan', '410' = 'South Korea', '417' = 'Kyrgyzstan', '422' = 'Lebanon',
    '434' = 'Libya', '458' = 'Malaysia', '484' = 'Mexico', '504' = 'Morocco',
    '528' = 'Netherlands', '566' = 'Nigeria', '586' = 'Pakistan',
    '604' = 'Peru', '608' = 'Philippines', '642' = 'Romania', '643' = 'Russia',
    '702' = 'Singapore', '716' = 'Zimbabwe', '764' = 'Thailand', '788' = 'Tunisia',
    '792' = 'Turkey', '804' = 'Ukraine', '818' = 'Egypt', '840' = 'United States',
    '858' = 'Uruguay', '860' = 'Uzbekistan'
)

# ================== Weighted correlation matrix (polychoric, wCorr) ==================
weighted_cor_auto <- function(data, vars, weights) {
  cor_matrix <- matrix(0, length(vars), length(vars))
  rownames(cor_matrix) <- vars
  colnames(cor_matrix) <- vars

  for (i in 1:length(vars)) {
    for (j in 1:length(vars)) {
      if (i == j) {
        cor_matrix[i, j] <- 1
      } else if (i < j) {
        x <- data[[vars[i]]]
        y <- data[[vars[j]]]
        w <- weights
        # Drop missing
        valid <- !is.na(x) & !is.na(y) & !is.na(w)
        x <- x[valid]; y <- y[valid]; w <- w[valid]
        if (length(x) < 10) {
          cor_matrix[i, j] <- NA
          cor_matrix[j, i] <- NA
          next
        }
        # Weighted polychoric correlation; fall back to weighted Spearman
        w_cor <- tryCatch(
          weightedCorr(x, y, weights = w, method = "polychoric"),
          error = function(e) {
            warning(sprintf("Polychoric failed for %s-%s, using Spearman.", vars[i], vars[j]))
            weightedCorr(x, y, weights = w, method = "spearman")
          }
        )
        w_cor <- as.numeric(w_cor)
        # Guard against non-finite values
        if (!is.finite(w_cor)) w_cor <- NA
        cor_matrix[i, j] <- w_cor
        cor_matrix[j, i] <- w_cor
      }
    }
  }
  return(cor_matrix)
}

# Function to estimate network using EBICglasso with weighted polychoric correlation
estimate_network_weighted <- function(data, vars, weight_col = 'weight') {
    net_data <- data[, c(vars, weight_col)]

    if (nrow(net_data) < 50) {
        return(NULL)
    }

    if (any(sapply(net_data[, vars], sd) == 0)) {
        return(NULL)
    }

    cor_matrix <- NULL
    tryCatch({
        cor_matrix <- weighted_cor_auto(net_data, vars, net_data[[weight_col]])

        if (any(is.na(cor_matrix))) {
            return(NULL)
        }

        # Make positive definite if needed
        if (any(eigen(cor_matrix)$values < 0)) {
            cor_matrix <- as.matrix(Matrix::nearPD(cor_matrix)$mat)
        }
    }, error = function(e) {
        cor_matrix <<- NULL
    })

    if (is.null(cor_matrix)) return(NULL)

    tryCatch({
        net <- EBICglasso(cor_matrix, n = nrow(net_data), gamma = 0.5)
        colnames(net) <- vars
        rownames(net) <- vars
        return(net)
    }, error = function(e) {
        return(NULL)
    })
}

# Function to extract edge weights as vector
get_edge_vector <- function(net) {
    if (is.null(net)) return(NULL)
    edges <- net[lower.tri(net)]
    names(edges) <- apply(expand.grid(colnames(net), rownames(net))[lower.tri(net), ], 1,
                          function(x) paste(x[2], x[1], sep="-"))
    return(edges)
}

# ============================================
# Analyze WVS6 with weights
# ============================================
cat("\n=== Analyzing WVS6 with weights ===\n")
networks_wvs6 <- list()
for (country in common_countries$country) {
    data_country <- wvs6[wvs6$country == country, ]
    if (nrow(data_country) >= 50) {
        cat(sprintf("Country %d (%s): n=%d\n", country, country_names[as.character(country)], nrow(data_country)))
        net <- estimate_network_weighted(data_country, vars)
        if (!is.null(net)) {
            networks_wvs6[[as.character(country)]] <- net
        }
    }
}
cat(sprintf("WVS6: Estimated %d networks\n", length(networks_wvs6)))

# ============================================
# Analyze WVS7 with weights
# ============================================
cat("\n=== Analyzing WVS7 with weights ===\n")
networks_wvs7 <- list()
for (country in common_countries$country) {
    data_country <- wvs7[wvs7$country == country, ]
    if (nrow(data_country) >= 50) {
        cat(sprintf("Country %d (%s): n=%d\n", country, country_names[as.character(country)], nrow(data_country)))
        net <- estimate_network_weighted(data_country, vars)
        if (!is.null(net)) {
            networks_wvs7[[as.character(country)]] <- net
        }
    }
}
cat(sprintf("WVS7: Estimated %d networks\n", length(networks_wvs7)))

# ============================================
# Find countries with networks in both waves
# ============================================
common_with_networks <- intersect(names(networks_wvs6), names(networks_wvs7))
cat(sprintf("\nCountries with networks in both waves: %d\n", length(common_with_networks)))

# ============================================
# Extract GT-Stranger edge weight for each country
# ============================================
gt_stranger_wvs6 <- sapply(common_with_networks, function(c) {
    net <- networks_wvs6[[c]]
    net['GT', 'Stranger']
})

gt_stranger_wvs7 <- sapply(common_with_networks, function(c) {
    net <- networks_wvs7[[c]]
    net['GT', 'Stranger']
})

# ============================================
# Calculate structural similarity between WVS6 and WVS7
# ============================================
structural_similarity <- sapply(common_with_networks, function(c) {
    edges6 <- get_edge_vector(networks_wvs6[[c]])
    edges7 <- get_edge_vector(networks_wvs7[[c]])
    if (!is.null(edges6) && !is.null(edges7)) {
        cor(edges6, edges7)
    } else {
        NA
    }
})

# ============================================
# Create results dataframe
# ============================================
results <- data.frame(
    country = as.integer(common_with_networks),
    country_name = sapply(common_with_networks, function(c) country_names[c]),
    gt_stranger_wvs6 = gt_stranger_wvs6,
    gt_stranger_wvs7 = gt_stranger_wvs7,
    structural_similarity = structural_similarity
)

results <- merge(results, country_region, by = 'country', all.x = TRUE)
results$gt_stranger_diff <- results$gt_stranger_wvs7 - results$gt_stranger_wvs6

results <- results[, c('country', 'country_name', 'region_name',
                       'gt_stranger_wvs6', 'gt_stranger_wvs7', 'gt_stranger_diff',
                       'structural_similarity')]
colnames(results)[3] <- 'region'

write.csv(results, file.path(out_dir, 'network_analysis_results_weighted.csv'), row.names = FALSE)
cat("\nResults saved to R1/network_analysis_results_weighted.csv\n")

cat("\n=== Summary Statistics ===\n")
cat(sprintf("GT-Stranger WVS6: Mean = %.4f, SD = %.4f\n",
            mean(results$gt_stranger_wvs6), sd(results$gt_stranger_wvs6)))
cat(sprintf("GT-Stranger WVS7: Mean = %.4f, SD = %.4f\n",
            mean(results$gt_stranger_wvs7), sd(results$gt_stranger_wvs7)))
cat(sprintf("GT-Stranger Difference: Mean = %.4f, SD = %.4f\n",
            mean(results$gt_stranger_diff), sd(results$gt_stranger_diff)))
cat(sprintf("Structural Similarity: Mean = %.4f, SD = %.4f\n",
            mean(results$structural_similarity), sd(results$structural_similarity)))

# ============================================
# Extract all edge weights for each country
# ============================================
cat("\n=== Extracting all edge weights ===\n")

all_edges <- data.frame()

for (c in common_with_networks) {
    edges6 <- get_edge_vector(networks_wvs6[[c]])
    edges7 <- get_edge_vector(networks_wvs7[[c]])

    if (!is.null(edges6) && !is.null(edges7)) {
        edge_df <- data.frame(
            country = as.integer(c),
            country_name = country_names[c],
            edge = names(edges6),
            wvs6 = as.numeric(edges6),
            wvs7 = as.numeric(edges7),
            diff = as.numeric(edges7) - as.numeric(edges6)
        )
        all_edges <- rbind(all_edges, edge_df)
    }
}

write.csv(all_edges, file.path(out_dir, 'country_edge_weights_weighted.csv'), row.names = FALSE)
cat("Edge weights saved to R1/country_edge_weights_weighted.csv\n")

cat("\n=== Network Analysis Complete ===\n")
