# Appendix D (R1): Three-wave network estimation for the locked 25-country panel.
# Uses the SAME weighted-polychoric + EBICglasso (gamma=0.5) method as the main R1
# analysis (mirrors appendix_c/02_network_analysis_wv5.R and 02_network_analysis_weighted.R),
# but restricted to the 25 countries common to WVS Waves 5, 6, 7
# (common_countries_wvs5_6_7.csv).
#
# Filters applied per the study design:
#   1. trust variables: negative values treated as missing
#   2. survey weight: missing or <= 0 dropped
#   3. country must be in the locked 25-country three-wave panel
#   4. country effective sample >= 50
#
# Output: appendix_d/country_edge_weights_three_wave.csv  (long: country, edge, wv5, wvs6, wvs7)
#         appendix_d/three_wave_networks.RData

library(qgraph)
library(wCorr)
library(Matrix)

set.seed(12345)
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<2) stop("Usage: Rscript code/estimate_three_wave.R PRIVATE_DATA_DIR OUTPUT_DIR")
private_dir <- normalizePath(args[1]); out_dir <- args[2]
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
pkg_root <- normalizePath(file.path(dirname(sub("^--file=", "", commandArgs()[grep("^--file=",commandArgs())])), ".."))
locked <- read.csv(file.path(pkg_root,"data/derived/common_countries_three_wave.csv"))$country
locked <- as.integer(locked)

vars <- c('GT', 'Family', 'Neighborhood', 'Know', 'Stranger', 'OtherReligion', 'OtherNationality')

country_names_map <- c(
    '32'='Argentina','36'='Australia','76'='Brazil','152'='Chile','156'='China',
    '158'='Taiwan','170'='Colombia','196'='Cyprus','276'='Germany','356'='India',
    '400'='Jordan','410'='South Korea','458'='Malaysia','484'='Mexico',
    '504'='Morocco','528'='Netherlands','604'='Peru','642'='Romania',
    '643'='Russia','764'='Thailand','792'='Turkey','804'='Ukraine',
    '818'='Egypt','840'='United States','858'='Uruguay')

# ---- weighted polychoric correlation matrix (wCorr), fallback weighted Spearman ----
weighted_cor_auto <- function(data, vars, weights) {
    cor_matrix <- matrix(0, length(vars), length(vars))
    rownames(cor_matrix) <- vars; colnames(cor_matrix) <- vars
    for (i in 1:length(vars)) {
        for (j in 1:length(vars)) {
            if (i == j) {
                cor_matrix[i, j] <- 1
            } else if (i < j) {
                x <- data[[vars[i]]]; y <- data[[vars[j]]]; w <- weights
                valid <- !is.na(x) & !is.na(y) & !is.na(w) & w > 0
                x <- x[valid]; y <- y[valid]; w <- w[valid]
                if (length(x) < 10) { cor_matrix[i,j] <- NA; cor_matrix[j,i] <- NA; next }
                w_cor <- tryCatch(
                    weightedCorr(x, y, weights = w, method = 'polychoric'),
                    error = function(e) weightedCorr(x, y, weights = w, method = 'spearman'))
                w_cor <- as.numeric(w_cor)
                if (!is.finite(w_cor)) w_cor <- NA
                cor_matrix[i, j] <- w_cor; cor_matrix[j, i] <- w_cor
            }
        }
    }
    cor_matrix
}

estimate_network_weighted <- function(data, vars, weight_col = 'weight') {
    net_data <- data[, c(vars, weight_col)]
    if (nrow(net_data) < 50) return(NULL)
    if (any(sapply(net_data[, vars], function(v) sd(v, na.rm=TRUE) == 0))) return(NULL)
    cor_matrix <- NULL
    tryCatch({
        cor_matrix <- weighted_cor_auto(net_data, vars, net_data[[weight_col]])
        if (any(is.na(cor_matrix))) return(NULL)
        if (any(eigen(cor_matrix)$values < 0))
            cor_matrix <- as.matrix(Matrix::nearPD(cor_matrix)$mat)
    }, error = function(e) { cor_matrix <<- NULL })
    if (is.null(cor_matrix)) return(NULL)
    tryCatch({
        net <- EBICglasso(cor_matrix, n = nrow(net_data), gamma = 0.5)
        colnames(net) <- vars; rownames(net) <- vars
        return(net)
    }, error = function(e) NULL)
}

clean_wave <- function(d) {
    # filter 1: negative trust values -> NA
    for (v in vars) d[[v]][d[[v]] < 0] <- NA
    # filter 2: weight missing or <= 0
    d <- d[!is.na(d$weight) & d$weight > 0, ]
    # filter 3: locked 25
    d <- d[d$country %in% locked, ]
    d
}

get_edges <- function(net) {
    if (is.null(net)) return(NULL)
    e <- net[lower.tri(net)]
    pr <- rownames(net); pc <- colnames(net)
    grid <- expand.grid(row = seq_along(pr), col = seq_along(pc))
    lt <- lower.tri(net)
    names(e) <- apply(grid[lt, ], 1, function(x) paste(pr[x[1]], pc[x[2]], sep='-'))
    e
}

w5  <- clean_wave(read.csv(file.path(private_dir,'wv5_trust_weighted.csv')))
w6  <- clean_wave(read.csv(file.path(private_dir,'wvs6_trust_weighted.csv')))
w7  <- clean_wave(read.csv(file.path(private_dir,'wvs7_trust_weighted.csv')))

estimate_all <- function(d, tag) {
    nets <- list()
    for (country in locked) {
        dc <- d[d$country == country, ]
        if (nrow(dc) < 50) next
        net <- estimate_network_weighted(dc, vars)
        if (!is.null(net)) nets[[as.character(country)]] <- net
    }
    cat(sprintf('%s: %d networks (of %d locked)\n', tag, length(nets), length(locked)))
    nets
}

networks_wvs5 <- estimate_all(w5, 'WVS5')
networks_wvs6 <- estimate_all(w6, 'WVS6')
networks_wvs7 <- estimate_all(w7, 'WVS7')

common <- Reduce(intersect, list(names(networks_wvs5), names(networks_wvs6), names(networks_wvs7)))
cat(sprintf('Common countries with networks in all three waves: %d\n', length(common)))

save(networks_wvs5, networks_wvs6, networks_wvs7, common, vars, file = file.path(out_dir,'three_wave_networks.RData'))

# ---- long edge-weight table (25 countries) ----
rows <- list()
for (c in common) {
    e5 <- get_edges(networks_wvs5[[c]])
    e6 <- get_edges(networks_wvs6[[c]])
    e7 <- get_edges(networks_wvs7[[c]])
    cn <- country_names_map[c]; if (is.na(cn)) cn <- c
    for (ed in names(e5)) {
        rows[[length(rows)+1]] <- data.frame(
            country = as.integer(c), country_name = cn, edge = ed,
            wv5 = unname(e5[ed]), wvs6 = unname(e6[ed]), wvs7 = unname(e7[ed]))
    }
}
edges_df <- do.call(rbind, rows)
write.csv(edges_df, file.path(out_dir,'country_edge_weights_three_wave.csv'), row.names = FALSE)
cat(sprintf('Saved: country_edge_weights_three_wave.csv  (%d rows, %d countries, %d edges)\n',
            nrow(edges_df), length(unique(edges_df$country)), length(unique(edges_df$edge))))

# GT-Stranger quick summary
gt <- edges_df[edges_df$edge %in% c('GT-Stranger','Stranger-GT'), ]
cat(sprintf('\nGT-Stranger (25 countries): W5 mean=%.3f sd=%.3f | W6 mean=%.3f sd=%.3f | W7 mean=%.3f sd=%.3f\n',
    mean(gt$wv5), sd(gt$wv5), mean(gt$wvs6), sd(gt$wvs6), mean(gt$wvs7), sd(gt$wvs7)))
