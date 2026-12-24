# Mixed MGM selected by author: GT binary categorical, six ordinal targets
# treated as Gaussian numeric approximations. Direct survey weights.
# Signed adjacency from wadj * signs, with binarySign=TRUE.
library(mgm)
set.seed(12345)
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<2) stop("Usage: Rscript code/estimate_mgm.R PRIVATE_DATA_DIR OUTPUT_DIR")
private_dir <- normalizePath(args[1]); output_dir <- args[2]
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
script <- sub("^--file=", "", commandArgs()[grep("^--file=",commandArgs())])
pkg_root <- normalizePath(file.path(dirname(script),".."))
meta <- read.csv(file.path(pkg_root,"data/derived/country_region.csv"))
ref <- read.csv(file.path(pkg_root,"data/derived/country_edge_weights_weighted.csv"))
cn <- unique(ref[,c("country","country_name")])
common <- sort(unique(ref$country))
vars <- c("GT","Family","Neighborhood","Know","Stranger","OtherReligion","OtherNationality")
levels_declared <- c(2L,rep(4L,6))
edges <- unlist(lapply(1:6,function(i)paste(vars[i],vars[(i+1):7],sep="-")))
networks <- list(); audit <- list(); fails <- list()
for(wave in c("wvs6","wvs7")) {
    d <- read.csv(file.path(private_dir,paste0(wave,"_trust_weighted.csv")))
    networks[[wave]] <- list()
    for(c in common) {
        z <- d[d$country==c,c(vars,"weight")]
        stopifnot(nrow(z)>=50,all(complete.cases(z)),all(z$weight>0))
        lev <- sapply(z[,vars],function(x)length(unique(x)))
        stopifnot(all(lev>=2),all(lev<=levels_declared))
        x <- as.matrix(z[,vars])
        x[,"GT"] <- x[,"GT"] - 1 # 0=trust, 1=careful; aligns with targets: higher=less trust
        fit <- tryCatch(mgm(data=x,type=c("c",rep("g",6)),level=c(2,rep(1,6)),
                            weights=z$weight,k=2,lambdaSel="EBIC",lambdaGam=.5,
                            ruleReg="AND",threshold="LW",scale=TRUE,binarySign=TRUE,
                            pbar=FALSE,saveModels=FALSE,saveData=FALSE),
                        error=function(e)e)
        if(inherits(fit,"error")) {
            fails[[length(fails)+1]] <- data.frame(country=c,wave=wave,error=conditionMessage(fit))
            next
        }
        stopifnot(!any(fit$pairwise$wadj>0 & fit$pairwise$signs==0))
        net <- fit$pairwise$wadj
        nz <- net > 0
        net[nz] <- net[nz] * fit$pairwise$signs[nz]
        diag(net) <- 0
        dimnames(net)<-list(vars,vars)
        stopifnot(all(is.finite(net)),isTRUE(all.equal(net,t(net))))
        networks[[wave]][[as.character(c)]] <- net
        audit[[length(audit)+1]] <- data.frame(country=c,wave=wave,n=nrow(z),
            GT_levels=lev[1],Family_levels=lev[2],Neighborhood_levels=lev[3],
            Know_levels=lev[4],Stranger_levels=lev[5],OtherReligion_levels=lev[6],OtherNationality_levels=lev[7])
        cat(wave,c,"OK\n")
    }
}
if(length(fails)) {
 write.csv(do.call(rbind,fails),file.path(output_dir,"estimation_failures.csv"),row.names=FALSE)
 stop("Some networks failed: no incomplete result tables exported. Inspect estimation_failures.csv")
}
stopifnot(length(networks$wvs6)==41,length(networks$wvs7)==41)
rows <- list(); results <- list()
vec <- function(m)unlist(lapply(1:6,function(i)m[i,(i+1):7]))
for(c in common) {
 m6<-networks$wvs6[[as.character(c)]];m7<-networks$wvs7[[as.character(c)]]
 e6<-vec(m6);e7<-vec(m7);name<-cn$country_name[match(c,cn$country)]
 rows[[length(rows)+1]]<-data.frame(country=c,country_name=name,edge=edges,wvs6=e6,wvs7=e7,diff=e7-e6)
 results[[length(results)+1]]<-data.frame(country=c,country_name=name,
 region=meta$region_name[match(c,meta$country)],gt_stranger_wvs6=m6["GT","Stranger"],
 gt_stranger_wvs7=m7["GT","Stranger"],gt_stranger_diff=m7["GT","Stranger"]-m6["GT","Stranger"],
 structural_similarity=cor(e6,e7))
}
write.csv(do.call(rbind,rows),file.path(output_dir,"country_edge_weights_mgm.csv"),row.names=FALSE)
write.csv(do.call(rbind,results),file.path(output_dir,"network_analysis_results_mgm.csv"),row.names=FALSE)
write.csv(do.call(rbind,audit),file.path(output_dir,"MGM_category_audit.csv"),row.names=FALSE)
writeLines(c(paste("mgm version",packageVersion("mgm")),"type=c,g,g,g,g,g,g; level=2,1,1,1,1,1,1; GT=original-1 (0 trust,1 careful); targets original 1-4",
"weights=original survey weights, passed directly to mgm; k=2; EBIC gamma=.5; AND; threshold=LW",
"binarySign=TRUE; scale=TRUE; signed adjacency=wadj*signs; not identical to a partial correlation or an ordinal-link model"),file.path(output_dir,"MGM_specification.txt"))
