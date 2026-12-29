# ==============================================================================
# 14: Revision (R1) — taxa found in non-overlapping occupancy classes (Table S1)
#   Occupancy = number of sites at which a taxon was recorded in the dataset.
#   Local : 1, 2, 3-4, 5-8, >8 sites (of 53); all ASVs excluding single-site ASVs
#           single-site ASVs supported by >= 10 reads; all ASVs supported by >= 10 reads
#   Global: 1, 2-5, 6-10, 11-25, >25 sites (of 5,000); all SHs excluding single-site SHs
# Input : revision_trajectories_local.rds, revision_trajectories_global.rds (10), community tables
# Output: revision_occupancy_classes.json (and a printed table)
# ==============================================================================
suppressMessages({library(Matrix)})
pp <- function(a, b) if (all(a == b)) NA_real_ else stats::t.test(a, b, paired = TRUE)$p.value   # two-sided
# position at which each taxon is first recorded along a trajectory (Inf if never)
first_pos <- function(i, j, n_sites, n_taxa, S) { pos <- rep(Inf, n_sites); pos[S] <- seq_along(S); p <- pos[i]; o <- order(j, p); jj <- j[o]; p <- p[o]
  out <- rep(Inf, n_taxa); k <- !duplicated(jj); out[jj[k]] <- p[k]; out }
classes_table <- function(res, i, j, n_sites, n_taxa, sets, ns) {
  fp <- lapply(c(BAS = "BAS", Random = "Random", Oracle = "Oracle"), function(a) sapply(res, function(x) first_pos(i, j, n_sites, n_taxa, x$traj[[a]])))   # taxa x runs
  do.call(rbind, lapply(names(sets), function(nm) do.call(rbind, lapply(ns, function(n) {
    v <- lapply(fp, function(m) colSums(m[sets[[nm]], , drop = FALSE] <= n))
    data.frame(class = nm, n_taxa = sum(sets[[nm]]), n = n, BAS = mean(v$BAS), Random = mean(v$Random), Oracle = mean(v$Oracle),
               diff_pct = 100 * mean(v$BAS - v$Random) / mean(v$Random), p = pp(v$BAS, v$Random), stringsAsFactors = FALSE) }))))
}
# ---- Local -------------------------------------------------------------------
paL <- readRDS("comm_data_pa_local.rds"); resL <- readRDS("revision_trajectories_local.rds")
asv <- read.csv("comm_data_Shigyo_et_al_2022.csv", row.names = 1, check.names = FALSE); asv <- asv[, colSums(asv) > 0]
stopifnot(identical(dim(paL), dim(asv)), all((as.matrix(asv) > 0) == (paL > 0)))
occL <- colSums(paL > 0); reads <- colSums(asv); tr <- which(paL > 0, arr.ind = TRUE)
setsL <- list("1 site" = occL == 1, "2 sites" = occL == 2, "3-4 sites" = occL %in% 3:4, "5-8 sites" = occL %in% 5:8, ">8 sites" = occL > 8,
              "All excluding single-site" = occL >= 2, "Single-site, >=10 reads" = occL == 1 & reads >= 10, "All, >=10 reads" = reads >= 10)
tabL <- classes_table(resL, tr[, 1], tr[, 2], nrow(paL), ncol(paL), setsL, c(20, 30))
# ---- Global ------------------------------------------------------------------
paG <- readRDS("comm_pa_sp_GlobalFungi.rds"); resG <- readRDS("revision_trajectories_global.rds")
sm <- Matrix::summary(as(paG, "generalMatrix")); occG <- as.numeric(Matrix::colSums(paG))
setsG <- list("1 site" = occG == 1, "2-5 sites" = occG %in% 2:5, "6-10 sites" = occG %in% 6:10, "11-25 sites" = occG %in% 11:25, ">25 sites" = occG > 25,
              "All excluding single-site" = occG >= 2)
tabG <- classes_table(resG, sm$i, sm$j, nrow(paG), ncol(paG), setsG, c(1500, 3000))
options(width = 200); print(tabL, digits = 5); print(tabG, digits = 6)
s1 <- occL == 1
info <- list(local_reads_per_sample = as.list(range(rowSums(asv))), local_reads_median = median(rowSums(asv)), single_site = sum(s1), single_site_1read = sum(s1 & reads == 1),
             single_site_2reads = sum(s1 & reads == 2), single_site_median_reads = median(reads[s1]), single_site_ge10 = sum(s1 & reads >= 10), all_ge10 = sum(reads >= 10))
print(unlist(info))
writeLines(jsonlite::toJSON(list(local = tabL, global = tabG, info = info), auto_unbox = TRUE, digits = 8, pretty = TRUE, na = "null"), "revision_occupancy_classes.json")
