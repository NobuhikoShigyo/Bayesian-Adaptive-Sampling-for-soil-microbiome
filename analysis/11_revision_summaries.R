# ==============================================================================
# 11: Revision analyses (R1) — summaries and figures from the stored trajectories (10)
#   (a) range-restricted taxa at several occupancy thresholds (local <= 1, 2, 4, 8 sites; global <= 1, 5, 10, 25 sites)
#   (b) Case 1 with alternative weights (0.2/0.4/0.4) and with a Quantile Regression Forest engine
#   (c) predictive skill of the richness model as the training set grows
#   (d) share of samples from experimentally manipulated plots among the selected sites (global)
# Input : revision_trajectories_local.rds, revision_trajectories_global.rds (10), revision_manipulated_idx.rds
# Output: revision_summary.rds, FigS_RangeRestrictedThresholds.png/.pdf, FigS_Case1_EngineWeights.png/.pdf
# ==============================================================================
suppressMessages({library(dplyr); library(tidyr); library(Matrix); library(ggplot2); library(patchwork)})
source("bas_core.R")
pdf_dev <- if (isTRUE(capabilities("cairo"))) cairo_pdf else "pdf"   # cairo keeps the "\u2264" sign in the PDF
cols <- c("Oracle" = "#009E73", "BAS" = "#0072B2", "Random" = "#D55E00"); lts <- c("Oracle" = "dashed", "BAS" = "solid", "Random" = "solid")

# position (1..n) at which each taxon is first recorded along a trajectory S; Inf if never
first_pos <- function(trip, n_sites, n_taxa, S) {
  pos <- rep(Inf, n_sites); pos[S] <- seq_along(S)
  p <- pos[trip$i]; o <- order(trip$j, p); j <- trip$j[o]; p <- p[o]
  out <- rep(Inf, n_taxa); k <- !duplicated(j); out[j[k]] <- p[k]; out
}
curve_from_first <- function(fp, ns, sets) do.call(rbind, lapply(names(sets), function(nm) {
  f <- fp[sets[[nm]]]; data.frame(Set = nm, n_samples = ns, Found = vapply(ns, function(n) sum(f <= n), numeric(1))) }))

paired_p <- function(a, b, alt = "greater") stats::t.test(a, b, paired = TRUE, alternative = alt)$p.value
out <- list()

# ---- Local -------------------------------------------------------------------
mdL <- readRDS("master_data_local.rds"); paL <- readRDS("comm_data_pa_local.rds"); resL <- readRDS("revision_trajectories_local.rds")
tripL <- as.data.frame(which(paL > 0, arr.ind = TRUE)); names(tripL) <- c("i", "j"); occL <- colSums(paL > 0)
thrL <- c(1, 2, 4, 8); setsL <- c(list(All = rep(TRUE, ncol(paL))), setNames(lapply(thrL, function(t) occL <= t), paste0("<=", thrL)))
nsL <- seq(5, 30, 5)
curL <- do.call(rbind, lapply(resL, function(x) do.call(rbind, lapply(names(x$traj), function(a) {
  fp <- first_pos(tripL, nrow(paL), ncol(paL), x$traj[[a]]); cbind(SimID = x$sim, Method = a, curve_from_first(fp, nsL, setsL)) }))))
out$local_curves <- curL; out$local_n_taxa <- sapply(setsL, sum)
out$local_skill <- do.call(rbind, lapply(resL, `[[`, "skill"))

# ---- Global ------------------------------------------------------------------
mdG <- readRDS("master_data_GlobalFungi.rds"); paG <- readRDS("comm_pa_sp_GlobalFungi.rds"); resG <- readRDS("revision_trajectories_global.rds")
sm <- Matrix::summary(as(paG, "generalMatrix")); tripG <- data.frame(i = sm$i, j = sm$j); occG <- as.numeric(Matrix::colSums(paG))
thrG <- c(1, 5, 10, 25); setsG <- c(list(All = occG > 0), setNames(lapply(thrG, function(t) occG > 0 & occG <= t), paste0("<=", thrG)))
nsG <- seq(1000, 3000, 100)
curG <- do.call(rbind, lapply(resG, function(x) do.call(rbind, lapply(names(x$traj), function(a) {
  fp <- first_pos(tripG, nrow(paG), ncol(paG), x$traj[[a]]); cbind(SimID = x$sim, Method = a, curve_from_first(fp, nsG, setsG)) }))))
out$global_curves <- curG; out$global_n_taxa <- sapply(setsG, sum)
out$global_skill <- do.call(rbind, lapply(resG, `[[`, "skill"))
# revision_manipulated_idx.rds: rows of master_data_GlobalFungi.rds flagged manipulated == "YES" in the GlobalFungi sample metadata.
# The metadata file is not redistributed (README "Data"); if it is available locally the index can be rebuilt as follows.
if (!file.exists("revision_manipulated_idx.rds") && file.exists("metadata_5000_soc_res2.5.rds")) { meta <- readRDS("metadata_5000_soc_res2.5.rds")
  saveRDS(which(meta$manipulated[match(mdG$sample_ID, meta$sample_ID)] == "YES"), "revision_manipulated_idx.rds") }
manip <- readRDS("revision_manipulated_idx.rds"); south <- mdG$latitude < 20
out$global_share <- do.call(rbind, lapply(resG, function(x) do.call(rbind, lapply(names(x$traj), function(a) do.call(rbind, lapply(c(1000, 1500, 2000, 3000), function(n) {
  S <- x$traj[[a]][1:n]; data.frame(SimID = x$sim, Method = a, n_samples = n, Manipulated = mean(S %in% manip), South = mean(south[S])) }))))))
out$manip_pool <- length(manip) / nrow(mdG)
saveRDS(out, "revision_summary.rds")

# ---- Tables ------------------------------------------------------------------
tab <- function(cur, set, ns, methods) cur %>% filter(Set == set, n_samples %in% ns, Method %in% methods) %>% group_by(n_samples, Method) %>%
  summarise(mean = mean(Found), sd = sd(Found), .groups = "drop")
gap <- function(cur, set, ns) cur %>% filter(Set == set, n_samples %in% ns, Method %in% c("BAS", "Random", "Oracle")) %>%
  pivot_wider(names_from = Method, values_from = Found) %>% group_by(n_samples) %>%
  summarise(BAS_mean = mean(BAS), BAS_sd = sd(BAS), Random_mean = mean(Random), Random_sd = sd(Random), Oracle_mean = mean(Oracle), ratio = mean(BAS) / mean(Random),
            gain = mean(BAS - Random), gain_pct = 100 * mean(BAS - Random) / mean(Random), gap_closed_pct = 100 * mean(BAS - Random) / mean(Oracle - Random),
            p = paired_p(BAS, Random), .groups = "drop")
options(width = 200)
cat("\n================ LOCAL: taxa per set ================\n"); print(out$local_n_taxa); print(round(100 * out$local_n_taxa / out$local_n_taxa["All"], 1))
for (s in names(setsL)) { cat("\n--- local, set", s, "---\n"); print(as.data.frame(gap(curL, s, c(10, 20, 30))), digits = 5) }
cat("\n================ LOCAL: engines and weights (all taxa) ================\n")
wL <- curL %>% filter(Set == "All") %>% select(SimID, Method, n_samples, Found) %>% pivot_wider(names_from = Method, values_from = Found)
print(as.data.frame(wL %>% group_by(n_samples) %>% summarise(across(-SimID, list(m = mean, sd = sd)), .groups = "drop")), digits = 5)
for (n in c(10, 20, 30)) { w <- wL[wL$n_samples == n, ]
  cat(sprintf("n=%d  tuned vs 0.2/0.4/0.4: diff %.0f, two-sided P=%.3g | kriging vs QRF: diff %.0f, P=%.3g | QRF vs Random: diff %.0f, one-sided P=%.3g | QRF(default) vs Random: diff %.0f, P=%.3g\n", n,
              mean(w$BAS - w[["BAS (0.2/0.4/0.4)"]]), paired_p(w$BAS, w[["BAS (0.2/0.4/0.4)"]], "two.sided"),
              mean(w$BAS - w[["BAS (QRF)"]]), paired_p(w$BAS, w[["BAS (QRF)"]], "two.sided"),
              mean(w[["BAS (QRF)"]] - w$Random), paired_p(w[["BAS (QRF)"]], w$Random),
              mean(w[["BAS (QRF, default node size)"]] - w$Random), paired_p(w[["BAS (QRF, default node size)"]], w$Random, "two.sided"))) }
cat("\n--- local: rare (<=2) under the alternative arms ---\n")
print(as.data.frame(curL %>% filter(Set == "<=2", n_samples %in% c(20, 30)) %>% group_by(n_samples, Method) %>% summarise(m = mean(Found), sd = sd(Found), .groups = "drop")), digits = 5)
cat("\n--- local: predictive skill (Spearman rho between predicted and observed richness over the unsampled candidates) ---\n")
print(as.data.frame(out$local_skill %>% group_by(Method, n_train) %>% summarise(rho = mean(rho_all, na.rm = TRUE), rho_sd = sd(rho_all, na.rm = TRUE), n_na = sum(is.na(rho_all)), .groups = "drop")), digits = 3)

cat("\n================ GLOBAL: taxa per set ================\n"); print(out$global_n_taxa); print(round(100 * out$global_n_taxa / out$global_n_taxa["All"], 1))
for (s in names(setsG)) { cat("\n--- global, set", s, "---\n"); print(as.data.frame(gap(curG, s, c(1200, 1500, 2000, 2500, 3000))), digits = 6) }
cat("\n--- global: share of all taxa in the set recovered at n = 3000 ---\n")
print(as.data.frame(curG %>% filter(n_samples == 3000) %>% group_by(Set, Method) %>% summarise(found = mean(Found), .groups = "drop") %>%
  mutate(pct = 100 * found / out$global_n_taxa[Set]) %>% select(-found) %>% pivot_wider(names_from = Method, values_from = pct)), digits = 4)
cat("\n--- global: predictive skill ---\n")
print(as.data.frame(out$global_skill %>% group_by(n_train) %>% summarise(rho_all_sd = sd(rho_all), rho_all = mean(rho_all), rho_batch_sd = sd(rho_batch), rho_batch = mean(rho_batch), .groups = "drop")), digits = 3)
cat("\n--- global: share of manipulated-plot samples (pool =", round(100 * out$manip_pool, 2), "%) and of sites south of 20N ---\n")
print(as.data.frame(out$global_share %>% group_by(n_samples, Method) %>% summarise(manip_pct = 100 * mean(Manipulated), south_pct = 100 * mean(South), .groups = "drop")), digits = 3)

# ---- Figure: range-restricted taxa at several thresholds ---------------------
panel <- function(cur, set, n_taxa, lab, tag) {
  s <- cur %>% filter(Set == set, Method %in% names(cols)) %>% group_by(n_samples, Method) %>% summarise(Mean = mean(Found), SD = sd(Found), .groups = "drop") %>%
    mutate(Method = factor(Method, names(cols)))
  ggplot(s, aes(n_samples, Mean, color = Method, fill = Method, linetype = Method)) +
    geom_ribbon(aes(ymin = Mean - SD, ymax = Mean + SD), alpha = 0.15, linetype = 0) + geom_line(linewidth = 1) +
    scale_color_manual(values = cols) + scale_fill_manual(values = cols) + scale_linetype_manual(values = lts) +
    labs(tag = tag, x = "Number of Samples", y = "Taxa found", subtitle = sprintf("%s\n%s taxa (%.0f%% of all)", lab, format(n_taxa[set], big.mark = ","), 100 * n_taxa[set] / n_taxa["All"])) +
    theme_minimal(base_size = 12) + theme(legend.position = "bottom", legend.title = element_blank(), plot.subtitle = element_text(size = 10))
}
pl <- c(Map(function(t, tag) panel(curL, paste0("<=", t), out$local_n_taxa, sprintf("Local: ASVs at ≤ %d of 53 sites", t), tag), c(2, 4, 8), c("A", "B", "C")),
        Map(function(t, tag) panel(curG, paste0("<=", t), out$global_n_taxa, sprintf("Global: SHs at ≤ %d of 5,000 sites", t), tag), c(5, 10, 25), c("D", "E", "F")))
fig <- wrap_plots(pl, ncol = 3) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave("FigS_RangeRestrictedThresholds.png", fig, width = 13, height = 8.5, dpi = 300); ggsave("FigS_RangeRestrictedThresholds.pdf", fig, width = 13, height = 8.5, device = pdf_dev)

# ---- Figure: Case 1 with alternative weights and a forest engine -------------
arms <- c("Oracle" = "#009E73", "BAS" = "#0072B2", "BAS (0.2/0.4/0.4)" = "#56B4E9", "BAS (QRF)" = "#CC79A7", "Random" = "#D55E00")
labs_arm <- c("Oracle" = "Oracle", "BAS" = "BAS: kriging, weights 0.4/0.2/0.4 (main analysis)", "BAS (0.2/0.4/0.4)" = "BAS: kriging, weights 0.2/0.4/0.4",
              "BAS (QRF)" = "BAS: Quantile Regression Forest, weights 0.4/0.2/0.4", "Random" = "Random")
s <- curL %>% filter(Set == "All", Method %in% names(arms)) %>% group_by(n_samples, Method) %>% summarise(Mean = mean(Found), SD = sd(Found), .groups = "drop") %>% mutate(Method = factor(Method, names(arms)))
p2 <- ggplot(s, aes(n_samples, Mean, color = Method, fill = Method, linetype = Method)) +
  geom_ribbon(aes(ymin = Mean - SD, ymax = Mean + SD), alpha = 0.10, linetype = 0) + geom_line(linewidth = 1.1) +
  scale_color_manual(values = arms, labels = labs_arm) + scale_fill_manual(values = arms, labels = labs_arm) +
  scale_linetype_manual(values = c("Oracle" = "dashed", "BAS" = "solid", "BAS (0.2/0.4/0.4)" = "dashed", "BAS (QRF)" = "solid", "Random" = "solid"), labels = labs_arm) +
  labs(x = "Number of Samples", y = "Cumulative Richness") + theme_minimal(base_size = 13) +
  theme(legend.position = "bottom", legend.title = element_blank()) + guides(color = guide_legend(ncol = 1), fill = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1))
ggsave("FigS_Case1_EngineWeights.png", p2, width = 7.5, height = 7, dpi = 300); ggsave("FigS_Case1_EngineWeights.pdf", p2, width = 7.5, height = 7, device = pdf_dev)
