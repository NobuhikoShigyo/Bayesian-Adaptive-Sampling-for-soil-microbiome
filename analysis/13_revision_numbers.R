# ==============================================================================
# 13: Revision (R1) — numbers quoted in the revised manuscript and in the response letter
# Input : revision_summary.rds (11), master_data_GlobalFungi.rds, revision_manipulated_idx.rds, simulation_results_Fig3AB.rds (03)
# Output: revision_numbers.json
# ==============================================================================
suppressMessages({library(dplyr); library(tidyr)})
out <- readRDS("revision_summary.rds"); mdG <- readRDS("master_data_GlobalFungi.rds"); manip <- readRDS("revision_manipulated_idx.rds")
pp <- function(a, b, alt = "greater") stats::t.test(a, b, paired = TRUE, alternative = alt)$p.value
gap <- function(cur, set, n) { w <- cur %>% filter(Set == set, n_samples == n, Method %in% c("BAS", "Random", "Oracle")) %>% pivot_wider(names_from = Method, values_from = Found)
  list(BAS = mean(w$BAS), BAS_sd = sd(w$BAS), Random = mean(w$Random), Random_sd = sd(w$Random), Oracle = mean(w$Oracle), Oracle_sd = sd(w$Oracle), gain = 100 * mean(w$BAS - w$Random) / mean(w$Random),
       gap = 100 * mean(w$BAS - w$Random) / mean(w$Oracle - w$Random), p = pp(w$BAS, w$Random)) }
res <- list()
res$local_sets <- lapply(setNames(nm = c("All", "<=8", "<=4", "<=2", "<=1")), function(s) lapply(setNames(nm = c("10", "20", "30")), function(n) gap(out$local_curves, s, as.integer(n))))
res$global_sets <- lapply(setNames(nm = c("All", "<=25", "<=10", "<=5", "<=1")), function(s) lapply(setNames(nm = c("1200", "1500", "2000", "2500", "3000")), function(n) gap(out$global_curves, s, as.integer(n))))
res$n_taxa <- list(local = as.list(out$local_n_taxa), global = as.list(out$global_n_taxa))
wL <- out$local_curves %>% filter(Set == "All") %>% select(SimID, Method, n_samples, Found) %>% pivot_wider(names_from = Method, values_from = Found)
res$local_arms <- lapply(setNames(nm = c("10", "15", "20", "25", "30")), function(n) { w <- wL[wL$n_samples == as.integer(n), ]
  c(lapply(setNames(nm = setdiff(names(w), c("SimID", "n_samples"))), function(a) list(mean = mean(w[[a]]), sd = sd(w[[a]]))),
    list(rk_minus_alt = mean(w$BAS - w[["BAS (0.2/0.4/0.4)"]]), p_rk_alt = pp(w$BAS, w[["BAS (0.2/0.4/0.4)"]], "two.sided"),
         rk_minus_qrf = mean(w$BAS - w[["BAS (QRF)"]]), p_rk_qrf = pp(w$BAS, w[["BAS (QRF)"]], "two.sided"),
         qrf_minus_rnd = mean(w[["BAS (QRF)"]] - w$Random), p_qrf_rnd = pp(w[["BAS (QRF)"]], w$Random),
         qrfdef_minus_rnd = mean(w[["BAS (QRF, default node size)"]] - w$Random), p_qrfdef_rnd = pp(w[["BAS (QRF, default node size)"]], w$Random, "two.sided"))) })
res$local_skill <- out$local_skill %>% group_by(Method, n_train) %>% summarise(rho = mean(rho_all, na.rm = TRUE), .groups = "drop") %>% as.data.frame()
res$global_skill <- out$global_skill %>% group_by(n_train) %>% summarise(rho_all = mean(rho_all), rho_batch = mean(rho_batch), .groups = "drop") %>% as.data.frame()
res$share <- out$global_share %>% group_by(n_samples, Method) %>% summarise(manip_pct = 100 * mean(Manipulated), south_pct = 100 * mean(South), .groups = "drop") %>% as.data.frame()
res$manip <- list(n = length(manip), pool_pct = 100 * out$manip_pool, median_manip = median(mdG$TrueRichness[manip]), median_other = median(mdG$TrueRichness[-manip]))
old <- readRDS("simulation_results_Fig3AB.rds")   # main analysis (03), for comparison
res$submitted_global <- old %>% filter(n_samples %in% c(1500, 3000)) %>% group_by(Method, n_samples) %>% summarise(mean = mean(Richness), sd = sd(Richness), .groups = "drop") %>% as.data.frame()
writeLines(jsonlite::toJSON(res, auto_unbox = TRUE, digits = 6, pretty = TRUE), "revision_numbers.json")
cat("written revision_numbers.json\n")
