# ==============================================================================
# 10: Revision analyses (R1) — site-selection trajectories on the evaluation pilot sets
#
# Stores the order in which sites were selected, so that any occupancy threshold for
# "range-restricted" taxa can be evaluated afterwards (11_revision_summaries.R).
#   Local  (sims 51-150): BAS (regression kriging, tuned weights 0.4/0.2/0.4)
#                         BAS (regression kriging, weights 0.2/0.4/0.4)
#                         BAS (Quantile Regression Forest, covariates pH, WC, X, Y; tuned weights;
#                              minimum node size 1, and ranger default 5)
#                         Random, Oracle
#   Global (sims 11-110): BAS (QRF, tuned weights 0.2/0.6/0.2), Random, Oracle
# Also stores the predictive skill of the richness model (Spearman correlation between
# predicted and observed richness) at successive training-set sizes.
# Output: revision_trajectories_local.rds, revision_trajectories_global.rds
# ==============================================================================
suppressMessages({library(dplyr); library(foreach); library(doParallel); library(Matrix)})
source("bas_core.R")
N_SIM     <- as.integer(Sys.getenv("N_SIM", "100"))
N_WORKERS <- as.integer(Sys.getenv("N_WORKERS", "8"))
N_TREES   <- as.integer(Sys.getenv("N_TREES", "200"))
OFF_L <- 50; OFF_G <- 10
W_LOCAL <- c(0.4, 0.2, 0.4); W_LOCAL_ALT <- c(0.2, 0.4, 0.4); W_GLOBAL <- c(0.2, 0.6, 0.2)
COVS_QRF_LOCAL <- c("pH", "WC", "X", "Y")
spearman <- function(a, b) if (length(a) > 2 && stats::sd(a) > 0 && stats::sd(b) > 0) suppressWarnings(stats::cor(a, b, method = "spearman")) else NA_real_

cl <- makeCluster(N_WORKERS, type = "PSOCK"); registerDoParallel(cl)
clusterEvalQ(cl, { source("bas_core.R"); library(Matrix) })

# ---- Local -------------------------------------------------------------------
if (!file.exists("revision_trajectories_local.rds")) {
  mdL <- readRDS("master_data_local.rds"); paL <- readRDS("comm_data_pa_local.rds")
  clusterExport(cl, c("mdL", "paL", "W_LOCAL", "W_LOCAL_ALT", "COVS_QRF_LOCAL", "N_TREES", "spearman"))
  resL <- foreach(sim = OFF_L + (1:N_SIM), .packages = "Matrix") %dopar% {
    pl <- draw_pilot_local(sim, nrow(mdL), 5)
    run <- function(st, ...) run_campaign(st, mdL, paL, pl$init, pl$rnd_order, 5, 5, ...)
    tr <- list(BAS = run("BAS", engine = "rk", w = W_LOCAL))                 # first, as in 01
    tr[["BAS (0.2/0.4/0.4)"]] <- run("BAS", engine = "rk", w = W_LOCAL_ALT)
    tr[["BAS (QRF)"]] <- run("BAS", engine = "qrf", w = W_LOCAL, covs = COVS_QRF_LOCAL, n_trees = N_TREES, min_node = 1)
    tr[["BAS (QRF, default node size)"]] <- run("BAS", engine = "qrf", w = W_LOCAL, covs = COVS_QRF_LOCAL, n_trees = N_TREES)
    tr$Random <- run("Random"); tr$Oracle <- run("Oracle")
    # predictive skill of the richness model along the two BAS campaigns
    skill <- do.call(rbind, lapply(c("BAS", "BAS (QRF)"), function(arm) do.call(rbind, lapply(seq(5, 25, 5), function(n) {
      S <- tr[[arm]][1:n]; U <- setdiff(seq_len(nrow(mdL)), S); nb <- tr[[arm]][(n + 1):(n + 5)]
      p <- if (arm == "BAS") engine_rk(mdL, S, U, mdL$TrueRichness[S], novelty_of(paL, S))
           else engine_qrf(mdL, S, U, mdL$TrueRichness[S], novelty_of(paL, S), covs = COVS_QRF_LOCAL, n_trees = N_TREES, min_node = 1)
      if (is.null(p)) return(data.frame(SimID = sim, Method = arm, n_train = n, rho_all = NA, err_batch = NA))
      data.frame(SimID = sim, Method = arm, n_train = n, rho_all = spearman(p$rich, mdL$TrueRichness[U]),
                 err_batch = mean(abs(p$rich[match(nb, U)] - mdL$TrueRichness[nb]) / mdL$TrueRichness[nb])) }))))
    list(sim = sim, traj = tr, skill = skill)
  }
  saveRDS(resL, "revision_trajectories_local.rds"); message("local done")
}

# ---- Global ------------------------------------------------------------------
if (!file.exists("revision_trajectories_global.rds")) {
  mdG <- readRDS("master_data_GlobalFungi.rds"); paG <- readRDS("comm_pa_sp_GlobalFungi.rds")
  clusterExport(cl, c("mdG", "paG", "W_GLOBAL", "N_TREES", "spearman"))
  t0 <- Sys.time()
  resG <- foreach(sim = OFF_G + (1:N_SIM), .packages = "Matrix") %dopar% {
    pl <- draw_pilot_global(sim, mdG, 1000)
    run <- function(st, ...) run_campaign(st, mdG, paG, pl$init, pl$rnd_order, 100, 20, ...)
    tr <- list(BAS = run("BAS", engine = "qrf", w = W_GLOBAL, n_trees = N_TREES))   # first, as in 03
    tr$Random <- run("Random"); tr$Oracle <- run("Oracle")
    covs <- c("pH", "MAT", "MAP", "SOC", "X", "Y")
    skill <- do.call(rbind, lapply(c(1000, 1500, 2000, 2500), function(n) {
      S <- tr$BAS[1:n]; U <- setdiff(seq_len(nrow(mdG)), S); nb <- tr$BAS[(n + 1):(n + 100)]
      d <- mdG[S, covs, drop = FALSE]; d$y <- mdG$TrueRichness[S]
      m <- ranger::ranger(y ~ ., data = d, num.trees = N_TREES, num.threads = 1)
      pr <- predict(m, data = mdG[U, covs, drop = FALSE])$predictions
      data.frame(SimID = sim, Method = "BAS", n_train = n, rho_all = spearman(pr, mdG$TrueRichness[U]),
                 rho_batch = spearman(pr[match(nb, U)], mdG$TrueRichness[nb]),
                 err_batch = mean(abs(pr[match(nb, U)] - mdG$TrueRichness[nb]) / pmax(mdG$TrueRichness[nb], 1))) }))
    list(sim = sim, traj = tr, skill = skill)
  }
  saveRDS(resG, "revision_trajectories_global.rds"); message("global done: ", format(Sys.time() - t0))
}
stopCluster(cl)
