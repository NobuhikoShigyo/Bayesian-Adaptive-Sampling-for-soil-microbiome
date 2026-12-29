# ==============================================================================
# 12: Revision (R1) — static spatial-trajectory figures for the main text
#   Fig. 3 (former Fig. S3): local case study, n = 5, 10, 20, 30
#   Fig. 5 (former Fig. S4): global case study, n = 1,000, 1,500, 2,000, 3,000
# Same campaigns as 08_BAS_SpatialTrajectory_Fig2_Fig3.R (seed 42, same weights and engines);
# only the layout differs: no title, a symbol key, non-overlapping axis labels, tight margins.
# Output: Fig3_SpatialTrajectory_local.png/.pdf, Fig5_SpatialTrajectory_global.png/.pdf
# ==============================================================================
suppressMessages({library(dplyr); library(ggplot2); library(sp); library(sf); library(Matrix); library(gstat)})
source("bas_core.R")
set.seed(42)
pdf_dev <- if (isTRUE(capabilities("cairo"))) cairo_pdf else "pdf"

LV   <- c("Newly selected", "Previously selected", "Unsampled")
FILL <- c("Newly selected" = "#D55E00", "Previously selected" = "#56B4E9", "Unsampled" = "black")
SHP  <- c("Newly selected" = 23, "Previously selected" = 21, "Unsampled" = 21)
panel_df <- function(master_df, traj_list, labels) bind_rows(lapply(seq_along(traj_list), function(s) master_df %>%
  mutate(site_idx = seq_len(n()),
         Status = factor(case_when(site_idx %in% traj_list[[s]]$new ~ LV[1], site_idx %in% traj_list[[s]]$sampled ~ LV[2], TRUE ~ LV[3]), levels = LV),
         Panel = factor(labels[s], levels = labels))))
points_layers <- function(df, sizes, strokes, alpha_uns) list(
  geom_point(data = df %>% filter(Status == LV[3]), aes(x = px, y = py, fill = Status, shape = Status, size = Status), color = "black", stroke = strokes[3], alpha = alpha_uns),
  geom_point(data = df %>% filter(Status == LV[2]), aes(x = px, y = py, fill = Status, shape = Status, size = Status), color = "white", stroke = strokes[2]),
  geom_point(data = df %>% filter(Status == LV[1]), aes(x = px, y = py, fill = Status, shape = Status, size = Status), color = "white", stroke = strokes[1]),
  scale_fill_manual(values = FILL, limits = LV, drop = FALSE), scale_shape_manual(values = SHP, limits = LV, drop = FALSE),
  scale_size_manual(values = setNames(sizes, LV), limits = LV, drop = FALSE),
  guides(fill = guide_legend(override.aes = list(color = c("white", "white", "black"), alpha = 1, size = c(4.5, 3.5, 2.2))), shape = guide_legend(), size = "none"))

# ---- Local (as Section A of 08) ------------------------------------------------
asv_raw  <- read.csv("comm_data_Shigyo_et_al_2022.csv", row.names = 1, header = TRUE, check.names = FALSE)
site_raw <- read.csv("site_data_Shigyo_et_al_2022.csv", header = TRUE)
common_sites <- intersect(rownames(asv_raw), site_raw$SiteID)
asv_mat <- asv_raw[common_sites, ]
site_f2 <- site_raw %>% filter(SiteID %in% common_sites) %>% arrange(match(SiteID, common_sites))
asv_mat <- asv_mat[, colSums(asv_mat) > 0]
comm_pa_f2 <- (as.matrix(asv_mat) > 0) * 1L
master_f2 <- site_f2 %>% left_join(data.frame(SiteID = rownames(comm_pa_f2), TrueRichness = rowSums(comm_pa_f2)), by = "SiteID") %>% rename(X = lon, Y = lat)
N_F2 <- nrow(master_f2)
shp_boundary <- sf::st_read("boundary_polygon.shp", quiet = TRUE) |> sf::st_set_crs(32654) |> sf::st_transform(4326)
shp_contour  <- suppressWarnings(sf::st_read("contour1.shp", quiet = TRUE) |> sf::st_set_crs(6677) |> sf::st_transform(4326) |> sf::st_intersection(shp_boundary))
set.seed(42)
init_idx_f2 <- sample(seq_len(N_F2), 5); rnd_f2 <- sample(setdiff(seq_len(N_F2), init_idx_f2))
traj_f2 <- list(); prev_f2 <- integer(0)
rec_f2 <- function(S, b) { traj_f2[[b + 1L]] <<- list(n = length(S), sampled = S, new = setdiff(S, prev_f2)); prev_f2 <<- S }
invisible(run_campaign("BAS", master_f2, comm_pa_f2, init_idx_f2, rnd_f2, batch = 5, n_batches = 5, engine = "rk", w = c(0.4, 0.2, 0.4), record = rec_f2))
snaps <- seq(5, 30, 5); idx <- which(snaps %in% c(5, 10, 20, 30))
dfL <- panel_df(master_f2, traj_f2[idx], paste0("n = ", snaps[idx])) %>% mutate(px = X, py = Y)
p3 <- ggplot() +
  geom_sf(data = shp_boundary, fill = "grey96", color = "black", linewidth = 0.7, inherit.aes = FALSE) +
  geom_sf(data = shp_contour, color = "grey55", linewidth = 0.25, inherit.aes = FALSE) +
  points_layers(dfL, sizes = c(4.5, 3.0, 1.8), strokes = c(0.8, 0.6, 0.2), alpha_uns = 0.6) +
  facet_wrap(~Panel, nrow = 1) + coord_sf(crs = 4326) +
  scale_x_continuous(breaks = c(140.307, 140.308)) + scale_y_continuous(breaks = c(36.5135, 36.5140, 36.5145, 36.5150)) +
  labs(x = "Longitude", y = "Latitude") + theme_minimal(base_size = 12) +
  theme(strip.text = element_text(face = "bold", size = 13), panel.border = element_rect(color = "grey70", fill = NA, linewidth = 0.5),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 12), panel.grid.minor = element_blank())
ggsave("Fig3_SpatialTrajectory_local.png", p3, width = 15, height = 5.6, dpi = 300, bg = "white")
ggsave("Fig3_SpatialTrajectory_local.pdf", p3, width = 15, height = 5.6, device = pdf_dev)
message("local figure saved")

# ---- Global (as Section B of 08) -----------------------------------------------
master_f3 <- readRDS("master_data_GlobalFungi.rds"); comm_pa_f3 <- readRDS("comm_pa_GlobalFungi.rds")
N_F3 <- nrow(master_f3)
set.seed(42)
prob_w <- ifelse(master_f3$latitude > 20, 1.0, 0.05)
init_f3 <- sample(seq_len(N_F3), 1000, prob = prob_w); rnd_f3 <- sample(setdiff(seq_len(N_F3), init_f3))
traj_f3 <- list(); prev_f3 <- integer(0)
rec_f3 <- function(S, b) { traj_f3[[b + 1L]] <<- list(n = length(S), sampled = S, new = setdiff(S, prev_f3)); prev_f3 <<- S }
invisible(run_campaign("BAS", master_f3, comm_pa_f3, init_f3, rnd_f3, batch = 100, n_batches = 20, engine = "qrf", w = c(0.2, 0.6, 0.2), n_trees = 200, record = rec_f3))
snapsG <- seq(1000, 3000, 100); idxG <- which(snapsG %in% c(1000, 1500, 2000, 3000))
dfG <- panel_df(master_f3, traj_f3[idxG], paste0("n = ", format(snapsG[idxG], big.mark = ","))) %>% mutate(px = longitude, py = latitude)
world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
p5 <- ggplot() +
  geom_sf(data = world, fill = "grey92", color = "grey65", linewidth = 0.15, inherit.aes = FALSE) +
  points_layers(dfG, sizes = c(2.6, 1.6, 0.9), strokes = c(0.5, 0.25, 0.1), alpha_uns = 0.45) +
  facet_wrap(~Panel, nrow = 2) + coord_sf(xlim = c(-180, 180), ylim = c(-60, 85), expand = FALSE) +
  labs(x = NULL, y = NULL) + theme_minimal(base_size = 11) +
  theme(strip.text = element_text(face = "bold", size = 12), panel.border = element_rect(color = "grey70", fill = NA, linewidth = 0.5),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = 12),
        axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
ggsave("Fig5_SpatialTrajectory_global.png", p5, width = 14, height = 6.6, dpi = 300, bg = "white")
ggsave("Fig5_SpatialTrajectory_global.pdf", p5, width = 14, height = 6.6, device = pdf_dev)
message("global figure saved")
