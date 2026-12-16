# Step 09: the concept figure, main Fig 1 (decided 16 Dec).
#
# PLAN.md: Figure map (main Fig 1 added 16 Dec, step 17; not in the original figure map).
# Reads:  data/derived/03b_strength_y3/strength_df.rds (residents, strength from year 3);
#         data/derived/07a_colonizers/strength_df_y3.rds (colonizers, warmed cover from year 3);
#         data/derived/prep/sites.rds, experiments.rds, experiment_climate.rds;
#         data/derived/prep/phylopic_meta.csv, phylopic_silhouettes.csv (prep/phylopic_silhouettes.R)
# Writes: figures/main/fig1.png; reports/09_concept_figure.md
# Checks: 1,004 resident effects in 42 experiments and 379 colonizer effects (steps 03b, 07a);
#         15 experiments sharing a destination climate, 33 distinct climates (as step 10);
#         at DE Grainau Achillea millefolium a resident winner, Lotus corniculatus a resident
#         loser, Plantago lanceolata arriving and Cynosurus cristatus in the colonizer pool but
#         never arriving; no two labels overlap, no label or its line on a disc; no connector
#         line crosses a label, a disc or the new disc's text.
#
# Left: the 42 experiments in climate space, discs and names coloured by warming, each name with
# its origin -> destination elevation (the positions of step 10's map). Right: one experiment
# (DE Grainau) opened up into a resident and a novel winner and loser, the three questions on
# consistency and properties, and question 4, the prediction of a new gradient, joined to an
# illustrative point inside the cloud of experiments. Labels sit next to their disc where there
# is room; a search over candidate places avoids overlaps, crossing lines and lines through discs.

suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
source("R/md_table.R")
warns <- character()
globalCallingHandlers(warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
dir.create("figures/main", recursive = TRUE, showWarnings = FALSE)

# ---- Inputs and the four example species ---------------------------------------------
res <- readRDS("data/derived/03b_strength_y3/strength_df.rds")
stopifnot(nrow(res) == 1004, n_distinct(res$experiment_id) == 42) # step 03b
col <- readRDS("data/derived/07a_colonizers/strength_df_y3.rds")
stopifnot(nrow(col) == 379) # step 07a, pool-size rule
grainau <- "DE_Grainau::HIGH::LOW"
ex <- bind_rows(transmute(filter(res, experiment_id == grainau), species, pool = "resident", strength, strength_se),
                transmute(filter(col, experiment_id == grainau), species, pool = "colonizer", strength, strength_se))
role_of <- function(s, p) { v <- ex$strength[ex$species == s & ex$pool == p]; stopifnot(length(v) == 1); v }
stopifnot(role_of("Achillea millefolium", "resident") > 0, role_of("Lotus corniculatus", "resident") < 0,  # resident winner, loser
          role_of("Plantago lanceolata", "colonizer") > 1e-12, role_of("Cynosurus cristatus", "colonizer") <= 1e-12) # arrives, never arrives
sites <- readRDS("data/derived/prep/sites.rds") |> select(region, site_id, elevation, country)
experiments <- readRDS("data/derived/prep/experiments.rds") |> filter(experiment_id %in% res$experiment_id) |>
  left_join(rename(sites, origin_site = site_id, origin_elevation = elevation), by = c("region", "origin_site")) |>
  left_join(select(rename(sites, destination_site = site_id, destination_elevation = elevation), -country), by = c("region", "destination_site")) |>
  left_join(readRDS("data/derived/prep/experiment_climate.rds"), by = "experiment_id")
stopifnot(nrow(experiments) == 42, !anyNA(experiments$destination_P_JJA))

# ---- Positions, as step 10's map ------------------------------------------------------
pies <- select(experiments, experiment_id, origin_elevation, destination_elevation, destination_T_JJA, destination_P_JJA, diff_T_JJA)
k <- diff(range(pies$destination_T_JJA)) / diff(range(log(pies$destination_P_JJA))) * 1.1 # equal units: log precipitation on the temperature range
r <- 0.21
pies <- mutate(pies, x0 = destination_T_JJA, y0 = log(destination_P_JJA) * k) |>
  mutate(n_shared = n(), i = row_number(), .by = c(x0, y0)) |>
  mutate(d = ifelse(n_shared > 1, pmax(1.7 * r, 1.1 * r / sin(pi / n_shared)), 0),
         angle = pi / 2 + 2 * pi * (i - 1) / n_shared, x = x0 + d * cos(angle), y = y0 + d * sin(angle))
stopifnot(sum(pies$n_shared > 1) == 15, n_distinct(paste(pies$x0, pies$y0)) == 33) # 5 pairs and one five sharing a destination
for (it in 1:500) for (i in seq_len(nrow(pies) - 1)) for (j in (i + 1):nrow(pies)) {
  dx <- pies$x[j] - pies$x[i]; dy <- pies$y[j] - pies$y[i]; d <- sqrt(dx^2 + dy^2)
  if (d < 2.1 * r) { m <- (2.1 * r - d) / 2; pies$x[i] <- pies$x[i] - m * dx / d; pies$y[i] <- pies$y[i] - m * dy / d
                     pies$x[j] <- pies$x[j] + m * dx / d; pies$y[j] <- pies$y[j] + m * dy / d }
}
pies <- mutate(pies, moved = sqrt((x - x0)^2 + (y - y0)^2) > 0.01) |>
  left_join(distinct(res, experiment_id, gradient_id), by = "experiment_id") |>
  mutate(label = paste0(sub("_", " ", gradient_id), "\n", round(origin_elevation), " → ", round(destination_elevation))) # metres, said in the caption
stopifnot(n_distinct(pies$label) == 42) # a name and its elevations tell every experiment apart, no letters needed

# ---- The map without labels; fixed limits, so the labels cannot change the scale -------
MW <- 45; fs <- MW / 30 # the map is 45 in square; text and lines scale with it (30 in = the reviewed draft)
warm_cols <- c(low = "#C99A1C", high = "#7B0D1E") # as step 10's warming scale
p_breaks <- c(150, 200, 300, 400, 600, 800, 1000)
r_disc <- 0.155; txt_size <- 8 * fs; lh <- 0.85 # larger names (decided 16 Dec); at 8.5 and 9 labels collide
xlim <- range(pies$x) + c(-1.0, 1.75); ylim <- range(pies$y) + c(-0.75, 0.75) # room on the right for the right-hand labels
base <- ggplot(pies) +
  geom_segment(data = filter(pies, moved), aes(x0, y0, xend = x, yend = y), colour = "grey25", linewidth = 0.9 * fs) +
  geom_point(data = distinct(filter(pies, moved), x0, y0), aes(x0, y0), size = 4 * fs) + # the true climate of a moved disc
  ggforce::geom_circle(aes(x0 = x, y0 = y, r = r_disc, fill = diff_T_JJA), colour = "grey30", linewidth = 0.4 * fs) +
  scale_fill_gradient(low = warm_cols[["low"]], high = warm_cols[["high"]], limits = range(pies$diff_T_JJA), name = "Warming (°C, JJA)",
                      guide = guide_colourbar(barwidth = unit(28 * fs, "cm"), barheight = unit(2.4 * fs, "cm"), title.position = "top")) + # a large key (decided 16 Dec)
  scale_colour_gradient(low = warm_cols[["low"]], high = warm_cols[["high"]], limits = range(pies$diff_T_JJA), guide = "none") +
  scale_x_continuous(breaks = c(9, 12, 15, 18)) + scale_y_continuous(breaks = log(p_breaks) * k, labels = p_breaks) +
  coord_equal(xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(x = "Destination June–August mean temperature (°C)", y = "Destination June–August\nprecipitation (mm, log scale)") +
  theme_classic(base_size = 30 * fs) +
  theme(axis.title = element_text(face = "bold", size = 54 * fs), axis.text = element_text(size = 38 * fs), # larger titles and key (decided 16 Dec)
        legend.position = "bottom", legend.title = element_text(face = "bold", size = 54 * fs, hjust = 0.5), legend.text = element_text(size = 44 * fs), # title centred over the bar
        panel.grid.major = element_line(colour = "grey90"), plot.background = element_rect(fill = "white", colour = NA))
# label sizes in data units, measured on the device the map is drawn on
f <- tempfile(fileext = ".png"); ragg::agg_png(f, width = MW, height = MW, units = "in", res = 100)
grid::grid.newpage(); grid::grid.draw(ggplotGrob(base)); grid::grid.force()
grid::seekViewport(grep("^panel", grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name, value = TRUE)[1])
mm_per_unit <- grid::convertWidth(grid::unit(1, "npc"), "mm", valueOnly = TRUE) / diff(xlim)
mm_per_unit_y <- grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE) / diff(ylim)
gp <- grid::gpar(fontsize = txt_size * .pt, fontface = "bold", lineheight = lh)
lab_w <- sapply(pies$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "mm", valueOnly = TRUE))
lab_h <- sapply(pies$label, function(s) grid::convertHeight(grid::grobHeight(grid::textGrob(s, gp = gp)), "mm", valueOnly = TRUE))
invisible(dev.off()); unlink(f)
stopifnot(abs(mm_per_unit - mm_per_unit_y) / mm_per_unit < 0.02) # equal units on both axes
halo <- 1.2 * fs # mm of white halo and breathing room around each label
pies$w <- (lab_w + 2 * halo) / mm_per_unit; pies$h <- (lab_h + 2 * halo) / mm_per_unit

# ---- Label places: next to the disc first, farther out only where needed ----------------
gap <- 0.07 # room for a short line from every disc to its label, so each name is tied to its disc
dirs <- tibble::tribble(~dir, ~ux, ~uy, ~pref,
  "above", 0, 1, 0, "below", 0, -1, 0.5, "right", 1, 0, 1, "left", -1, 0, 1,
  "upper right", 1, 1, 1.5, "upper left", -1, 1, 1.5, "lower right", 1, -1, 1.5, "lower left", -1, -1, 1.5)
rings <- c(0, 0.18, 0.4, 0.7) # extra distance beyond touching
cands <- lapply(seq_len(nrow(pies)), function(i) {
  p <- pies[i, ]
  bind_rows(lapply(seq_along(rings), function(kk) mutate(dirs, ring = kk,
    cx = p$x + ux * ifelse(ux == 0, 0, r_disc * ifelse(uy == 0, 1, 0.72) + gap + rings[kk] + p$w / 2),
    cy = p$y + uy * ifelse(uy == 0, 0, r_disc * ifelse(ux == 0, 1, 0.72) + gap + rings[kk] + p$h / 2),
    out = ifelse(p$n_shared > 1, 2 * (1 - (ux * cos(p$angle) + uy * sin(p$angle)) / sqrt(ux^2 + uy^2)), 0), # fanned discs: label away from the shared climate
    cost = 10 * (ring - 1) + pref + out)))
})
# sides chosen in review (decided 16 Dec); DE Grainau's label goes left so its right side stays free for the lines
fixed <- c("DE TransAlps\n1850 → 300" = "right", "CH Lavey\n2200 → 1400" = "below", "CH Calanda\n2000 → 1400" = "right",
           "CH Lavey\n2200 → 1750" = "above", "NO Gudmedalen\n1213 → 769" = "above", "CN Damxung\n4800 → 4313" = "right",
           "DE Grainau\n1714 → 773" = "left")
side <- list(right = c("right", "upper right", "lower right"), above = c("above", "upper left", "upper right"),
             below = c("below", "lower left", "lower right"), left = c("left", "upper left", "lower left"))
stopifnot(all(names(fixed) %in% pies$label))
for (i in which(pies$label %in% names(fixed))) cands[[i]] <- filter(cands[[i]], dir %in% side[[fixed[[pies$label[i]]]]])
A <- bind_rows(lapply(seq_len(nrow(pies)), function(i) mutate(cands[[i]], lab = i, x = pies$x[i], y = pies$y[i], w = pies$w[i], h = pies$h[i]))) |>
  mutate(id = row_number(), tx = pmin(pmax(x, cx - w / 2), cx + w / 2), ty = pmin(pmax(y, cy - h / 2), cy + h / 2), # the label's line ends at its box
         len = sqrt((tx - x)^2 + (ty - y)^2), sx = x + (tx - x) / len * r_disc, sy = y + (ty - y) / len * r_disc)
circles <- bind_rows(transmute(pies, cx = x, cy = y, cr = r_disc + 0.02, lab = row_number()),
                     transmute(distinct(filter(pies, moved), x0, y0), cx = x0, cy = y0, cr = 0.06, lab = 0L))
seg_point_d <- function(sx, sy, ex, ey, px, py) {
  dx <- ex - sx; dy <- ey - sy; t <- pmin(pmax(((px - sx) * dx + (py - sy) * dy) / pmax(dx^2 + dy^2, 1e-12), 0), 1)
  sqrt((sx + t * dx - px)^2 + (sy + t * dy - py)^2)
}
seg_rect <- function(sx, sy, ex, ey, xmin, xmax, ymin, ymax) { # slab test: does a segment enter a rectangle
  dx <- ex - sx; dy <- ey - sy; big <- 1e9
  tx1 <- ifelse(abs(dx) < 1e-12, ifelse(sx >= xmin & sx <= xmax, -big, big), (xmin - sx) / dx)
  tx2 <- ifelse(abs(dx) < 1e-12, big, (xmax - sx) / dx)
  ty1 <- ifelse(abs(dy) < 1e-12, ifelse(sy >= ymin & sy <= ymax, -big, big), (ymin - sy) / dy)
  ty2 <- ifelse(abs(dy) < 1e-12, big, (ymax - sy) / dy)
  pmax(0, pmin(tx1, tx2), pmin(ty1, ty2)) <= pmin(1, pmax(tx1, tx2), pmax(ty1, ty2))
}
orient <- function(ax, ay, bx, by, cx, cy) (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
seg_cross <- function(a1x, a1y, a2x, a2y, b1x, b1y, b2x, b2y)
  orient(a1x, a1y, a2x, a2y, b1x, b1y) * orient(a1x, a1y, a2x, a2y, b2x, b2y) < 0 &
  orient(b1x, b1y, b2x, b2y, a1x, a1y) * orient(b1x, b1y, b2x, b2y, a2x, a2y) < 0
# a place on its own: preference, off the panel, its box on a disc or dot, its line through another disc or dot
U <- A$cost + 1e6 * ((A$cx - A$w / 2 < xlim[1]) | (A$cx + A$w / 2 > xlim[2]) | (A$cy - A$h / 2 < ylim[1]) | (A$cy + A$h / 2 > ylim[2]))
for (kc in seq_len(nrow(circles))) {
  ddx <- pmax(abs(circles$cx[kc] - A$cx) - A$w / 2, 0); ddy <- pmax(abs(circles$cy[kc] - A$cy) - A$h / 2, 0)
  U <- U + 1e4 * pmax(circles$cr[kc] - sqrt(ddx^2 + ddy^2), 0) +
    300 * (circles$lab[kc] != A$lab & seg_point_d(A$sx, A$sy, A$tx, A$ty, circles$cx[kc], circles$cy[kc]) < circles$cr[kc])
}
# two places together: overlapping boxes, crossing lines, a line through the other label
P <- matrix(0, nrow(A), nrow(A)); sh <- 0.01 # a line only touching a box edge does not count
for (a in seq_len(nrow(A))) {
  b <- which(A$lab != A$lab[a])
  ox <- pmax(0, pmin(A$cx[a] + A$w[a] / 2, A$cx[b] + A$w[b] / 2) - pmax(A$cx[a] - A$w[a] / 2, A$cx[b] - A$w[b] / 2))
  oy <- pmax(0, pmin(A$cy[a] + A$h[a] / 2, A$cy[b] + A$h[b] / 2) - pmax(A$cy[a] - A$h[a] / 2, A$cy[b] - A$h[b] / 2))
  through <- seg_rect(A$sx[a], A$sy[a], A$tx[a], A$ty[a], A$cx[b] - A$w[b] / 2 + sh, A$cx[b] + A$w[b] / 2 - sh, A$cy[b] - A$h[b] / 2 + sh, A$cy[b] + A$h[b] / 2 - sh) |
             seg_rect(A$sx[b], A$sy[b], A$tx[b], A$ty[b], A$cx[a] - A$w[a] / 2 + sh, A$cx[a] + A$w[a] / 2 - sh, A$cy[a] - A$h[a] / 2 + sh, A$cy[a] + A$h[a] / 2 - sh)
  P[a, b] <- 1e4 * ox * oy + 300 * seg_cross(A$sx[a], A$sy[a], A$tx[a], A$ty[a], A$sx[b], A$sy[b], A$tx[b], A$ty[b]) + 300 * through
}
P <- (P + t(P)) / 2
# greedy starts in 40 random orders, each followed by single moves until none helps; the best is kept
ids <- split(A$id, A$lab); n <- nrow(pies)
improve <- function(pk) repeat {
  changed <- FALSE
  for (i in sample(n)) {
    s <- U[ids[[i]]] + rowSums(P[ids[[i]], pk[-i], drop = FALSE])
    if (ids[[i]][which.min(s)] != pk[i] && min(s) < U[pk[i]] + sum(P[pk[i], pk[-i]]) - 1e-9) { pk[i] <- ids[[i]][which.min(s)]; changed <- TRUE }
  }
  if (!changed) return(pk)
}
set.seed(1); best_pk <- NULL; best_cost <- Inf
for (restart in 1:40) {
  pk <- rep(NA_integer_, n)
  for (i in sample(n)) { placed <- pk[!is.na(pk)]; pk[i] <- ids[[i]][which.min(U[ids[[i]]] + if (length(placed)) rowSums(P[ids[[i]], placed, drop = FALSE]) else 0)] }
  pk <- improve(pk); cst <- sum(U[pk]) + sum(P[pk, pk]) / 2
  if (cst < best_cost) { best_cost <- cst; best_pk <- pk }
}
chosen <- bind_cols(pies, A[best_pk, c("dir", "ring", "cx", "cy", "tx", "ty", "sx", "sy")])
n_conflict <- sum(P[best_pk, best_pk] > 0) / 2; n_on_disc <- sum(U[best_pk] - A$cost[best_pk] > 0)
stopifnot(n_conflict == 0, n_on_disc == 0) # no two labels overlap or cross, no label or line on a disc

# ---- The new gradient to be predicted: inside the cloud of experiments --------------------
grain <- filter(chosen, experiment_id == grainau)
pred <- tibble::tibble(x = 17.45, y = log(280) * k, r = 0.3) # illustrative, inside the cloud so it does not read as extrapolation
pred_fill <- scales::seq_gradient_pal(warm_cols[["low"]], warm_cols[["high"]])((7 - min(pies$diff_T_JJA)) / diff(range(pies$diff_T_JJA))) # 7 °C of warming
pred_txt <- 14 * fs; pred_lab_x <- pred$x - pred$r - 0.1 # left of the disc: the connector lines leave to the right
txt_w <- 2.15 * 1.4; txt_h <- 0.27 * 1.4 # "to be predicted" in data units at size 14 (measured on the figure)
clear <- function(bx, by, w, h) {
  dx <- pmax(abs(chosen$x - bx) - w / 2, 0); dy <- pmax(abs(chosen$y - by) - h / 2, 0)
  ox <- pmax(0, pmin(bx + w / 2, chosen$cx + chosen$w / 2) - pmax(bx - w / 2, chosen$cx - chosen$w / 2))
  oy <- pmax(0, pmin(by + h / 2, chosen$cy + chosen$h / 2) - pmax(by - h / 2, chosen$cy - chosen$h / 2))
  all(sqrt(dx^2 + dy^2) > r_disc + 0.03) && all(ox * oy == 0)
}
stopifnot(clear(pred$x, pred$y, 2 * pred$r + 0.06, 2 * pred$r + 0.06), clear(pred_lab_x - txt_w / 2, pred$y, txt_w, txt_h))
map <- base +
  geom_segment(data = chosen, aes(sx, sy, xend = tx, yend = ty), colour = "grey45", linewidth = 0.6 * fs) +
  ggrepel::geom_text_repel(data = chosen, aes(cx, cy, label = label, colour = diff_T_JJA), size = txt_size, fontface = "bold", lineheight = lh,
                           bg.colour = "white", bg.r = 0.15, force = 0, force_pull = 0, max.iter = 0, max.time = 0, # placed above, not repelled
                           segment.colour = NA, box.padding = 0, point.padding = 0, max.overlaps = Inf, seed = 1) +
  ggforce::geom_circle(data = grain, aes(x0 = x, y0 = y, r = r_disc + 0.06), colour = "black", linewidth = 1.6 * fs, fill = NA, inherit.aes = FALSE) +
  ggforce::geom_circle(data = pred, aes(x0 = x, y0 = y, r = r), colour = "grey10", fill = pred_fill, linewidth = 1.2 * fs, linetype = "22", inherit.aes = FALSE) +
  annotate("text", x = pred$x, y = pred$y, label = "?", size = 18 * fs, fontface = "bold", colour = "white") +
  annotate("text", x = pred_lab_x, y = pred$y, label = "to be predicted", hjust = 1, size = pred_txt, fontface = "bold")

# ---- Where the map panel lands, so the boxes go where their lines run free ----------------
MH <- MW; RW <- 30 # the right-hand side, in inches
f <- tempfile(fileext = ".png"); ragg::agg_png(f, width = MW + RW, height = MH, units = "in", res = 30)
grid::grid.newpage(); grid::pushViewport(grid::viewport(x = 0, y = 0, width = grid::unit(MW, "in"), height = grid::unit(MH, "in"), just = c(0, 0), name = "mapvp"))
grid::grid.draw(ggplotGrob(map)); grid::upViewport(); grid::grid.force()
grid::seekViewport("mapvp"); grid::downViewport(grep("^panel", grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name, value = TRUE)[1])
corner <- grid::deviceLoc(grid::unit(c(0, 1), "npc"), grid::unit(c(0, 1), "npc")); grid::upViewport(0)
px <- as.numeric(grid::convertX(corner$x, "in")); py <- as.numeric(grid::convertY(corner$y, "in"))
invisible(dev.off()); unlink(f)
to_in <- function(x, y) cbind(px[1] + (x - xlim[1]) / diff(xlim) * diff(px), py[1] + (y - ylim[1]) / diff(ylim) * diff(py))
to_data <- function(X, Y) cbind(xlim[1] + (X - px[1]) / diff(px) * diff(xlim), ylim[1] + (Y - py[1]) / diff(py) * diff(ylim))
connect <- function(cx, cy, rr, tx, ty) { c0 <- to_in(cx, cy); d <- c(tx, ty) - c0; c(c0 + d / sqrt(sum(d^2)) * rr * diff(px) / diff(xlim), tx, ty) }
crosses <- function(sg, own) { # the part inside the map: through a label, another disc, the new disc or its text
  a <- to_data(sg[1], sg[2]); b <- to_data(sg[3], sg[4]); b <- a + min(1, (xlim[2] - a[1]) / (b[1] - a[1])) * (b - a)
  any(mapply(function(cx, cy, w, h) seg_rect(a[1], a[2], b[1], b[2], cx - w / 2, cx + w / 2, cy - h / 2, cy + h / 2), chosen$cx, chosen$cy, chosen$w, chosen$h)) ||
    any(seg_point_d(a[1], a[2], b[1], b[2], chosen$x, chosen$y) < r_disc + 0.02 & chosen$experiment_id != own) ||
    (own != "pred" && seg_point_d(a[1], a[2], b[1], b[2], pred$x, pred$y) < pred$r + 0.03) ||
    seg_rect(a[1], a[2], b[1], b[2], pred_lab_x - txt_w, pred_lab_x, pred$y - txt_h / 2, pred$y + txt_h / 2)
}
gx <- MW + 1.2 # left edge of both boxes
g_line <- function(y) connect(grain$x, grain$y, r_disc + 0.06, gx, y)
p_line <- function(y) connect(pred$x, pred$y, pred$r, gx, y)
lowest_free <- function(line, own, from, to) { # the lowest corner reachable from `from` downwards without a crossing
  ys <- seq(from, to, by = -0.05); ok <- vapply(ys, function(y) !crosses(line(y), own), TRUE)
  if (!ok[1]) return(NA); if (all(ok)) min(ys) else ys[which.min(ok) - 1]
}
box_sp <- c(x0 = 1.2, x1 = 16.0, y1 = MH - 0.15)
stopifnot(!crosses(g_line(box_sp[["y1"]]), grainau))
box_sp[["y0"]] <- lowest_free(g_line, grainau, MH - 12, 1) # the experiment block reaches as low as the Grainau line allows
pr_top <- box_sp[["y0"]] - 0.8
box_pr <- c(x0 = 1.2, x1 = RW - 1.0, y1 = pr_top, y0 = lowest_free(p_line, "pred", pr_top - 6.0, 0.6))
stopifnot(!is.na(box_sp[["y0"]]), !crosses(p_line(pr_top), "pred"), !is.na(box_pr[["y0"]]))
box_pr[["y0"]] <- max(box_pr[["y0"]], box_pr[["y1"]] - 6.8) # no taller than its text needs

# ---- The right-hand side, in inches ----------------------------------------------------
green <- "#1B9E77"; orange <- "#D95F2B"; ink <- "grey15" # winner and loser colours of Figs 3 and 5
pt <- function(p) 1.2 * p / .pt; in_of <- function(p) 1.2 * p / 72 # text sizes in points (1.2: the 36 in reviewed version)
sp <- tibble::tribble(~row, ~role, ~species, ~colour, ~x, ~word,
  "Resident", "Winner", "Achillea millefolium", green, 5.0, "higher relative cover",
  "Resident", "Loser", "Lotus corniculatus", orange, 12.2, "lower relative cover",
  "Novel", "Winner", "Plantago lanceolata", green, 5.0, "colonizes",
  "Novel", "Loser", "Cynosurus cristatus", orange, 12.2, "does not colonize")
shared <- c(Resident = "in warmed communities than in origin controls", Novel = "the warmed communities") # said once per row
notes <- c(Resident = "(species of the origin controls)", Novel = "(species of the destination controls only)")
meta <- read.csv("data/derived/prep/phylopic_meta.csv"); runs <- read.csv("data/derived/prep/phylopic_silhouettes.csv")
stopifnot(setequal(meta$species, sp$species), all(meta$licence %in% c("CC0 1.0", "Public Domain Mark 1.0")))
silhouette <- function(s, colour) { # the stored pixel runs back into a raster in the species' colour
  m <- meta[meta$species == s, ]; rr <- runs[runs$species == s, ]
  img <- matrix("transparent", m$height_px, m$width_px)
  for (q in seq_len(nrow(rr))) img[rr$row[q], rr$first[q]:rr$last[q]] <- colour
  as.raster(img)
}
word_pt <- 40; gap_ws <- 0.3 # the differing words and the shared line, one size, with room between them
fixed_h <- in_of(56) + 0.1 + in_of(30) + 0.2 + 0.15 + in_of(34) + 0.12 + in_of(46) + 0.12 + in_of(word_pt) + gap_ws + in_of(word_pt) + 0.3
row_h <- (box_sp[["y1"]] - box_sp[["y0"]] - 0.4) / 2
sil_h <- row_h - fixed_h # what is left goes to the silhouettes
row_top <- c(Resident = box_sp[["y1"]] - 0.25, Novel = box_sp[["y1"]] - 0.25 - row_h)
lay <- lapply(row_top, function(t) {
  head <- t - in_of(56) / 2; note <- head - in_of(56) / 2 - 0.1 - in_of(30) / 2
  sil <- note - in_of(30) / 2 - 0.2 - sil_h / 2; name <- sil - sil_h / 2 - 0.15 - in_of(34) / 2
  role <- name - in_of(34) / 2 - 0.12 - in_of(46) / 2; word <- role - in_of(46) / 2 - 0.12 - in_of(word_pt) / 2
  c(head = head, note = note, sil = sil, name = name, role = role, word = word, shared = word - in_of(word_pt) - gap_ws)
})
L <- function(what) vapply(sp$row, function(rw) lay[[rw]][[what]], 0)
sp <- left_join(sp, meta, by = "species") |>
  mutate(y = L("sil"), h = pmin(sil_h, 6.0 * height_px / width_px), w = h * width_px / height_px) # each fills its slot by its longer side
brace <- function(x, y0, y1, w) { # a curly brace opening to the left, its tip pointing right
  q <- w / 2; ym <- (y0 + y1) / 2; a <- seq(pi / 2, 0, length.out = 30); b <- seq(pi, 3 * pi / 2, length.out = 30)
  up <- rbind(cbind(x + q * cos(a), y1 - q + q * sin(a)), cbind(x + 2 * q + q * cos(b), ym + q + q * sin(b)))
  lo <- up; lo[, 2] <- 2 * ym - lo[, 2]
  data.frame(x = c(up[, 1], rev(lo[, 1])), y = c(up[, 2], rev(lo[, 2])))
}
questions <- paste("1.  Are winners and losers", "     consistent over time?", "", "2.  Are they consistent", "     within and across", "     experiments?", "",
                   "3.  Do they differ in", "     their properties?", sep = "\n")
q4_lines <- strwrap(paste("Given the background climate, the warming and the species' properties (functional group, functional traits,",
                          "phylogeny, climatic niche), can we predict the winners and losers of a new gradient?"), width = 58) # one sentence, wrapped evenly
q4 <- paste0(c("4.  ", rep("     ", length(q4_lines) - 1)), q4_lines, collapse = "\n")
right <- ggplot() + coord_fixed(xlim = c(0, RW), ylim = c(0, MH), expand = FALSE) + theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0), plot.background = element_rect(fill = "white", colour = NA)) +
  annotate("rect", xmin = box_sp[["x0"]], xmax = box_sp[["x1"]], ymin = box_sp[["y0"]], ymax = box_sp[["y1"]], fill = "grey98", colour = "grey35", linewidth = 1) +
  annotate("text", x = 1.8, y = c(lay$Resident[["head"]], lay$Novel[["head"]]), label = names(row_top), hjust = 0, size = pt(56), fontface = "bold", colour = ink) +
  annotate("text", x = 1.8, y = c(lay$Resident[["note"]], lay$Novel[["note"]]), label = notes, hjust = 0, size = pt(30), colour = "grey35") +
  lapply(seq_len(nrow(sp)), function(i) annotation_raster(silhouette(sp$species[i], sp$colour[i]), xmin = sp$x[i] - sp$w[i] / 2, xmax = sp$x[i] + sp$w[i] / 2,
                                                          ymin = sp$y[i] - sp$h[i] / 2, ymax = sp$y[i] + sp$h[i] / 2, interpolate = TRUE)) +
  annotate("text", x = sp$x, y = L("name"), label = sp$species, size = pt(34), fontface = "italic", colour = sp$colour) +
  annotate("text", x = sp$x, y = L("role"), label = sp$role, size = pt(46), fontface = "bold", colour = sp$colour) +
  annotate("text", x = sp$x, y = L("word"), label = sp$word, size = pt(word_pt), colour = sp$colour) +
  annotate("text", x = mean(sp$x[1:2]), y = c(lay$Resident[["shared"]], lay$Novel[["shared"]]), label = shared, size = pt(word_pt), colour = "grey30") +
  geom_path(data = brace(box_sp[["x1"]] + 0.6, box_sp[["y0"]] + 0.3, box_sp[["y1"]] - 0.3, 1.3), aes(x, y), linewidth = 1.3, colour = "grey30") +
  annotate("text", x = box_sp[["x1"]] + 2.5, y = mean(box_sp[c("y0", "y1")]), label = questions, hjust = 0, size = pt(52), fontface = "bold", lineheight = 1.05, colour = ink) +
  annotate("rect", xmin = box_pr[["x0"]], xmax = box_pr[["x1"]], ymin = box_pr[["y0"]], ymax = box_pr[["y1"]], fill = NA, colour = "grey30", linewidth = 1.2, linetype = "22") +
  annotate("text", x = 1.9, y = mean(box_pr[c("y0", "y1")]), label = q4, hjust = 0, size = pt(52), fontface = "bold", lineheight = 1.1, colour = ink) # the PhyloPic credit is in the caption

# ---- Compose, then draw the connectors over both parts -----------------------------------
ragg::agg_png("figures/main/fig1.png", width = MW + RW, height = MH, units = "in", res = 100)
grid::grid.newpage()
grid::pushViewport(grid::viewport(x = 0, y = 0, width = grid::unit(MW, "in"), height = grid::unit(MH, "in"), just = c(0, 0)))
grid::grid.draw(ggplotGrob(map)); grid::upViewport()
grid::pushViewport(grid::viewport(x = grid::unit(MW, "in"), y = 0, width = grid::unit(RW, "in"), height = grid::unit(MH, "in"), just = c(0, 0)))
grid::grid.draw(ggplotGrob(right)); grid::upViewport()
segs <- rbind(g_line(box_sp[["y1"]]), g_line(box_sp[["y0"]]), p_line(box_pr[["y1"]]), p_line(box_pr[["y0"]]))
grid::grid.segments(grid::unit(segs[, 1], "in"), grid::unit(segs[, 2], "in"), grid::unit(segs[, 3], "in"), grid::unit(segs[, 4], "in"), gp = grid::gpar(col = "grey35", lwd = 2.5 * fs))
invisible(dev.off())
n_cross <- sum(c(crosses(segs[1, ], grainau), crosses(segs[2, ], grainau), crosses(segs[3, ], "pred"), crosses(segs[4, ], "pred")))
stopifnot(n_cross == 0) # no connector crosses a label, a disc or the new disc's text

# ---- Report --------------------------------------------------------------------------
counts <- tibble::tibble(
  item = c("resident effects (03b)", "experiments", "colonizer effects (07a)", "experiments sharing a destination climate", "distinct destination climates",
           "labels next to their disc", "labels farther out, with a longer line", "label pairs overlapping or crossing", "labels or lines on a disc", "connector lines crossing something"),
  n = c(nrow(res), nrow(experiments), nrow(col), sum(pies$n_shared > 1), n_distinct(paste(pies$x0, pies$y0)),
        sum(chosen$ring == 1), sum(chosen$ring > 1), n_conflict, n_on_disc, n_cross))
examples <- sp |> transmute(row, role, species, `strength at DE Grainau (% points)` = vapply(seq_along(species), function(i)
  sprintf("%+.2f (SE %.2f)", 100 * role_of(species[i], if (row[i] == "Resident") "resident" else "colonizer"),
          100 * ex$strength_se[ex$species == species[i] & ex$pool == if (row[i] == "Resident") "resident" else "colonizer"]), ""),
  silhouette = paste0(contributor, ", ", licence))
report <- c("# Step 09: The concept figure (Fig 1)", "",
  paste0("Draws the concept figure, main Fig 1 (decided 16 Dec). Left: the ", nrow(experiments), " experiments in climate space at the positions of step 10's map, ",
         "discs and names coloured by warming, each name with its origin and destination elevation. Right: DE Grainau opened up into a resident winner and loser ",
         "(sign of the resident's strength from year 3, step 03b) and a novel winner and loser (a colonizer that arrives in the warmed turfs, and one in the ",
         "colonizer pool that never does, step 07a), the three questions on consistency and properties, and question 4, the prediction of a new gradient, joined ",
         "to an illustrative point inside the cloud of experiments. Labels are placed by a search over places next to and around each disc that avoids overlaps, ",
         "crossing lines and lines through discs; the connector boxes are placed as low as their lines allow without crossing anything."), "",
  "## Counts", "", md_table(counts), "",
  "## The four example species at DE Grainau", "", md_table(examples), "",
  "## Figure", "", "![Fig 1, concept figure](../figures/main/fig1.png)", "",
  "## Warnings captured", "", if (length(warns)) paste("-", unique(warns)) else "None.", "",
  "## Deviations from PLAN.md", "",
  "- Main Fig 1 is new (decided 16 Dec): PLAN.md's figure map has no concept figure. The Sankey, the residents' and the colonizers' classification become Figs 2 to 4; the map of modelled effects (old Fig 4) becomes appendix Fig S10a beside the count pies (Fig S10b), so the appendix keeps its order.",
  "- The silhouettes are PhyloPic images (all CC0), fetched once by `prep/phylopic_silhouettes.R` outside the project library (rphylopic is not in renv) and stored as pixel runs in `data/derived/prep/`; this step draws them with ggplot2 alone.",
  "- The point to be predicted (17.45 °C, 280 mm) is illustrative, not an experiment of the network.",
  "- The script is longer than 300 lines: the label search and the connector placement need their geometry in one place.")
writeLines(report, "reports/09_concept_figure.md")
cat("Step 09 written: Fig 1,", sum(chosen$ring == 1), "of", n, "labels next to their disc, silhouette slot", round(sil_h, 2), "in\n")
