# boole_fonctions.R — fonctions réutilisables pour le processus Booléen
#
# Dépendances : png, ggplot2, dplyr
#
# Fonctions exportées :
#   creer_grille(image_file, n_cellules)
#   simuler_boole(grille_data, lambda, mu_rayon, loi_rayon, graine)
#   tracer_boole(cells, fill_col, titre, pts_df, m, n)
#   generer_cas(image_file, lambda, mu_rayon, loi_rayon, graine,
#               n_cellules, out_avant, out_apres, dpi)
#   p_couv_th(lambda, mu_rayon, loi_rayon)
#   heatmap_couverture(grille_data, lambda, mu_rayon, loi_rayon, n_rep, graine)
#   tracer_heatmap(cells_freq, titre, m, n)

library(png)
library(ggplot2)
library(dplyr)

PAL <- c("Eau" = "#2E86C1", "Terre" = "#27AE60", "Couvert" = "#C0392B")

# Charge un PNG et construit la grille terre/eau à ~n_cellules résolution.
# Retourne une liste : cells, m, n, n_terre, n_eau.
creer_grille <- function(image_file, n_cellules = 100000L) {
  img_raw <- readPNG(image_file)
  stopifnot("Image couleur requise (≥ 3 canaux)" = length(dim(img_raw)) == 3L &&
                                                    dim(img_raw)[3L] >= 3L)
  H <- nrow(img_raw)
  W <- ncol(img_raw)

  n <- round(sqrt(n_cellules * W / H))
  m <- round(n_cellules / n)

  src_rows <- as.integer(round(seq(1, H, length.out = m)))
  src_cols <- as.integer(round(seq(1, W, length.out = n)))

  R_mat <- img_raw[src_rows, src_cols, 1L] * 255
  G_mat <- img_raw[src_rows, src_cols, 2L] * 255
  B_mat <- img_raw[src_rows, src_cols, 3L] * 255

  est_eau <- (B_mat - G_mat > 10) & (R_mat < 190)
  grille  <- matrix(ifelse(est_eau, 0L, 1L), nrow = m, ncol = n)

  cells       <- expand.grid(ligne = seq_len(m), col = seq_len(n))
  cells$cx    <- cells$col   - 0.5
  cells$cy    <- cells$ligne - 0.5
  cells$type  <- as.vector(grille)
  cells$orig  <- factor(ifelse(cells$type == 1L, "Terre", "Eau"),
                        levels = c("Eau", "Terre"))

  list(cells   = cells,
       m       = m,
       n       = n,
       n_terre = sum(cells$type == 1L),
       n_eau   = sum(cells$type == 0L))
}

# Simule le processus Booléen sur une grille existante (résultat de creer_grille).
# loi_rayon : "expo" | "constant" | "uniforme"
# Retourne une liste : cells (avec colonne $bool et $couvert), pts, stats.
simuler_boole <- function(grille_data, lambda, mu_rayon,
                          loi_rayon = "expo", graine = 42) {
  cells     <- grille_data$cells
  terre_idx <- which(cells$type == 1L)
  n_terre   <- length(terre_idx)

  set.seed(graine)
  n_pts <- rpois(1, lambda * n_terre)

  if (n_pts > 0L) {
    cellules_tirees <- terre_idx[sample(n_terre, n_pts, replace = TRUE)]
    r_vec <- switch(loi_rayon,
      "constant" = rep(mu_rayon, n_pts),
      "uniforme" = runif(n_pts, 0, 2 * mu_rayon),
      "expo"     = rexp(n_pts, rate = 1 / mu_rayon),
      stop("loi_rayon inconnu : ", loi_rayon)
    )
    pts <- data.frame(
      x = cells$cx[cellules_tirees] + runif(n_pts, -0.5, 0.5),
      y = cells$cy[cellules_tirees] + runif(n_pts, -0.5, 0.5),
      r = r_vec
    )
  } else {
    pts <- data.frame(x = numeric(0), y = numeric(0), r = numeric(0))
  }

  cells$couvert <- FALSE
  if (n_pts > 0L) {
    terre_cx      <- cells$cx[terre_idx]
    terre_cy      <- cells$cy[terre_idx]
    couvert_terre <- logical(n_terre)
    CHUNK <- 50L
    for (s in seq(1L, n_pts, by = CHUNK)) {
      idx <- s:min(s + CHUNK - 1L, n_pts)
      dx  <- outer(pts$x[idx], terre_cx, FUN = "-")
      dy  <- outer(pts$y[idx], terre_cy, FUN = "-")
      couvert_terre <- couvert_terre |
                       (colSums(dx^2 + dy^2 <= pts$r[idx]^2) > 0L)
    }
    cells$couvert[terre_idx] <- couvert_terre
  }

  cells$bool <- factor(
    case_when(
      cells$type == 0L ~ "Eau",
      cells$couvert    ~ "Couvert",
      TRUE             ~ "Terre"
    ),
    levels = c("Eau", "Terre", "Couvert")
  )

  n_couv <- sum(cells$couvert)
  list(
    cells = cells,
    pts   = pts,
    stats = list(
      n_pts    = n_pts,
      n_terre  = n_terre,
      n_couv   = n_couv,
      pct_couv = 100 * n_couv / n_terre
    )
  )
}

# Construit un ggplot de la grille.
# fill_col : "orig" (avant) ou "bool" (après simulation)
tracer_boole <- function(cells, fill_col, titre, pts_df = NULL, m, n) {
  p <- ggplot(cells, aes(x = cx, y = cy, fill = .data[[fill_col]])) +
    geom_tile(width = 1, height = 1, colour = NA) +
    scale_fill_manual(values = PAL, name = NULL, drop = FALSE) +
    scale_y_reverse(limits = c(m, 0), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, n), expand = c(0, 0)) +
    coord_equal() +
    labs(title = titre, x = NULL, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(axis.text      = element_blank(),
          axis.ticks     = element_blank(),
          panel.grid     = element_blank(),
          legend.position = "bottom",
          legend.text    = element_text(size = 11),
          plot.title     = element_text(hjust = 0.5, face = "bold", size = 13))

  if (!is.null(pts_df) && nrow(pts_df) > 0L)
    p <- p + geom_point(data = pts_df, aes(x = x, y = y), inherit.aes = FALSE,
                        shape = 3, size = 0.6, stroke = 0.5, colour = "white")
  p
}

# Pipeline complet : charge la carte, simule, sauvegarde les PNG.
# out_avant / out_apres : chemins de sortie (NULL = ne pas sauvegarder).
# Retourne (invisiblement) les stats de simulation.
generer_cas <- function(image_file, lambda, mu_rayon, loi_rayon = "expo",
                        graine = 42, n_cellules = 100000L,
                        out_avant = NULL, out_apres = NULL, dpi = 150) {
  gd  <- creer_grille(image_file, n_cellules)
  sim <- simuler_boole(gd, lambda, mu_rayon, loi_rayon, graine)

  m <- gd$m; n <- gd$n
  largeur_in <- max(6, n / 10)
  hauteur_in <- max(4, m / 10) + 0.8

  loi_label <- switch(loi_rayon,
    "constant" = "R constant",
    "uniforme" = "R ~ U[0,2μ]",
    "expo"     = "R ~ Exp(1/μ)"
  )

  if (!is.null(out_avant))
    ggsave(out_avant,
           tracer_boole(gd$cells, "orig",
                        sprintf("Région originale  (%d×%d)", m, n),
                        m = m, n = n),
           width = largeur_in, height = hauteur_in, dpi = dpi)

  if (!is.null(out_apres))
    ggsave(out_apres,
           tracer_boole(sim$cells, "bool",
                        sprintf("λ=%.3g  E[R]=%.3g  %s  →  %d pts  (%.1f %% couvert)",
                                lambda, mu_rayon, loi_label,
                                sim$stats$n_pts, sim$stats$pct_couv),
                        pts_df = sim$pts, m = m, n = n),
           width = largeur_in, height = hauteur_in, dpi = dpi)

  invisible(sim$stats)
}

# Probabilité de couverture théorique : p = 1 - exp(-λ π E[R²])
p_couv_th <- function(lambda, mu_rayon, loi_rayon) {
  er2 <- switch(loi_rayon,
    "constant" = mu_rayon^2,
    "uniforme" = 4 * mu_rayon^2 / 3,
    "expo"     = 2 * mu_rayon^2,
    stop("loi_rayon inconnu : ", loi_rayon)
  )
  1 - exp(-lambda * pi * er2)
}

# Estime P(cellule couverte) empiriquement par n_rep réplications indépendantes.
# Utiliser une grille basse résolution (~10 000 cellules) pour la performance.
heatmap_couverture <- function(grille_data, lambda, mu_rayon,
                               loi_rayon = "expo", n_rep = 1000L, graine = 42) {
  cells     <- grille_data$cells
  terre_idx <- which(cells$type == 1L)
  n_terre   <- length(terre_idx)
  terre_cx  <- cells$cx[terre_idx]
  terre_cy  <- cells$cy[terre_idx]
  couv_count <- integer(n_terre)

  set.seed(graine)
  CHUNK <- 100L
  for (i in seq_len(n_rep)) {
    n_pts <- rpois(1, lambda * n_terre)
    if (n_pts == 0L) next
    cellules_tirees <- terre_idx[sample(n_terre, n_pts, replace = TRUE)]
    r_vec <- switch(loi_rayon,
      "constant" = rep(mu_rayon, n_pts),
      "uniforme" = runif(n_pts, 0, 2 * mu_rayon),
      "expo"     = rexp(n_pts, rate = 1 / mu_rayon)
    )
    px <- cells$cx[cellules_tirees] + runif(n_pts, -0.5, 0.5)
    py <- cells$cy[cellules_tirees] + runif(n_pts, -0.5, 0.5)
    couvert <- logical(n_terre)
    for (s in seq(1L, n_pts, by = CHUNK)) {
      idx <- s:min(s + CHUNK - 1L, n_pts)
      dx  <- outer(px[idx], terre_cx, FUN = "-")
      dy  <- outer(py[idx], terre_cy, FUN = "-")
      couvert <- couvert | (colSums(dx^2 + dy^2 <= r_vec[idx]^2) > 0L)
    }
    couv_count <- couv_count + as.integer(couvert)
  }

  cells$freq_couv <- NA_real_
  cells$freq_couv[terre_idx] <- couv_count / n_rep
  cells
}

# Heatmap de la fréquence de couverture empirique.
# Les cellules d'eau restent bleues (NA → "#2E86C1").
tracer_heatmap <- function(cells_freq, titre, m, n) {
  ggplot(cells_freq, aes(x = cx, y = cy, fill = freq_couv)) +
    geom_tile(width = 1, height = 1, colour = NA) +
    scale_fill_gradient(low = "#27AE60", high = "#C0392B",
                        limits = c(0, 1), name = "P(couvert)",
                        na.value = "#2E86C1") +
    scale_y_reverse(limits = c(m, 0), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, n), expand = c(0, 0)) +
    coord_equal() +
    labs(title = titre, x = NULL, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(axis.text       = element_blank(),
          axis.ticks      = element_blank(),
          panel.grid      = element_blank(),
          legend.position = "bottom",
          legend.text     = element_text(size = 11),
          plot.title      = element_text(hjust = 0.5, face = "bold", size = 13))
}
