#Kadir Cihan Duran PLSC 508 Homework 3

pkgs <- c("sna", "ggplot2", "igraph", "plm", "sandwich", "ContagionTest", "rngtools")
missing <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(missing)) stop("Install first: install.packages(c(\"",
                          paste(missing, collapse = "\", \""), "\"))",
                          "  (ContagionTest: remotes::install_github(\"rebekahfyfe/ContagionTest\"))")
suppressPackageStartupMessages({
  library(sna)
  library(ggplot2)
  library(igraph)
  requireNamespace("numDeriv", quietly = TRUE)
})

data_dir <- "data"
out_dir  <- "results"
dir.create(out_dir, showWarnings = FALSE)
set.seed(19880106)

save_tab <- function(df, name, digits = 3) {
  num <- sapply(df, is.numeric); df[num] <- lapply(df[num], round, digits)
  cat("\n####", name, "\n"); print(df, row.names = FALSE)
  write.csv(df, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE)
  invisible(df)
}
save_fig <- function(p, name, w = 7, h = 4.5) ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200)
say <- function(...) cat("  ", sprintf(...), "\n")
theme_set(theme_minimal(base_size = 11))
rownorm <- function(A) { r <- rowSums(A); A <- A / r; A[r == 0, ] <- 0; A }
sym     <- function(A) { A <- pmax(A, t(A)); diag(A) <- 0; A }
fmt     <- function(x, d = 3) formatC(x, format = "f", digits = d)

load(file.path(data_dir, "socRegData.rda"))
cnt    <- dimnames(Y)[[1]]
months <- as.Date(dimnames(Y)[[3]])
yr     <- format(months, "%Y")
n <- length(cnt); TT <- length(months)

sent   <- apply(Y, c(1, 3), sum)
recv   <- apply(Y, c(2, 3), sum)
y_it   <- log1p(sent)
polity <- Z[, 1, "i_polity", ] - 11
gdp    <- Z[, 1, "i_gdpLog", ]
ally   <- W[, , "ally", ]
dist_km <- exp(W[, , "minDistLog", 1]) - 1

say("countries %d, months %d; mean y_it %.2f; share of country-months with no event %.2f",
    n, TT, mean(y_it), mean(sent == 0))
say("alliance ties (last month) %d; countries without an ally %d; mean allies %.1f; ties that change %d",
    sum(sym(ally[, , TT])) / 2, sum(rowSums(sym(ally[, , TT])) == 0), mean(rowSums(sym(ally[, , TT]))),
    sum(sym(ally[, , 1]) != sym(ally[, , TT])) / 2)
say("yearly mean of y_it ranges from %.2f to %.2f (no trend)", min(tapply(colMeans(y_it), yr, mean)),
    max(tapply(colMeans(y_it), yr, mean)))

dag_nodes <- data.frame(
  name = c("Y_i,t-1", "Y_j,t-1", "A_ij", "E_i,t-1", "Y_i,t", "X_i, X_j", "U_i, U_j", "C_t", "D_ij"),
  label = c("Y[i,t-1]\nown past", "Y[j,t-1]\nally's past", "A[ij]\nalliance tie", "E[i,t-1]\nexposure\nsum w_ij Y_j",
            "Y[i,t]\noutcome", "X_i, X_j\npolity, GDP", "U_i, U_j\nlatent threat /\nalignment", "C_t\ncommon shocks\n(wars, crises)",
            "D_ij\nproximity"),
  x = c(0, 0, 2.4, 4.6, 7, 1.2, 4.6, 7, 2.4), y = c(2.6, -0.6, 1, 1, 1, 4.4, 4.4, -2.4, -2.4),
  observed = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE))
dag_edges <- data.frame(
  from = c("Y_j,t-1", "A_ij", "E_i,t-1",
           "Y_i,t-1",
           "X_i, X_j", "U_i, U_j", "Y_i,t-1", "Y_j,t-1", "D_ij",
           "X_i, X_j", "X_i, X_j", "U_i, U_j", "U_i, U_j", "U_i, U_j",
           "C_t", "C_t", "C_t", "D_ij", "D_ij"),
  to   = c("E_i,t-1", "E_i,t-1", "Y_i,t",
           "Y_i,t",
           "A_ij", "A_ij", "A_ij", "A_ij", "A_ij",
           "Y_i,t", "Y_j,t-1", "Y_i,t", "Y_j,t-1", "Y_i,t-1",
           "Y_i,t", "Y_j,t-1", "Y_i,t-1", "Y_i,t", "Y_j,t-1"),
  type = c(rep("influence", 3), "persistence", rep("selection into ties", 5),
           rep("homophily (observed / latent)", 5), rep("common exposure", 5)))
edge_col <- c("influence" = "#c0392b", "persistence" = "grey40", "selection into ties" = "#2471a3",
              "homophily (observed / latent)" = "#7d3c98", "common exposure" = "#d68910")
de <- transform(dag_edges, x0 = dag_nodes$x[match(from, dag_nodes$name)], y0 = dag_nodes$y[match(from, dag_nodes$name)],
                x1 = dag_nodes$x[match(to, dag_nodes$name)],   y1 = dag_nodes$y[match(to, dag_nodes$name)])
de$len <- sqrt((de$x1 - de$x0)^2 + (de$y1 - de$y0)^2)
de <- transform(de, xs = x0 + 0.75 * (x1 - x0) / len, ys = y0 + 0.75 * (y1 - y0) / len,
                    xe = x1 - 0.85 * (x1 - x0) / len, ye = y1 - 0.85 * (y1 - y0) / len)
p_dag <- ggplot() +
  geom_curve(data = de, aes(x = xs, y = ys, xend = xe, yend = ye, colour = type), curvature = 0.12,
             arrow = arrow(length = unit(0.18, "cm"), type = "closed"), linewidth = 0.6) +
  geom_label(data = dag_nodes, aes(x, y, label = label), size = 2.8,
             fill = ifelse(dag_nodes$observed, "white", "grey85")) +
  scale_colour_manual(values = edge_col, name = NULL) +
  coord_equal(xlim = c(-0.8, 7.8), ylim = c(-3.2, 5.2)) + theme_void() + theme(legend.position = "bottom") +
  labs(title = "Influence vs selection into ties, homophily and common exposure",
       subtitle = "Grey nodes are unobserved. Influence: Y_j,t-1 -> E_i,t-1 -> Y_i,t.")
save_fig(p_dag, "fig1_dag", w = 9, h = 6)

g_dag <- graph_from_data_frame(dag_edges[, c("from", "to")], directed = TRUE, vertices = dag_nodes$name)
desc_of <- lapply(setNames(dag_nodes$name, dag_nodes$name), function(v)
  names(subcomponent(g_dag, v, mode = "out")))
is_edge <- function(a, b) any(dag_edges$from == a & dag_edges$to == b)
path_open <- function(p, S) {
  for (k in seq_along(p)[-c(1, length(p))]) {
    collider <- is_edge(p[k - 1], p[k]) && is_edge(p[k + 1], p[k])
    if (collider  && !any(desc_of[[p[k]]] %in% S)) return(FALSE)
    if (!collider && p[k] %in% S) return(FALSE)
  }
  TRUE
}
paths  <- lapply(all_simple_paths(as_undirected(g_dag, mode = "collapse"), "Y_j,t-1", "Y_i,t"), names)
causal <- sapply(paths, function(p) all(mapply(is_edge, p[-length(p)], p[-1])))
cond_sets <- list(
  "none"                                   = character(0),
  "OLS controls (X, own past)"             = c("X_i, X_j", "Y_i,t-1"),
  "network models (X, own past, tie A)"    = c("X_i, X_j", "Y_i,t-1", "A_ij"),
  "panel with month fixed effects (+ C_t)" = c("X_i, X_j", "Y_i,t-1", "A_ij", "C_t"),
  "ideal (+ U and D measured)"             = c("X_i, X_j", "Y_i,t-1", "A_ij", "C_t", "U_i, U_j", "D_ij"))
cat("\n#### In-text numbers: open non-causal paths from Y_j,t-1 to Y_i,t\n")
for (nm in names(cond_sets)) say("%s: %d", nm, sum(sapply(paths[!causal], path_open, S = cond_sets[[nm]])))
say("open under network models but not under OLS controls, e.g.: %s",
    paste(paths[!causal][sapply(paths[!causal], function(p) path_open(p, cond_sets[[3]]) && !path_open(p, cond_sets[[2]]))][[1]],
          collapse = " - "))

build_cs <- function(year) {
  prev <- as.character(as.integer(year) - 1)
  t0   <- which(yr == year)[1]
  data.frame(y        = rowMeans(y_it[, yr == year]),
             y_lag    = rowMeans(y_it[, yr == prev, drop = FALSE]),
             recv_lag = rowMeans(log1p(recv[, yr == prev, drop = FALSE])),
             polity   = polity[, t0], gdp = gdp[, t0],
             l_allies = log1p(rowSums(sym(ally[, , t0]))))
}
cs <- build_cs("2012"); t12 <- which(yr == "2012")[1]
xvars <- c("y_lag", "recv_lag", "polity", "gdp", "l_allies")
Xmat  <- cbind(Intercept = 1, as.matrix(cs[, xvars]))
A12    <- sym(ally[, , t12])
W_ally <- rownorm(A12)

ols      <- lm(y ~ y_lag + recv_lag + polity + gdp + l_allies, data = cs)
nam_w1   <- lnam(cs$y, Xmat, W1 = W_ally)
nam_w2   <- lnam(cs$y, Xmat, W2 = W_ally)
nam_both <- lnam(cs$y, Xmat, W1 = W_ally, W2 = W_ally)
lnam_aic <- function(m) -2 * m$lnlik.model + 2 * m$df.model

est_se <- function(b, s) paste0(fmt(b), " (", fmt(s), ")")
row_of <- function(label, b, s, r1 = "", r2 = "", aic) data.frame(
  Model = label, rho1_W1 = r1, rho2_W2 = r2,
  lagged_conflict_2011 = est_se(b[2], s[2]), conflict_received_2011 = est_se(b[3], s[3]),
  polity = est_se(b[4], s[4]), log_gdp = est_se(b[5], s[5]), log_allies = est_se(b[6], s[6]), AIC = fmt(aic, 1))
tab1 <- rbind(
  row_of("OLS", coef(ols), sqrt(diag(vcov(ols))), aic = AIC(ols)),
  row_of("Network effects (W1)", nam_w1$beta, nam_w1$beta.se, r1 = est_se(nam_w1$rho1, nam_w1$rho1.se), aic = lnam_aic(nam_w1)),
  row_of("Network disturbances (W2)", nam_w2$beta, nam_w2$beta.se, r2 = est_se(nam_w2$rho2, nam_w2$rho2.se), aic = lnam_aic(nam_w2)),
  row_of("Both (W1 and W2)", nam_both$beta, nam_both$beta.se, r1 = est_se(nam_both$rho1, nam_both$rho1.se),
         r2 = est_se(nam_both$rho2, nam_both$rho2.se), aic = lnam_aic(nam_both)))
save_tab(tab1, "table1_network_autocorrelation_models")

by_year <- do.call(rbind, lapply(as.character(2006:2012), function(yy) {
  d <- build_cs(yy); Wy <- rownorm(sym(ally[, , which(yr == yy)[1]])); Xy <- cbind(1, as.matrix(d[, xvars]))
  m1 <- lnam(d$y, Xy, W1 = Wy); data.frame(year = yy, rho1 = m1$rho1, z = m1$rho1 / m1$rho1.se) }))
cat("\n#### In-text numbers: period sensitivity (alliance W1, 2006-2012)\n")
say("rho1 from %.3f to %.3f; years with |z| > 1.96: %d of 7", min(by_year$rho1), max(by_year$rho1), sum(abs(by_year$z) > 1.96))

knn_w   <- function(D, k) {
  diag(D) <- Inf; K <- t(apply(D, 1, function(d) as.numeric(rank(d, ties.method = "first") <= k)))
  pmax(K, t(K)) }
cos_sim <- function(A) { S <- tcrossprod(A) / sqrt(outer(rowSums(A^2), rowSums(A^2))); S[!is.finite(S)] <- 0; diag(S) <- 0; S }
w_list <- list(
  "Alliance, row-normalised (main)"           = W_ally,
  "Alliance, raw (sum of allies)"             = A12,
  "Alliance, structural equivalence (cosine)" = rownorm(cos_sim(A12)),
  "5 nearest countries, row-normalised"       = rownorm(knn_w(dist_km, 5)))
tab2 <- do.call(rbind, lapply(names(w_list), function(nm) {
  Wk <- w_list[[nm]]; m1 <- lnam(cs$y, Xmat, W1 = Wk); m2 <- lnam(cs$y, Xmat, W2 = Wk)
  data.frame(W = nm, rho1_W1 = est_se(m1$rho1, m1$rho1.se), AIC_W1 = fmt(lnam_aic(m1), 1),
             rho2_W2 = est_se(m2$rho2, m2$rho2.se), AIC_W2 = fmt(lnam_aic(m2), 1))
}))
save_tab(tab2, "table2_alternative_W")
cat("\n#### In-text numbers: nearest-countries W with k = 3, 8, 12\n")
for (k in c(3, 8, 12)) { Wk <- rownorm(knn_w(dist_km, k)); m1 <- lnam(cs$y, Xmat, W1 = Wk); m2 <- lnam(cs$y, Xmat, W2 = Wk)
  say("k = %2d: rho1 %.3f (AIC %.1f), rho2 %.3f (AIC %.1f); OLS AIC %.1f", k, m1$rho1, lnam_aic(m1), m2$rho2, lnam_aic(m2), AIC(ols)) }

twoway_dm <- function(M) M - rowMeans(M) - matrix(colMeans(M), nrow(M), ncol(M), byrow = TRUE) + mean(M)
WyL_ally <- sapply(2:TT, function(t) as.vector(rownorm(sym(ally[, , t - 1])) %*% y_it[, t - 1]))
WyL_near <- sapply(2:TT, function(t) as.vector(w_list[[4]] %*% y_it[, t - 1]))
pan <- list(y = y_it[, -1], y_lag = y_it[, -TT], recv_lag = log1p(recv[, -TT]), polity = polity[, -1], gdp = gdp[, -1],
            allies_lag = WyL_ally, nearest_lag = WyL_near)
d_pan <- data.frame(lapply(pan, function(M) as.vector(twoway_dm(M))), country = rep(seq_len(n), TT - 1))
cat("\n#### In-text numbers: panel with country and month fixed effects\n")
for (v in list("allies_lag", "nearest_lag", c("allies_lag", "nearest_lag"))) {
  m <- lm(reformulate(c("0", "y_lag", v, "recv_lag", "polity", "gdp"), "y"), data = d_pan)
  se <- sqrt(diag(sandwich::vcovCL(m, cluster = d_pan$country)))
  say("%s: %s", paste(v, collapse = " + "), paste(sprintf("%s %.3f (SE %.3f, z %.1f)", v, coef(m)[v], se[v], coef(m)[v] / se[v]), collapse = "; "))
}

Ymat <- t(y_it)
hadri_p <- unname(plm::purtest(as.data.frame(Ymat[, apply(Ymat, 2, sd) > 0]), test = "hadri", exo = "intercept")$statistic$p.value)

run_split_halves <- function(Y, iterations, difference) {
  if (difference) Y <- apply(Y, 2, diff)
  Y <- Y[, apply(Y, 2, sd) > 0, drop = FALSE]
  seeds <- rngtools::RNGseq(iterations, 39)
  old_seed <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", old_seed, envir = globalenv()))
  r <- t(vapply(seeds, function(seed) {
    assign(".Random.seed", seed, envir = globalenv())
    ContagionTest:::no_diff_data(Y, lagWin = 1)[-1]
  }, numeric(3)))
  r <- as.data.frame(r); names(r) <- c("intercept", "own", "contagion"); r
}
sh_row <- function(r, label, periods) data.frame(Series = label, Periods = periods,
  Mean_signal = mean(r$contagion), Q05 = quantile(r$contagion, 0.05), Q95 = quantile(r$contagion, 0.95),
  p_value = mean(r$contagion <= 0), Mean_own_lag = mean(r$own))
sh_lev  <- run_split_halves(Ymat, 1000, difference = FALSE)
sh_diff <- run_split_halves(Ymat, 1000, difference = TRUE)
tab3 <- rbind(sh_row(sh_lev, "Levels, Feb 2005 - Dec 2012", TT),
              sh_row(sh_diff, "First differences, Feb 2005 - Dec 2012", TT - 1),
              sh_row(run_split_halves(Ymat[1:48, ], 1000, TRUE), "First differences, first 48 months", 47),
              sh_row(run_split_halves(Ymat[1:24, ], 1000, TRUE), "First differences, first 24 months", 23))
save_tab(tab3, "table3_split_halves")

sh_plot <- rbind(data.frame(sh_lev, panel = "Levels"), data.frame(sh_diff, panel = "First differences"))
sh_plot$panel <- factor(sh_plot$panel, levels = c("First differences", "Levels"))
p_sh <- ggplot(sh_plot, aes(contagion)) + geom_histogram(bins = 40, fill = "grey60") +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_vline(data = aggregate(contagion ~ panel, sh_plot, mean), aes(xintercept = contagion), colour = "#c0392b") +
  facet_wrap(~ panel, scales = "free") +
  labs(x = "Contagion signal c (coefficient on the other half's lagged mean)", y = "Splits (of 1,000)",
       title = "Split-halves test, 100 countries x 95 months", subtitle = "Red: mean signal; dashed: zero")
save_fig(p_sh, "fig2_split_halves", w = 9, h = 4)

cat("\n#### In-text numbers: split-halves\n")
say("Hadri test on levels (H0: all series stationary): p = %.3g", hadri_p)
set.seed(19880106)
Ml <- Ymat[, apply(Ymat, 2, sd) > 0]; Hs <- replicate(1000, sample(1:2, ncol(Ml), replace = TRUE))
c_split <- function(h, half_fe) {
  m1 <- rowMeans(Ml[, h == 1, drop = FALSE]); m2 <- rowMeans(Ml[, h == 2, drop = FALSE]); Tn <- nrow(Ml)
  X <- cbind(1, c(m1[-Tn], m2[-Tn]), c(m2[-Tn], m1[-Tn])); if (half_fe) X <- cbind(X, rep(0:1, each = Tn - 1))
  .lm.fit(X, c(m1[-1], m2[-1]))$coefficients[3] }
c_a <- apply(Hs, 2, c_split, half_fe = FALSE); c_b <- apply(Hs, 2, c_split, half_fe = TRUE)
gap <- apply(Hs, 2, function(h) abs(mean(Ml[, h == 1]) - mean(Ml[, h == 2])))
say("levels: correlation of the level gap between halves with c = %.2f; mean c %.3f, with an intercept per half %.3f",
    cor(gap, c_a), mean(c_a), mean(c_b))

sh_fast <- function(M, iterations, seed) {
  M <- apply(M, 2, diff); set.seed(seed)
  t(replicate(iterations, { h <- sample(1:2, ncol(M), replace = TRUE)
    m1 <- rowMeans(M[, h == 1, drop = FALSE]); m2 <- rowMeans(M[, h == 2, drop = FALSE]); Tn <- nrow(M)
    .lm.fit(cbind(1, c(m1[-Tn], m2[-Tn]), c(m2[-Tn], m1[-Tn])), c(m1[-1], m2[-1]))$coefficients }))[, 3]
}
sim_panel <- function(Tn, kappa, phi = -0.4, burn = 50) {
  D <- matrix(0, Tn + burn, n)
  for (t in 2:(Tn + burn)) D[t, ] <- phi * D[t - 1, ] + kappa * (sum(D[t - 1, ]) - D[t - 1, ]) / (n - 1) + rnorm(n)
  apply(D[-(1:burn), ], 2, cumsum)
}
set.seed(19880106)
power <- expand.grid(T = c(24, 48, 95), kappa = c(0, 0.1, 0.2, 0.3))
power$reject <- mapply(function(Tn, kappa) mean(replicate(100,
  mean(sh_fast(sim_panel(Tn, kappa), 200, sample.int(1e6, 1)) <= 0) < 0.05)), power$T, power$kappa)
for (k in unique(power$kappa)) say("power at kappa = %.1f: %s", k,
  paste(sprintf("T=%d %.2f", power$T[power$kappa == k], power$reject[power$kappa == k]), collapse = ", "))

A_exp  <- A12; deg <- rowSums(A_exp)
y0     <- cs$y
blocks <- cut(rank(cs$y_lag, ties.method = "first"), 3, labels = FALSE)
draw_z <- function() { z <- integer(n)
  for (b in unique(blocks)) { idx <- which(blocks == b); z[sample(idx, round(0.5 * length(idx)))] <- 1L }; z }
expo   <- function(z) as.vector(A_exp %*% z) / pmax(deg, 1)
cond4  <- function(z) { any_t <- as.vector(A_exp %*% z) > 0
  ifelse(z == 1, ifelse(any_t, 1L, 2L), ifelse(any_t, 3L, 4L)) }
tau_true <- -0.30; gamma_true <- -0.40
y_obs_fun <- function(z) y0 + tau_true * z + gamma_true * (1 - z) * expo(z)

set.seed(19880106)
Zs  <- replicate(10000, draw_z())
C4  <- apply(Zs, 2, cond4)
pi4 <- sapply(1:4, function(k) rowMeans(C4 == k))
keep_sp  <- pmin(pi4[, 3], pi4[, 4]) >= 0.05
keep_dir <- pmin(pi4[, 2], pi4[, 4]) >= 0.05
say("treated per assignment %d; countries without allies %d; units with prob >= 0.05 of 'control, no ally treated' %d;",
    sum(Zs[, 1]), sum(deg == 0), sum(pi4[, 4] >= 0.05))
say("units eligible for the spillover contrast %d; for the direct contrast %d", sum(keep_sp), sum(keep_dir))

ht    <- function(y, d, k, keep) sum(ifelse(d == k & keep, y / pi4[, k], 0)) / sum(keep)
hajek <- function(y, d, k, keep) { w <- ifelse(d == k & keep, 1 / pi4[, k], 0); sum(w * y) / sum(w) }
estimate <- function(z) { y <- y_obs_fun(z) - cs$y_lag; d <- cond4(z)
  c(ht(y, d, 2, keep_dir) - ht(y, d, 4, keep_dir), hajek(y, d, 2, keep_dir) - hajek(y, d, 4, keep_dir),
    ht(y, d, 3, keep_sp) - ht(y, d, 4, keep_sp),   hajek(y, d, 3, keep_sp) - hajek(y, d, 4, keep_sp),
    mean(y[z == 1]) - mean(y[z == 0])) }
Es <- (A_exp %*% Zs) / pmax(deg, 1)
sp_truth <- gamma_true * mean(sapply(which(keep_sp), function(i) mean(Es[i, C4[i, ] == 3])))
samp <- t(apply(Zs[, 1:2000], 2, estimate))
tab4 <- data.frame(
  Estimand = c("Direct effect (treated vs control, no ally treated)", "", "Spillover on controls (some vs no ally treated)", "",
               "Treated minus control, ignoring interference"),
  Estimator = c("Horvitz-Thompson", "Hajek", "Horvitz-Thompson", "Hajek", "Difference in means"),
  Truth = c(tau_true, tau_true, sp_truth, sp_truth, NA), Mean_estimate = colMeans(samp, na.rm = TRUE),
  SD = apply(samp, 2, sd, na.rm = TRUE), Share_estimable = colMeans(is.finite(samp)))
save_tab(tab4, "table4_experiment_estimators")

set.seed(19880106)
z_obs <- draw_z(); y_obs <- y_obs_fun(z_obs)
R <- 1000; Zr <- cbind(z_obs, replicate(R, draw_z()))
grid <- expand.grid(tau = seq(-1, 0.5, by = 0.05), gamma = seq(-1.5, 1, by = 0.05))
Y0h  <- sapply(seq_len(nrow(grid)), function(h)
  y_obs - grid$tau[h] * z_obs - grid$gamma[h] * (1 - z_obs) * expo(z_obs))
Hpre <- model.matrix(~ factor(blocks) + cs$y_lag)
Y0h  <- Y0h - Hpre %*% qr.solve(Hpre, Y0h)
Qstack <- do.call(rbind, lapply(seq_len(R + 1), function(r) t(qr.Q(qr(cbind(1, Zr[, r], expo(Zr[, r])))))))
grp  <- rep(seq_len(R + 1), each = 3)
ssq  <- rowsum((Qstack %*% Y0h)^2, grp); nyb2 <- n * colMeans(Y0h)^2
R2   <- sweep(sweep(ssq, 2, nyb2), 2, colSums(Y0h^2) - nyb2, "/")
grid$p_R2 <- colMeans(R2[-1, , drop = FALSE] >= matrix(R2[1, ], R, ncol(R2), byrow = TRUE))
n1 <- sum(z_obs); n0 <- n - n1; Ltri <- lower.tri(diag(n), diag = TRUE) * 1
ks_all <- function(y, Zm) { o <- order(y); Cz <- Ltri %*% Zm[o, , drop = FALSE]; apply(abs(Cz / n1 - (seq_len(n) - Cz) / n0), 2, max) }
KS <- sapply(seq_len(nrow(grid)), function(h) ks_all(Y0h[, h], Zr))
grid$p_KS <- colMeans(KS[-1, , drop = FALSE] >= matrix(KS[1, ], R, ncol(KS), byrow = TRUE))
grid_long <- rbind(data.frame(grid[, 1:2], p = grid$p_R2, stat = "R^2 of y(0) on (z, e)"),
                   data.frame(grid[, 1:2], p = grid$p_KS, stat = "KS treated vs control (tutorial)"))
p_ri <- ggplot(grid_long, aes(tau, gamma)) + geom_raster(aes(fill = p)) +
  geom_contour(aes(z = p), breaks = 0.05, colour = "white") + facet_wrap(~ stat) +
  annotate("point", x = tau_true, y = gamma_true, shape = 4, size = 4, colour = "red") + scale_fill_viridis_c() +
  labs(x = "Direct effect tau", y = "Spillover gamma", title = "Randomisation-inference confidence regions (white: p = 0.05)",
       subtitle = "One simulated experiment on the real alliance network; X marks the true (tau, gamma)")
save_fig(p_ri, "fig3_ri_confidence_region", w = 10, h = 4.5)

at <- function(t, g) which.min(abs(grid$tau - t) + abs(grid$gamma - g))
for (s in c("p_R2", "p_KS")) say("%s: p at truth %.2f; p for sharp null (0,0) %.2f; share of grid not rejected %.2f; tau range %s; gamma range %s",
  s, grid[[s]][at(tau_true, gamma_true)], grid[[s]][at(0, 0)], mean(grid[[s]] >= 0.05),
  paste(range(grid$tau[grid[[s]] >= 0.05]), collapse = " to "), paste(range(grid$gamma[grid[[s]] >= 0.05]), collapse = " to "))
set.seed(19880106)
pw <- t(replicate(200, {
  z <- draw_z(); y <- y_obs_fun(z); y <- as.vector(y - Hpre %*% qr.solve(Hpre, y))
  r2 <- function(Q, g) { ss <- rowsum((Q %*% y)^2, g); as.vector((ss - n * mean(y)^2) / (sum(y^2) - n * mean(y)^2)) }
  c(R2 = mean(r2(Qstack[-(1:3), ], grp[-(1:3)]) >= r2(t(qr.Q(qr(cbind(1, z, expo(z))))), rep(1, 3))),
    KS = mean(ks_all(y, Zr[, -1]) >= ks_all(y, cbind(z))))
}))
say("rejection rate of the sharp null over 200 experiments: R^2 %.2f, KS %.2f", mean(pw[, 1] < 0.05), mean(pw[, 2] < 0.05))

m_both <- lm(y ~ 0 + y_lag + allies_lag + nearest_lag + recv_lag + polity + gdp, data = d_pan)
se_both <- sqrt(diag(sandwich::vcovCL(m_both, cluster = d_pan$country)))
m_ally <- lm(y ~ 0 + y_lag + allies_lag + recv_lag + polity + gdp, data = d_pan)
se_ally <- sqrt(diag(sandwich::vcovCL(m_ally, cluster = d_pan$country)))
knn5_w2 <- lnam(cs$y, Xmat, W2 = w_list[[4]])
tab5 <- data.frame(
  Method = c("Network effects model, alliance W (2012)", "Network disturbances model, alliance W (2012)",
             "Network disturbances model, 5 nearest countries (2012)", "Panel: allies' conflict last month (country and month FE)",
             "Panel: allies' conflict last month, net of nearest countries", "Split-halves test, first differences"),
  Uses_network = c("alliances", "alliances", "geography", "alliances", "alliances and geography", "no"),
  Estimate = c(est_se(nam_w1$rho1, nam_w1$rho1.se), est_se(nam_w2$rho2, nam_w2$rho2.se), est_se(knn5_w2$rho2, knn5_w2$rho2.se),
               est_se(coef(m_ally)["allies_lag"], se_ally["allies_lag"]), est_se(coef(m_both)["allies_lag"], se_both["allies_lag"]),
               paste0(fmt(mean(sh_diff$contagion)), " (p = ", fmt(mean(sh_diff$contagion <= 0), 2), ")")),
  Supports_alliance_influence = c("no", "no", "no (regional clustering)", "weakly", "no", "no (limited power)"))
save_tab(tab5, "table5_evidence_across_methods")

#I used AI to help me wrapping up the code and to make sure that the code is complete and correct.