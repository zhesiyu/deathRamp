## Latin Hypercube Sensitivity Analysis (LHS + PRCC) -- geometric ramp, incl. initial conditions
## Model:   deathRamp/geometric/Jecy_5PartiallyInfectious_geometric.txt  (n = 5, geometric ramp)
## Fit:     deathRamp/geometric/hosp/Jecy_5partiallyInfectious_rampUpGeometric_hosp/populationParameters.txt
##
## Varied:  B, D, Time0        -- MLE-estimated population parameters (ranges = Monolix P2.5/P97.5)
##          yT_0, ECLIPSE0, BUD0 -- ODE initial conditions, FIXED in the Monolix fit (no reported
##                                  uncertainty), so ranges here are user-chosen rather than fit-derived:
##                                    yT_0     +/- 50%              -> [6.65e4, 1.995e5]
##                                    ECLIPSE0 2 orders of magnitude -> [1e-9, 1e-5]  (log-uniform)
##                                    BUD0     1 order of magnitude  -> [3.3e-3, 0.33] (log-uniform)
## Fixed:   alpha, E, C, ep (unchanged from the point estimate)
##
## Outputs: peak viral load, time-to-peak, AUC, time-to-clearance. PRCC controls for all other
## varying parameters simultaneously, i.e. it answers "does X still move Y once the other 5
## parameters' variation is accounted for" (compensation).
##
## Mirrors deathRamp/arithmetic/hosp/SensitivityAnalysis/LHS_PRCC_n5_hosp_initvals.R, but with the
## geometric model's structure: one extra ramp compartment (y2..y6, not y2..y5), death rates as
## D^(i*methd) exponents (not D*i*methd multipliers), and virion production as B^p_i exponents
## (not B*p_i multipliers).

library(deSolve)
library(lhs)
library(sensitivity)

set.seed(1)

## ---- 1. Fixed parameters (point estimates, held constant) -----------------
alpha <- 4.93e-05
E     <- 5
C     <- 10
ep    <- 0.001
n     <- 5

## ---- 2. Varied parameters: LHS ranges --------------------------------------
## linear_ranges: sampled uniformly on their natural scale.
## log_ranges:    sampled uniformly in log10-space, then exponentiated back.
linear_ranges <- rbind(
  B     = c(min = 5723.56,     max = 9528.49),
  D     = c(min = 0.244374,    max = 0.434124),
  Time0 = c(min = 0.00100353,  max = 14),
  yT0   = c(min = 0.5 * 1.33e5, max = 1.5 * 1.33e5)
)

log_ranges <- rbind(
  ECLIPSE0 = c(min = 1e-09, max = 1e-05),
  BUD0     = c(min = 3.3e-03, max = 0.33)
)

param_names <- c(rownames(linear_ranges), rownames(log_ranges))
n_params    <- length(param_names)

n_samples <- 1000
raw_lhs   <- randomLHS(n_samples, n_params)
colnames(raw_lhs) <- param_names

X <- as.data.frame(raw_lhs)
for (nm in rownames(linear_ranges)) {
  X[[nm]] <- linear_ranges[nm, "min"] + raw_lhs[, nm] * (linear_ranges[nm, "max"] - linear_ranges[nm, "min"])
}
for (nm in rownames(log_ranges)) {
  lo <- log10(log_ranges[nm, "min"]); hi <- log10(log_ranges[nm, "max"])
  X[[nm]] <- 10^(lo + raw_lhs[, nm] * (hi - lo))
}
X <- X[, param_names]

## ---- 3. ODE model (matches Jecy_5PartiallyInfectious_geometric.txt) -------
## Integrated in tau = time-since-infection (tau = t - t0), since the system is autonomous:
## this makes B/D/yT0/ECLIPSE0/BUD0's effect on the trajectory SHAPE independent of Time0,
## while Time0 only shifts calendar alignment -- exactly how it enters the Monolix model
## (t0 = -Time0).
rhs <- function(tau, y, p) {
  with(as.list(c(y, p)), {
    meth  <- 1 / (n + 1)
    p_2 <- 1 * meth; p_3 <- 2 * meth; p_4 <- 3 * meth
    p_5 <- 4 * meth; p_6 <- 5 * meth; p_7 <- 6 * meth

    methd <- 1 / (n + 1)
    d_2 <- D^(1 * methd); d_3 <- D^(2 * methd); d_4 <- D^(3 * methd)
    d_5 <- D^(4 * methd); d_6 <- D^(5 * methd)

    k <- (n + 1) * E

    d_yT <- -(alpha * yT * v)
    d_yE <- alpha * yT * v - k * yE
    d_y2 <- k * yE - (d_2 + k) * y2
    d_y3 <- k * y2 - (d_3 + k) * y3
    d_y4 <- k * y3 - (d_4 + k) * y4
    d_y5 <- k * y4 - (d_5 + k) * y5
    d_y6 <- k * y5 - (d_6 + k) * y6
    d_yB <- k * y6 - D * yB

    prod <- B^p_2 * y2 + B^p_3 * y3 + B^p_4 * y4 + B^p_5 * y5 + B^p_6 * y6 + B^p_7 * yB
    d_F <- (1 - ep) * prod - C * F
    d_v <- ep * prod - alpha * yT * v - C * v

    list(c(d_yT, d_yE, d_y2, d_y3, d_y4, d_y5, d_y6, d_yB, d_v, d_F))
  })
}

## NOTE: S = max(log10(v+F+1), -5) can never actually hit -5, since v+F >= 0 makes
## log10(v+F+1) >= 0 always -- that floor is dead code / a numerical safety net in the
## original Monolix model, not a real assay detection limit. So "clearance" is defined
## here against a separate near-zero threshold instead.
clear_thresh <- 1e-3
tau_end      <- 150
tau_grid     <- seq(0, tau_end, by = 0.1)

simulate_one <- function(B_i, D_i, yT0_i, ECLIPSE0_i, BUD0_i) {
  y0 <- c(yT = yT0_i, yE = ECLIPSE0_i, y2 = 0, y3 = 0, y4 = 0, y5 = 0, y6 = 0,
          yB = BUD0_i, v = 0, F = 0)
  p  <- c(B = B_i, D = D_i)
  out <- ode(y = y0, times = tau_grid, func = rhs, parms = p, method = "lsoda")
  pmax(log10(out[, "v"] + out[, "F"] + 1), -5)
}

## ---- 4. Run the LHS design and extract summary outputs --------------------
peakVL    <- numeric(n_samples)
tau_peak  <- numeric(n_samples)
AUC       <- numeric(n_samples)
tau_clear <- numeric(n_samples)

traj_mat <- matrix(NA_real_, nrow = n_samples, ncol = length(tau_grid))

for (i in seq_len(n_samples)) {
  S <- simulate_one(X$B[i], X$D[i], X$yT0[i], X$ECLIPSE0[i], X$BUD0[i])
  traj_mat[i, ] <- S

  peakVL[i]   <- max(S)
  tau_peak[i] <- tau_grid[which.max(S)]
  AUC[i]      <- sum(diff(tau_grid) * (head(S, -1) + tail(S, -1)) / 2)   # trapezoidal

  below <- which(tau_grid > tau_peak[i] & S <= clear_thresh)
  tau_clear[i] <- if (length(below) > 0) tau_grid[below[1]] else NA_real_
}

## Convert timing outputs to calendar time relative to symptom onset (t = tau - Time0).
t_peak_calendar  <- tau_peak  - X$Time0
t_clear_calendar <- tau_clear - X$Time0

results <- data.frame(X, peakVL, AUC, t_peak_calendar, t_clear_calendar)
write.csv(results, "lhs_prcc_n5_hosp_initvals_geometric_results.csv", row.names = FALSE)

## ---- 5. PRCC for each output ------------------------------------------------
run_prcc <- function(y, label) {
  ok <- is.finite(y)
  if (sum(ok) < n_samples) {
    warning(sprintf("%s: dropping %d non-finite samples (e.g. never cleared within tau_end=%d)",
                     label, n_samples - sum(ok), tau_end))
  }
  p <- pcc(X[ok, , drop = FALSE], y[ok], rank = TRUE, nboot = 200, conf = 0.95)
  cat("\n===", label, "===\n")
  print(p$PRCC)
  p
}

prcc_peakVL <- run_prcc(peakVL,          "Peak viral load (log10)")
prcc_AUC    <- run_prcc(AUC,             "AUC of viral load")
prcc_tpeak  <- run_prcc(t_peak_calendar, "Time to peak (calendar, days post symptom onset)")
prcc_tclear <- run_prcc(t_clear_calendar,"Time to clearance (calendar, days post symptom onset)")

## ---- 6. Plots ---------------------------------------------------------------
plot_prcc <- function(p, title) {
  df <- p$PRCC
  df$param <- rownames(df)
  bp <- barplot(df$original, names.arg = df$param, ylim = c(-1, 1),
                main = title, ylab = "PRCC", las = 2, cex.names = 0.8)
  arrows(x0 = bp, y0 = df$`min. c.i.`, x1 = bp, y1 = df$`max. c.i.`,
         angle = 90, code = 3, length = 0.05)
  abline(h = 0, lty = 2)
}

pdf("lhs_prcc_n5_hosp_initvals_geometric_plots.pdf", width = 10, height = 7)

par(mfrow = c(2, 2), mar = c(6, 4, 3, 1))
plot_prcc(prcc_peakVL, "PRCC: Peak VL (geometric)")
plot_prcc(prcc_AUC,    "PRCC: AUC (geometric)")
plot_prcc(prcc_tpeak,  "PRCC: Time to peak (geometric)")
plot_prcc(prcc_tclear, "PRCC: Time to clearance (geometric)")
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

matplot(tau_grid, t(traj_mat), type = "l", lty = 1, col = rgb(0, 0, 1, 0.03),
         xlab = "Time since infection (days)", ylab = "S = log10(v + F + 1)",
         main = sprintf("LHS trajectories (n = %d), n=5 geometric hosp -- incl. initial conditions", n_samples))
lines(tau_grid, apply(traj_mat, 2, median), col = "red", lwd = 2)

dev.off()

cat("\nDone. Wrote lhs_prcc_n5_hosp_initvals_geometric_results.csv and lhs_prcc_n5_hosp_initvals_geometric_plots.pdf\n")
