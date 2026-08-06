## Monolix SAEM multi-start robustness check for B_pop and D_pop
## Model:   deathRamp/arithmetic/hosp/Jecy_5partiallyInfectious_rampUpArithmetic_hosp.mlxtran
##
## Question: does the SAEM fit converge to the same B_pop/D_pop estimate regardless of the
## starting guess, or is the existing fit (B0=8000, D0=1) start-point-dependent?
##
## Method: LHS over 10 (B0, D0) starting values (same range as the earlier ODE-simulation
## LHS/PRCC: B in [3833.6, 16133.4], D in [0.251353, 0.418206]). Time0_pop and every other
## setting (individual variability, distributions, logit limits, seed=42) are left exactly as
## already configured in the fitted project -- only B_pop/D_pop's initial value is perturbed,
## to isolate its effect.
##
## Safety: the ORIGINAL project is never overwritten. Each run loads it, then immediately
## saveProject()s under a new name in multistart_BD/ *before* modifying/running anything, so
## all writes land on the copy, never the original .mlxtran/.mlxproperties/output folder.

# =============================================================================
# ENVIRONMENT SETUP (same as runMonolix.R)
# =============================================================================
INTEL_LIB_DIR     <- "~/R_intel_libs"
JAVA_HOME_DIR     <- "/Library/Java/JavaVirtualMachines/amazon-corretto-11.jdk/Contents/Home"
MONOLIX_SUITE_DIR <- "/Applications/MonolixSuite2024R1.app/Contents/Resources/monolixSuite/"

.libPaths(INTEL_LIB_DIR)
Sys.setenv(JAVA_HOME = JAVA_HOME_DIR)

library(lixoftConnectors)
initializeLixoftConnectors(software = "monolix", path = MONOLIX_SUITE_DIR)
library(lhs)

set.seed(1)

# =============================================================================
# CONFIG
# =============================================================================
ORIGINAL_PROJECT <- "/Users/jecyyu/Library/CloudStorage/OneDrive-YorkUniversity/TEAIV/deathRamp/arithmetic/hosp/Jecy_5partiallyInfectious_rampUpArithmetic_hosp.mlxtran"
OUT_DIR          <- "/Users/jecyyu/Library/CloudStorage/OneDrive-YorkUniversity/TEAIV/deathRamp/arithmetic/hosp/SensitivityAnalysis/multistart_BD"
N_STARTS         <- 10
SEED             <- 42

B_range <- c(min = 2000, max = 20000)
D_range <- c(min = 0.01, max = 1)

raw_lhs <- randomLHS(N_STARTS, 2)
starts <- data.frame(
  B0 = B_range["min"] + raw_lhs[, 1] * (B_range["max"] - B_range["min"]),
  D0 = D_range["min"] + raw_lhs[, 2] * (D_range["max"] - D_range["min"])
)

# =============================================================================
# RUN
# =============================================================================
results <- data.frame(
  run = integer(0), B0 = numeric(0), D0 = numeric(0),
  B_final = numeric(0), D_final = numeric(0), Time0_final = numeric(0),
  status = character(0)
)

for (i in seq_len(N_STARTS)) {
  cat(sprintf("\n--- Run %d/%d: B0=%.1f, D0=%.4f ---\n", i, N_STARTS, starts$B0[i], starts$D0[i]))

  new_path <- file.path(OUT_DIR, sprintf("multistart_run%02d.mlxtran", i))

  status <- "ok"
  B_final <- D_final <- Time0_final <- NA_real_

  tryCatch({
    loadProject(ORIGINAL_PROJECT)

    # Decouple from the original file BEFORE any modification/run happens.
    saveProject(new_path)

    setPopulationParameterInformation(
      B_pop = list(initialValue = starts$B0[i], method = "MLE"),
      D_pop = list(initialValue = starts$D0[i], method = "MLE")
    )
    setProjectSettings(seed = SEED)

    # Population-parameter-estimation only -- fastest way to check where SAEM converges.
    scenario <- getScenario()
    scenario$tasks[] <- FALSE
    scenario$tasks["populationParameterEstimation"] <- TRUE
    scenario$linearization <- FALSE
    setScenario(scenario)

    runScenario()
    saveProject()

    est <- getEstimatedPopulationParameters()
    B_final     <- unname(est["B_pop"])
    D_final     <- unname(est["D_pop"])
    Time0_final <- unname(est["Time0_pop"])
  }, error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    status <<- paste("ERROR:", conditionMessage(e))
  })

  results <- rbind(results, data.frame(
    run = i, B0 = starts$B0[i], D0 = starts$D0[i],
    B_final = B_final, D_final = D_final, Time0_final = Time0_final,
    status = status
  ))
}

write.csv(results, file.path(OUT_DIR, "multistart_BD_results.csv"), row.names = FALSE)
print(results)

# =============================================================================
# SUMMARY PLOT: does the final estimate depend on the starting value?
# =============================================================================
pdf(file.path(OUT_DIR, "multistart_BD_plots.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))

plot(results$B0, results$B_final, xlab = "B0 (starting value)", ylab = "B_pop (converged)",
     main = "B_pop: start vs. converged estimate", pch = 19)
abline(h = 7864.405, lty = 2, col = "red")  # original fit's B_pop estimate
legend("topright", legend = "original fit", lty = 2, col = "red", bty = "n")

plot(results$D0, results$D_final, xlab = "D0 (starting value)", ylab = "D_pop (converged)",
     main = "D_pop: start vs. converged estimate", pch = 19)
abline(h = 0.324218, lty = 2, col = "red")
legend("topright", legend = "original fit", lty = 2, col = "red", bty = "n")

dev.off()

cat("\nDone. Wrote multistart_BD_results.csv and multistart_BD_plots.pdf to", OUT_DIR, "\n")
