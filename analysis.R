# Enzyme kinetics modeling with SIMULATED DATA.
# Run from the project directory with Rscript --vanilla analysis.R.

library(ggplot2)

if (!capabilities("cairo")) {
  stop("The 300 dpi PNG export requires an R build with Cairo graphics support.")
}

# 1. Describe the simulation and define the model.
true_vmax <- 100 # micromoles per minute
true_km <- 2.5 # millimoles per liter (mM)
substrate_levels <- c(0.1, 0.25, 0.5, 1, 1.5, 2, 2.5, 3, 5,
                      7.5, 10, 15, 20, 30)
replicates_per_level <- 3
noise_sd <- 2 # micromoles per minute
data_label <- "SIMULATED DATA"

michaelis_menten <- function(substrate, vmax, km) {
  vmax * substrate / (km + substrate)
}

# Each concentration appears once for each independent draw of noise.
substrate <- rep(substrate_levels, each = replicates_per_level)
replicate_id <- rep(seq_len(replicates_per_level), times = length(substrate_levels))
expected_velocity <- michaelis_menten(substrate, true_vmax, true_km)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(42)
noise <- rnorm(length(substrate), mean = 0, sd = noise_sd)

kinetics <- data.frame(
  data_status = data_label,
  substrate_mM = substrate,
  replicate = replicate_id,
  expected_velocity_umol_min = expected_velocity,
  noise_umol_min = noise,
  velocity_umol_min = expected_velocity + noise
)

# 2. Inspect structure, check the design, and summarize the observations.
observation_count <- nrow(kinetics)
substrate_count <- length(substrate_levels)
substrate_range <- range(substrate_levels)
dataset_structure <- capture.output(str(kinetics))
missing_by_column <- colSums(is.na(kinetics))
missing_count <- sum(missing_by_column)
nonfinite_count <- sum(!is.finite(kinetics$velocity_umol_min))
negative_rows <- which(kinetics$velocity_umol_min < 0)
negative_count <- length(negative_rows)
replicate_counts <- table(kinetics$substrate_mM)
duplicate_count <- sum(duplicated(kinetics[c("substrate_mM", "replicate")]))
design_ok <- identical(sort(unique(kinetics$substrate_mM)), substrate_levels) &&
  all(replicate_counts == replicates_per_level) && duplicate_count == 0

if (missing_count > 0 || nonfinite_count > 0 || !design_ok) {
  stop("The simulated data failed the missing-value, finite-value, or design check.")
}

velocity <- kinetics$velocity_umol_min
velocity_summary <- summary(velocity)
velocity_mean <- mean(velocity)
velocity_sd <- sd(velocity)
level_means <- tapply(velocity, kinetics$substrate_mM, mean)
by_substrate <- data.frame(
  substrate_mM = substrate_levels,
  n = as.integer(replicate_counts),
  mean_velocity_umol_min = as.numeric(level_means),
  sd_velocity_umol_min = as.numeric(tapply(velocity, kinetics$substrate_mM, sd))
)

# 3. Estimate initial guesses from the observed means.
# Use the largest mean for Vmax and the level nearest half of that mean for Km.
start_vmax <- max(by_substrate$mean_velocity_umol_min)
half_start_row <- which.min(abs(by_substrate$mean_velocity_umol_min - start_vmax / 2))
start_km <- by_substrate$substrate_mM[half_start_row]

# Fit all individual velocities by minimizing the sum of squared residuals.
fit <- nls(
  velocity_umol_min ~ michaelis_menten(substrate_mM, vmax, km),
  data = kinetics,
  start = list(vmax = start_vmax, km = start_km),
  na.action = na.fail
)
converged <- isTRUE(fit$convInfo$isConv)
if (!converged) {
  stop("The nonlinear model did not converge.")
}

estimates <- coef(fit)
estimated_vmax <- unname(estimates["vmax"])
estimated_km <- unname(estimates["km"])
half_velocity <- estimated_vmax / 2

# The nls method for confint() profiles the fitted model.
# Keep any valid interval if the other parameter's interval is unavailable.
profile_intervals <- tryCatch(
  confint(fit, level = 0.95),
  error = function(error) {
    warning("Profile confidence intervals unavailable: ", conditionMessage(error),
            call. = FALSE)
    matrix(NA_real_, nrow = length(estimates), ncol = 2,
           dimnames = list(names(estimates), c("2.5%", "97.5%")))
  }
)
profile_intervals <- profile_intervals[names(estimates), , drop = FALSE]
profile_intervals[!is.finite(profile_intervals)] <- NA_real_

true_values <- c(true_vmax, true_km)
parameter_estimates <- data.frame(
  data_status = data_label,
  parameter = c("Vmax", "Km"),
  unit = c("µmol/min", "mM"),
  simulation_value = true_values,
  estimate = unname(estimates),
  ci_95_lower = unname(profile_intervals[, 1]),
  ci_95_upper = unname(profile_intervals[, 2]),
  absolute_percent_error = 100 * abs(unname(estimates) - true_values) / true_values
)

# Record whether each finite interval contains its known simulation input.
interval_covers_input <- with(
  parameter_estimates,
  ci_95_lower <= simulation_value & simulation_value <= ci_95_upper
)
interval_available_count <- sum(!is.na(interval_covers_input))
interval_coverage_count <- sum(interval_covers_input, na.rm = TRUE)

# 4. Inspect the direction, size, and spread of residuals.
fitted_velocity <- fitted(fit)
residual_velocity <- residuals(fit)
rmse <- sqrt(mean(residual_velocity^2))
residual_summary <- summary(residual_velocity)
residual_mean <- mean(residual_velocity)
residual_fitted_correlation <- cor(residual_velocity, fitted_velocity)
# Compare spread across two equal sets of concentrations (seven levels each).
lower_half <- kinetics$substrate_mM <= median(substrate_levels)
lower_residual_sd <- sd(residual_velocity[lower_half])
upper_residual_sd <- sd(residual_velocity[!lower_half])
by_substrate$mean_residual_umol_min <- as.numeric(
  tapply(residual_velocity, kinetics$substrate_mM, mean)
)
largest_residual_row <- which.max(abs(by_substrate$mean_residual_umol_min))
largest_mean_residual <- by_substrate$mean_residual_umol_min[largest_residual_row]
largest_absolute_mean_residual <- abs(largest_mean_residual)
largest_mean_residual_substrate <- by_substrate$substrate_mM[largest_residual_row]

# 5. Draw the fitted model and guides without changing the observation positions.
curve_data <- data.frame(substrate_mM = seq(0, max(substrate_levels), length.out = 301))
curve_data$velocity_umol_min <- predict(fit, newdata = curve_data)
plot_max_substrate <- max(substrate_levels)
kinetics_plot <- ggplot() +
  geom_segment(aes(x = 0, xend = plot_max_substrate,
                   y = estimated_vmax, yend = estimated_vmax, linetype = "Estimated Vmax"),
               colour = "#555555", linewidth = 0.55) +
  geom_segment(aes(x = estimated_km, xend = estimated_km,
                   y = 0, yend = half_velocity, linetype = "Estimated Km"),
               colour = "#555555", linewidth = 0.65) +
  geom_line(data = curve_data,
            aes(x = substrate_mM, y = velocity_umol_min, linetype = "Fitted curve"),
            colour = "#0072B2", linewidth = 0.9) +
  geom_point(data = kinetics,
             aes(x = substrate_mM, y = velocity_umol_min, shape = "Simulated observation"),
             colour = "#252525", size = 1.9, alpha = 0.78) +
  geom_point(aes(x = estimated_km, y = half_velocity, shape = "Fitted half maximum"),
             colour = "#B54800", size = 3.9) +
  scale_linetype_manual(
    values = c("Fitted curve" = "solid", "Estimated Vmax" = "dashed", "Estimated Km" = "dotted"),
    breaks = c("Fitted curve", "Estimated Vmax", "Estimated Km")
  ) +
  scale_shape_manual(
    values = c("Simulated observation" = 16, "Fitted half maximum" = 18),
    breaks = c("Simulated observation", "Fitted half maximum")
  ) +
  scale_x_continuous(breaks = seq(0, plot_max_substrate, by = 5)) +
  scale_y_continuous(breaks = seq(0, ceiling(estimated_vmax / 20) * 20, by = 20)) +
  guides(
    shape = guide_legend(order = 1, override.aes = list(size = 3, alpha = 1)),
    linetype = guide_legend(order = 2)
  ) +
  labs(
    title = "Michaelis–Menten fit",
    subtitle = "Simulated Data",
    x = "Substrate concentration (mM)",
    y = "Initial reaction velocity (µmol/min)",
    shape = NULL,
    linetype = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "#E6E6E6", linewidth = 0.35),
    axis.line = element_line(colour = "#626262", linewidth = 0.35),
    axis.ticks = element_line(colour = "#626262", linewidth = 0.35),
    axis.title.x = element_text(margin = margin(t = 8)),
    axis.title.y = element_text(margin = margin(r = 8)),
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(colour = "#505050", margin = margin(b = 8)),
    plot.margin = margin(11, 14, 8, 11),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.spacing = grid::unit(4, "pt"),
    legend.spacing.y = grid::unit(2, "pt"),
    legend.margin = margin(0, 0, 0, 0),
    legend.key.height = grid::unit(13, "pt"),
    legend.key.width = grid::unit(26, "pt"),
    legend.text = element_text(size = 10)
  )

# 6. Write all results to paths relative to the project directory.
dir.create("data", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

write.csv(kinetics, "data/simulated_enzyme_kinetics.csv", row.names = FALSE,
          fileEncoding = "UTF-8")
write.csv(parameter_estimates, "results/parameter_estimates.csv", row.names = FALSE,
          fileEncoding = "UTF-8")
# Cairo preserves the requested print resolution in the PNG file metadata.
ggsave("figures/michaelis_menten.png", kinetics_plot, device = grDevices::png,
       type = "cairo", width = 7, height = 4.3, units = "in", dpi = 300, bg = "white")
ggsave("figures/michaelis_menten.svg", kinetics_plot, device = svglite::svglite,
       width = 7, height = 4.3, units = "in", bg = "white")

model_summary <- capture.output({
  cat("SIMULATED DATA — Michaelis–Menten nonlinear least squares\n\n")
  cat("Dataset structure\n", paste(dataset_structure, collapse = "\n"), "\n\n", sep = "")
  cat("Missing values by column\n")
  print(missing_by_column)
  cat("\nNonfinite velocities:", nonfinite_count, "\n")
  cat("Duplicate concentration/replicate pairs:", duplicate_count, "\n")
  cat("Concentration and replicate design valid:", design_ok, "\n")
  cat("Negative velocities:", negative_count, "\n")
  cat("Signed velocities were retained as generated.\n")
  if (negative_count > 0) {
    print(kinetics[negative_rows, ], row.names = FALSE)
  }
  cat("\nOverall observed velocity (µmol/min)\n")
  print(velocity_summary)
  cat("Sample SD:", velocity_sd, "\n")
  cat("\nSummary by concentration\n")
  print(by_substrate, row.names = FALSE)
  cat("\nObserved-data starting estimates\n")
  print(c(vmax = start_vmax, km = start_km))
  cat("\nConvergence\n")
  print(fit$convInfo)
  cat("\nFitted model\n")
  print(summary(fit))
  cat("\nParameter estimates and 95% profile confidence intervals\n")
  print(parameter_estimates, row.names = FALSE)
  cat("\nResidual summary (µmol/min)\n")
  print(residual_summary)
  cat("RMSE (µmol/min):", rmse, "\n")
  cat("Residual/fitted Pearson correlation:", residual_fitted_correlation, "\n")
  cat("Residual SD at the lower and upper seven concentrations (µmol/min):",
      lower_residual_sd, "and", upper_residual_sd, "\n")
  cat("Largest absolute concentration mean residual (signed):", largest_mean_residual,
      "µmol/min at", largest_mean_residual_substrate, "mM\n")
  cat("\nSession information\n")
  print(sessionInfo())
})
writeLines(model_summary, "results/model_summary.txt", useBytes = TRUE)
