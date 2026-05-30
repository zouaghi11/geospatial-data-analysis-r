# =============================================================================
# Statistical Analysis for Geospatial & Environmental Data
# =============================================================================
# Author  : Amenallah Zouaghi
# Program : Geomatics Engineering, Manouba School of Engineering
# Date    : 2026
#
# Description:
#   This script applies statistical modelling techniques to geospatial and
#   environmental datasets. Methods covered include probability distribution
#   fitting (Pareto), weighted statistical analysis, portfolio risk metrics,
#   and exploratory data analysis with publication-quality visualisations.
#
# Relevance to Earth Observation:
#   Statistical modelling is fundamental to EO data analysis:
#   - Pareto / heavy-tail distributions model land cover patch size distributions
#   - Weighted averages are used in multi-temporal compositing of satellite data
#   - Risk/portfolio analysis frameworks apply directly to change detection
#     probability estimation and uncertainty quantification in EO products
#
# Sections:
#   1. Weighted statistical analysis
#   2. Pareto distribution fitting and simulation
#   3. Portfolio risk metrics
#   4. Visualisation and reporting
# =============================================================================

# --- Dependencies ------------------------------------------------------------
required_packages <- c("ggplot2", "dplyr", "tidyr", "scales", "gridExtra")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cran.r-project.org")
  }
  library(pkg, character.only = TRUE)
}

cat("=== Statistical Analysis for Geospatial Data ===\n\n")

# =============================================================================
# 1. WEIGHTED STATISTICAL ANALYSIS
# =============================================================================
# Weighted averages are used in remote sensing for:
#   - Multi-temporal compositing (weight by cloud cover, acquisition date)
#   - Sensor fusion (weight by spatial resolution or SNR)
#   - Interpolation of irregularly sampled spatial data

cat("--- Section 1: Weighted Statistical Analysis ---\n")

set.seed(42)
n <- 120

# Simulate reflectance measurements from multiple satellite passes
# (as would occur in a time-series compositing scenario)
reflectance_data <- data.frame(
  observation    = 1:n,
  reflectance    = rnorm(n, mean = 0.35, sd = 0.08),   # NIR reflectance values
  cloud_cover    = runif(n, 0, 1),                       # 0 = clear, 1 = fully cloudy
  acquisition_day = sample(1:365, n, replace = TRUE)
)

# Weight inversely proportional to cloud cover (clearer = higher weight)
reflectance_data$weight <- (1 - reflectance_data$cloud_cover)^2

# Weighted mean and variance
weighted_mean <- with(reflectance_data,
  sum(reflectance * weight) / sum(weight)
)

weighted_var <- with(reflectance_data, {
  w <- weight / sum(weight)
  sum(w * (reflectance - weighted_mean)^2)
})

weighted_sd <- sqrt(weighted_var)

simple_mean <- mean(reflectance_data$reflectance)

cat(sprintf("  Simple mean reflectance   : %.4f\n", simple_mean))
cat(sprintf("  Weighted mean reflectance : %.4f  (cloud-weighted composite)\n", weighted_mean))
cat(sprintf("  Weighted std deviation    : %.4f\n", weighted_sd))
cat(sprintf("  Bias from ignoring clouds : %.4f\n\n", weighted_mean - simple_mean))


# =============================================================================
# 2. PARETO DISTRIBUTION — FITTING & SIMULATION
# =============================================================================
# Pareto distributions appear in geospatial analysis when studying:
#   - Land cover patch size distributions (few large patches, many small)
#   - Precipitation event magnitude distributions
#   - Urban area growth patterns

cat("--- Section 2: Pareto Distribution Analysis ---\n")

# Pareto parameters
alpha_true <- 2.5    # Shape parameter (tail heaviness)
x_min      <- 1.0    # Scale parameter (minimum value)

# Simulate Pareto-distributed data using inverse CDF method
# X = x_min / U^(1/alpha),  U ~ Uniform(0,1)
n_pareto <- 1000
u        <- runif(n_pareto)
pareto_sample <- x_min / (u ^ (1 / alpha_true))

# Method of Moments estimator for alpha
# E[X] = alpha * x_min / (alpha - 1)  =>  alpha_hat = mean / (mean - x_min)
sample_mean  <- mean(pareto_sample)
alpha_hat_mm <- sample_mean / (sample_mean - x_min)

# Maximum Likelihood Estimator for alpha
# alpha_MLE = n / sum(log(x_i / x_min))
alpha_hat_mle <- n_pareto / sum(log(pareto_sample / x_min))

cat(sprintf("  True alpha               : %.3f\n", alpha_true))
cat(sprintf("  MOM estimate of alpha    : %.3f\n", alpha_hat_mm))
cat(sprintf("  MLE estimate of alpha    : %.3f\n", alpha_hat_mle))
cat(sprintf("  Theoretical mean         : %.4f\n", alpha_true * x_min / (alpha_true - 1)))
cat(sprintf("  Sample mean              : %.4f\n\n", sample_mean))

# Pareto CDF for plotting
x_range <- seq(x_min, quantile(pareto_sample, 0.98), length.out = 500)
pareto_cdf_theoretical <- 1 - (x_min / x_range)^alpha_true
pareto_cdf_estimated   <- 1 - (x_min / x_range)^alpha_hat_mle


# =============================================================================
# 3. PORTFOLIO RISK METRICS
# =============================================================================
# In an EO context, "portfolio analysis" maps to multi-asset monitoring:
# treating a set of land parcels or sensor observations as a portfolio,
# and quantifying aggregate risk (variance, VaR) of classification error.

cat("--- Section 3: Risk & Portfolio Metrics ---\n")

set.seed(123)
n_assets <- 8

# Simulate annual change detection scores for 8 monitored land parcels
# (analogous to return rates in a financial portfolio)
asset_names <- paste0("Parcel_", LETTERS[1:n_assets])
change_scores <- matrix(
  rnorm(n_assets * 60, mean = 0.03, sd = 0.15),
  nrow = 60, ncol = n_assets,
  dimnames = list(NULL, asset_names)
)

# Equal weights
weights <- rep(1/n_assets, n_assets)

# Portfolio metrics
asset_means <- colMeans(change_scores)
asset_sds   <- apply(change_scores, 2, sd)
cov_matrix  <- cov(change_scores)

portfolio_mean <- sum(weights * asset_means)
portfolio_var  <- as.numeric(t(weights) %*% cov_matrix %*% weights)
portfolio_sd   <- sqrt(portfolio_var)

# Value at Risk (95% confidence) — lower tail of portfolio distribution
VaR_95 <- portfolio_mean - 1.645 * portfolio_sd

cat(sprintf("  Portfolio expected change : %.4f\n", portfolio_mean))
cat(sprintf("  Portfolio std deviation   : %.4f\n", portfolio_sd))
cat(sprintf("  95%% Value at Risk         : %.4f\n\n", VaR_95))

# Sharpe-equivalent ratio (mean / sd — signal-to-noise for EO monitoring)
sharpe <- portfolio_mean / portfolio_sd
cat(sprintf("  Signal-to-noise ratio     : %.4f\n\n", sharpe))

asset_summary <- data.frame(
  Asset  = asset_names,
  Mean   = round(asset_means, 4),
  SD     = round(asset_sds,   4),
  Weight = weights
)
print(asset_summary)
cat("\n")


# =============================================================================
# 4. VISUALISATION
# =============================================================================

cat("--- Section 4: Generating plots ---\n")

# --- Plot 1: Weighted vs unweighted reflectance distribution ---
p1 <- ggplot(reflectance_data, aes(x = reflectance)) +
  geom_histogram(aes(y = after_stat(density), fill = "Unweighted"),
                 bins = 30, alpha = 0.6, colour = "white") +
  geom_density(aes(weight = weight / sum(weight), colour = "Weighted"),
               linewidth = 1.1) +
  geom_vline(xintercept = simple_mean,   linetype = "dashed",
             colour = "#e74c3c", linewidth = 0.9) +
  geom_vline(xintercept = weighted_mean, linetype = "solid",
             colour = "#2c3e50", linewidth = 0.9) +
  scale_fill_manual(values  = c("Unweighted" = "#3498db")) +
  scale_colour_manual(values = c("Weighted"  = "#2c3e50")) +
  labs(title    = "Cloud-Weighted Reflectance Compositing",
       subtitle = "Red dashed = simple mean | Black solid = cloud-weighted mean",
       x = "NIR Reflectance", y = "Density",
       fill = NULL, colour = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

# --- Plot 2: Pareto distribution fit ---
pareto_df <- data.frame(x = x_range,
                        theoretical = pareto_cdf_theoretical,
                        estimated   = pareto_cdf_estimated)
pareto_long <- tidyr::pivot_longer(pareto_df, -x,
                                    names_to = "type", values_to = "cdf")

p2 <- ggplot(pareto_long, aes(x = x, y = cdf, colour = type)) +
  geom_line(linewidth = 1.1) +
  scale_colour_manual(values = c("theoretical" = "#e74c3c",
                                  "estimated"   = "#2c3e50"),
                      labels = c(sprintf("True (α=%.2f)", alpha_true),
                                 sprintf("MLE  (α=%.2f)", alpha_hat_mle))) +
  labs(title    = "Pareto Distribution — CDF Fit",
       subtitle = "True vs MLE-estimated cumulative distribution",
       x = "x", y = "F(x)", colour = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top")

# --- Plot 3: Asset-level mean and SD ---
p3 <- ggplot(asset_summary, aes(x = reorder(Asset, Mean))) +
  geom_col(aes(y = Mean), fill = "#3498db", alpha = 0.8, width = 0.6) +
  geom_errorbar(aes(ymin = Mean - SD, ymax = Mean + SD),
                width = 0.25, colour = "#2c3e50", linewidth = 0.8) +
  geom_hline(yintercept = portfolio_mean, linetype = "dashed",
             colour = "#e74c3c", linewidth = 0.9) +
  coord_flip() +
  labs(title    = "Per-Parcel Change Score (Mean ± SD)",
       subtitle = "Red dashed = portfolio mean",
       x = NULL, y = "Change Score") +
  theme_minimal(base_size = 11)

# --- Plot 4: Pareto sample histogram with theoretical density ---
pareto_plot_df <- data.frame(x = pareto_sample[pareto_sample < quantile(pareto_sample, 0.97)])
x_dens <- seq(x_min, max(pareto_plot_df$x), length.out = 300)
theoretical_pdf <- (alpha_true / x_min) * (x_min / x_dens)^(alpha_true + 1)
dens_df <- data.frame(x = x_dens, pdf = theoretical_pdf)

p4 <- ggplot(pareto_plot_df, aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40,
                 fill = "#9b59b6", alpha = 0.65, colour = "white") +
  geom_line(data = dens_df, aes(x = x, y = pdf),
            colour = "#e74c3c", linewidth = 1.2) +
  labs(title    = "Pareto Sample vs Theoretical PDF",
       subtitle = sprintf("n=%d, α=%.2f — red line = true density", n_pareto, alpha_true),
       x = "x", y = "Density") +
  theme_minimal(base_size = 11)

# Combine and save
combined <- gridExtra::grid.arrange(p1, p2, p3, p4, ncol = 2,
  top = grid::textGrob(
    "Statistical Analysis for Geospatial Data — Geomatics Engineering",
    gp = grid::gpar(fontsize = 13, fontface = "bold")
  )
)

ggsave("statistical_analysis_results.png", combined,
       width = 14, height = 10, dpi = 150)

cat("[INFO] Plot saved → statistical_analysis_results.png\n")
cat("\n=== Analysis complete ===\n")
