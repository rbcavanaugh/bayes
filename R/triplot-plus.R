library(correlation)
library(ggplot2)

set.seed(5)
n <- 25
true_rho <- 0.6
x <- rnorm(n)
y <- true_rho * x + sqrt(1 - true_rho^2) * rnorm(n)
df <- data.frame(x, y)

res <- correlation(df, bayesian = TRUE)
print(res)

# posterior draws
library(BayesFactor)
bf <- correlationBF(x, y, rscale = "medium.narrow")

# and for the prior draws line, match it:
rscale <- 1/sqrt(27)
r_prior <- 2 * rbeta(10000, 1/rscale, 1/rscale) - 1
post <- posterior(bf, iterations = 10000)
post_rho <- as.data.frame(post)$rho


# "likelihood" via simple normal approx on Fisher z of observed r
z_r <- atanh(cor(x, y))
se_z <- 1 / sqrt(n - 3)
z_draws <- rnorm(10000, z_r, se_z)
r_likelihood <- tanh(z_draws)

plot_df <- data.frame(
  rho = c(r_prior, r_likelihood, post_rho),
  dist = rep(c("Prior", "Likelihood", "Posterior"), each = 10000)
)
plot_df$dist <- factor(plot_df$dist, levels = c("Prior", "Likelihood", "Posterior"))

ggplot(plot_df, aes(x = rho, fill = dist, color = dist)) +
  geom_density(alpha = 0.4, adjust = 2) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = expression(rho), y = "Density", fill = NULL, color = NULL,
       title = "Prior, Likelihood, and Posterior for a Correlation") +
  theme_minimal()

# CI, ROPE, pd on posterior
library(bayestestR)
ci(post_rho)
rope(post_rho, range = c(-0.1, 0.1))
p_direction(post_rho)


library(bayestestR)
library(ggplot2)

# --- stats ---
hdi_vals  <- hdi(post_rho, ci = 0.95)
hdi_low   <- hdi_vals[,1]
hdi_high  <- hdi_vals[,2]

rope_low  <- -0.1
rope_high <- 0.1

median_post <- median(post_rho)

pd_val       <- p_direction(post_rho)
pd_direction <- if (mean(post_rho > 0) >= 0.5) 1 else -1

# --- density + heights ---
post_dens <- density(post_rho, adjust = 1.5)
dens_fun  <- approxfun(post_dens$x, post_dens$y)

y_max  <- max(post_dens$y) * 1.15   # overall ceiling for the plot
y_hdi  <- dens_fun(hdi_low)         # ~ equal to dens_fun(hdi_high), HDI is flat by construction
y_pd   <- y_max * 0.95              # fixed height for the pd arrow, below the HDI arrow
arrow_end <- pd_direction * (max(abs(plot_df$rho)) * 1)
pd_xend <- max(post_dens$x[post_dens$y >= 0.025])
# --- plot ---

p <- ggplot(plot_df, aes(x = rho, fill = dist, color = dist)) +
  geom_density(alpha = 0.4, adjust = 1.5) +
  
  # ROPE band (background shading, drawn first)
  annotate("rect", xmin = rope_low, xmax = rope_high, ymin = 0, ymax = y_max,
           fill = "grey50", alpha = 0.35) +
  
  # dashed line at 0, dotted lines at HDI bounds
  geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
  geom_vline(xintercept = c(hdi_low, hdi_high), linetype = "dashed", color = "grey20", alpha = 0.6) +
  
  # 95% HDI arrow, sitting on the posterior curve
  annotate("segment", x = hdi_low, xend = hdi_high, y = y_hdi-0.05, yend = y_hdi-0.05,
           arrow = arrow(ends = "both", length = unit(0.2, "cm")), color = "black", size = 1.1) +
  annotate("label", x = (hdi_low + hdi_high) / 2, y = y_hdi + y_max * 0.005,
           label = paste0("95% CrI [", round(hdi_low, 2), ", ", round(hdi_high, 2), "]"),
           size = 4, fill = "white", color = "black", label.size = 0.3) +
  
  # pd arrow, from 0 toward majority direction
  annotate("segment", x = 0, xend = pd_xend + 0.02, y = -0.01, yend = -0.01,
           arrow = arrow(ends = "last", length = unit(0.2, "cm")), color = "black", size = 1.1) +
  annotate("label", x = arrow_end-0.5, y = 0.05,
           label = paste0("pd = ", round(pd_val$pd * 100, 1), "%"),
           hjust = if (pd_direction == 1) 0 else 1, size = 4, fill = "white", color = "black", label.size = 0.3) +
  
  # rope
  annotate("segment", x = rope_low, xend = rope_high, y = 2, yend = 2,
           arrow = arrow(ends = "both", length = unit(0.2, "cm")), color = "black", size = 1.1) +
  annotate("label", x = (rope_low + rope_high) / 2, y = 2.08, label = "ROPE [-0.1, -0.1]",
           size = 4, fill = "white", color = "black", label.size = 0.3) +
  
  annotate("point", x = median_post, y = dens_fun(median_post),
           shape = 21, fill = "black", color = "white", size = 3, stroke = 1) +
  annotate("label", x = median_post, y = 2.7,
           label = "Median",
           size = 4, fill = "white", color = "black", label.size = 0.3) +
  
  labs(x = expression(rho), y = "Density", fill = NULL, color = NULL,
       title = "Prior, Likelihood, and Posterior for a Correlation") +
  lims(x = c(-1, 1)) +
  theme_minimal() + 
  theme(legend.position = "bottom")


caption_text <- str_wrap(
  paste(
    "Three distributions are shown: the prior reflects the assumed distribution for the correlation before seeing the data. In this case it is a prior that includes some skepticism about correlations bigger than 0.6 or 0.7;",
    "the likelihood reflects what the data alone suggest; and the posterior combines the two into an updated estimate,",
    "used for all summary statistics below.", "Because the sample size in this example is small (n = 25) and the data are far more extreme than the prior, the posterior distribution falls in the middle ground between them.",
    "The single black dot is at the median of the posterior distribution, representing one measure of central tendency for the estimated correlation",
    "The horizontal arrow marks the 95% Credible Interval (HDI); there is a 95% probability that the effect falls within these bounds.",
    "The shaded band marks the Region of Practical Equivalence (ROPE), values considered negligible or effectively zero (here values +/- 0.1 of zero).",
    "The one sided arrow pointing to the right from zero reflects the probability of direction (pd), the percentage of posterior distribution falls on the positive",
    "or negative side of zero, indicating the probability that the effect is greater than zero."
  ),
  width = 150
)

p <- p +
  labs(caption = caption_text) +
  theme(plot.caption = element_text(hjust = 0, size = 11))
p

