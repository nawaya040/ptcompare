# ptcompare tryout script
#
# How to use: open ptcompare.Rproj in RStudio, open this file, and run it line
# by line (or a selected range) with Ctrl+Enter.
# The "Outline" button at the top right (or Ctrl+Shift+O) moves between sections.
# Each section finishes in a few seconds to a little over ten seconds.

# 0. Setup ---------------------------------------------------------------------
# After changing the package source, run Session > Restart R and then
# source("scripts/install-local.R") once.
source("scripts/load-local.R")
packageVersion("ptcompare")

# 1. First run: two variables, with a difference in part of the space only ------
set.seed(1)
n <- 500
x <- data.frame(age = runif(n, 20, 80), score = rnorm(n, 50, 10))
y <- data.frame(age = runif(n, 20, 80), score = rnorm(n, 50, 10))
# In group 2, score is higher only for people with age < 40
young <- y$age < 40
y$score[young] <- y$score[young] + 12

set.seed(2)
fit <- compare_pt(x, y)
fit                # posterior probability of an overall difference, and more
summary(fit)       # divisions with the largest local differences
plot(fit)          # representative tree (blue: group 1 more likely in the left part; brown: group 2)

# 2. Finding where the groups differ ---------------------------------------------
reg <- regions(fit, prob = 0.9, min_n = 30)
reg[, c("node_id", "condition", "variable", "threshold", "n1", "n2",
        "prob_difference", "effect", "lower", "upper")]
# Inside the region given by condition, each row compares between the groups the
# probability of falling on the "variable <= threshold" side.
# effect is the log odds ratio, group 1 versus group 2 (positive: group 1 is more
# likely to be in the left part).

# Region plots: the box is the region and the dashed line is the threshold.
# Observations inside the box are drawn with one symbol per group (blue squares =
# group 1, brown triangles = group 2); observations outside the box are grey.
plot(fit, type = "regions", node = reg$node_id[1])   # the most probable region, as one large panel
plot(fit, type = "regions", node = reg$node_id[1:2]) # selected regions side by side

# Regions with the largest differences side by side (the layout of Figure 14 in
# the supplement of the paper). By default, regions with at least 50
# observations of each group are chosen in order of the posterior probability
# of a difference (prob_difference).
plot(fit, type = "regions")
plot(fit, type = "regions", top = 4, min_n = 100)
# To choose them in order of effect size (effect_abs)
plot(fit, type = "regions", rank_by = "effect")

# Two variables only: the regions at each tree depth, shaded by their probability
# of a difference (the layout of Figure 7 in Soriano and Ma, 2017)
plot(fit, type = "levels")

# 3. Data with no difference ---------------------------------------------------
set.seed(3)
x0 <- data.frame(age = runif(n, 20, 80), score = rnorm(n, 50, 10))
y0 <- data.frame(age = runif(n, 20, 80), score = rnorm(n, 50, 10))
set.seed(4)
fit0 <- compare_pt(x0, y0)
fit0$prob_difference
regions(fit0, prob = 0.9)

# 4. A real data example: two iris species compared on four variables ----------
two <- droplevels(subset(iris, Species != "setosa"))
set.seed(5)
fit_iris <- compare_pt(two[, 1:4], group = two$Species)
summary(fit_iris)
plot(fit_iris)
plot(fit_iris, type = "regions", min_n = 5)

# 5. Changing the settings -----------------------------------------------------
# Computational settings (accuracy of the approximation): pt_control()
pt_control()
# Settings of the statistical model: pt_prior()
pt_prior()

# More particles (takes longer, and makes the Monte Carlo approximation more accurate)
set.seed(6)
fit_big <- compare_pt(x, y, control = pt_control(particles = 1024))
c(default = fit$prob_difference, particles_1024 = fit_big$prob_difference)

# Use the coordinates of the paper (each variable mapped linearly onto the unit interval)
set.seed(7)
fit_range <- compare_pt(x, y, transform = "range")
summary(fit_range)

# Without the midpoint spike (Appendix A of the paper), and with standard
# resampling (kappa = 1)
set.seed(8)
fit_alt <- compare_pt(x, y, prior = pt_prior(midpoint_spike = FALSE),
                      control = pt_control(resample_power = 1))
fit_alt$prob_difference

# 6. Computational diagnostics -------------------------------------------------
d <- diagnostics(fit)
d$final_ess          # effective sample size at the end
d$elapsed_seconds    # computing time in seconds
plot(fit, type = "diagnostics")

# 7. Trying your own data ------------------------------------------------------
# The two groups as separate matrices or data frames (same column names in the same order):
#   fit_my <- compare_pt(data_group1, data_group2)
# One data frame with a group label (two distinct values):
#   fit_my <- compare_pt(mydata[, c("var1", "var2", "var3")], group = mydata$group)
# Looking at the results:
#   summary(fit_my); regions(fit_my, prob = 0.9); plot(fit_my); plot(fit_my, type = "regions")
# Remove rows with missing values (NA) beforehand.
