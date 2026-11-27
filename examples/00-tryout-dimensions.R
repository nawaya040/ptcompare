# ptcompare tryout script: one, two and three variables in turn
#
# Purpose: to see in one pass what the default settings produce. Each dimension
# goes through the same steps (print -> summary -> regions -> plot), so the
# output can be compared across dimensions.
#
# How to use: open ptcompare.Rproj and run the file from the top with Ctrl+Enter.
# The Outline button at the top right (Ctrl+Shift+O) moves between sections.
# The back arrow in the Plots pane returns to earlier plots. The fits take about
# 1.1 seconds in total, and running the whole script takes about 10 seconds
# (8 plots).
#
# Points to look at (section 6 has a checklist):
#   whether the output is too long / whether the terms are clear / whether the
#   plots can be read without explanation.

# 0. Setup ---------------------------------------------------------------------
source("scripts/load-local.R")
packageVersion("ptcompare")
started <- proc.time()[[3]]

# 1. One variable: same mean and variance, different shape ---------------------
# Group 1 is standard normal; group 2 is a two-component mixture with mean 0 and
# variance 1. A comparison of means shows no difference here.
set.seed(101)
n <- 800L
sd_mix <- sqrt(1 - 0.9^2)
x1 <- rnorm(n)
y1 <- ifelse(runif(n) < 0.5, rnorm(n, -0.9, sd_mix), rnorm(n, 0.9, sd_mix))
c(mean_1 = mean(x1), mean_2 = mean(y1), sd_1 = sd(x1), sd_2 = sd(y1))

set.seed(102)
fit1 <- compare_pt(x1, y1)   # a numeric vector can be passed as it is (column name X1)
fit1                         # first, the posterior probability of an overall difference
summary(fit1)                # settings, computation report, divisions with the largest differences
regions(fit1, prob = 0.9, min_n = 30)

plot(fit1)                   # with one variable, the tree has thresholds on that variable only
plot(fit1, type = "regions") # with one variable, the two groups' distributions in a region are overlaid
# plot(fit1, type = "levels") is for two variables only and gives an error.

# 2. Two variables: a difference in part of the space only ---------------------
# In group 2, marker_B has a different distribution only in the subpopulation
# with marker_A < 0.35.
set.seed(201)
n <- 1000L
x2 <- cbind(marker_A = runif(n), marker_B = runif(n))
y2 <- cbind(marker_A = runif(n), marker_B = runif(n))
affected <- y2[, "marker_A"] < 0.35
y2[affected, "marker_B"] <- rbeta(sum(affected), 5, 1)

set.seed(202)
fit2 <- compare_pt(x2, y2)
fit2
summary(fit2)
regions(fit2, prob = 0.9, min_n = 40)

plot(fit2)
plot(fit2, type = "regions")  # with two variables, the box is the region itself
plot(fit2, type = "levels")   # two variables only: regions at each depth shaded by probability of a difference

# 3. Three variables: a difference only inside a three-dimensional box ---------
# In group 2, Z is shifted upward only where X < 0 and Y > 0.
set.seed(301)
n <- 900L
draw <- function(n) cbind(X = runif(n, -1, 1), Y = runif(n, -1, 1), Z = rnorm(n))
x3 <- draw(n)
y3 <- draw(n)
in_box <- y3[, "X"] < 0 & y3[, "Y"] > 0
y3[in_box, "Z"] <- y3[in_box, "Z"] + 1.6

set.seed(302)
fit3 <- compare_pt(x3, y3)
fit3
summary(fit3)
regions(fit3, prob = 0.9, min_n = 40)

plot(fit3)
plot(fit3, type = "regions")
# With three or more variables, the box shows the region as seen in the two
# variables drawn. Observations outside the region on the third variable stay
# grey even inside the box, so membership is read from the symbols, not the box.
# The planted difference (the shift in Z) can appear as a difference in the
# conditional probability of another variable (Y).

# 3b. Extracting the observations of the regions with the largest differences --
# regions() sorts by the posterior probability of a difference by default; it
# can also sort by effect size.
head(regions(fit3, prob = 0.5, rank_by = "effect"), 3)

top <- regions(fit3, prob = 0.9)$node_id[1]   # region with the largest difference
sub <- region_data(fit3, top)                 # its observations, with group labels
dim(sub)
head(sub)
table(sub$group)                              # matches n1/n2 in regions()

# region_rows() gives TRUE/FALSE per observation; use it to subset the original data.
rows <- region_rows(fit3, top)
summary(y3[rows[(nrow(x3) + 1):length(rows)], "Z"])  # Z for the group 2 observations in the region

# 4. Data with no difference, in three dimensions ------------------------------
set.seed(401)
null1 <- compare_pt(rnorm(600), rnorm(600))
null2 <- compare_pt(matrix(rnorm(2*600), ncol = 2), matrix(rnorm(2*600), ncol = 2))
null3 <- compare_pt(matrix(rnorm(3*600), ncol = 3), matrix(rnorm(3*600), ncol = 3))
round(c(d1 = null1$prob_difference,
        d2 = null2$prob_difference,
        d3 = null3$prob_difference), 4)
nrow(regions(null2, prob = 0.9))   # number of regions kept at the 0.9 threshold

# 5. Computational diagnostics -------------------------------------------------
plot(fit3, type = "diagnostics")   # ESS over the steps (dashed line = resampling threshold, red points = resampling)
diagnostics(fit3)[c("final_ess", "resamples", "elapsed_seconds")]

round(sapply(list(d1 = fit1, d2 = fit2, d3 = fit3),
             function(f) diagnostics(f)$elapsed_seconds), 2)
cat(sprintf("Whole script: %.1f seconds\n", proc.time()[[3]] - started))

# 6. Checklist ------------------------------------------------------------------
# Output:
#   - Is the amount of information in print(fit) and summary(fit) appropriate?
#     Is summary too long?
#   - Are "Final ESS" and "resampling steps" meaningful to users?
#   - Can the columns of regions() (effect, effect_abs, lower, upper,
#     prob_positive) be read without explanation? Are they too wide for the console?
# Plots:
#   - Tree plot: is the default max_depth = 3 appropriate? Is the legend sufficient?
#   - Region plots: is the default top = 9 too many? Can the one-variable overlay be read?
#   - With three or more variables, is it clear from the plot alone that the box
#     is a projection onto two variables?
# Error messages:
#   - Does the message from plot(fit1, type = "levels") say what to do next?
#   - The message when compare_pt receives data with NA (can be tried below).
# To try:
#   bad <- x2; bad[1, 1] <- NA; compare_pt(bad, y2)
