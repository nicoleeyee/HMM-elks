# ============================================================================
# Project starter: hidden Markov models for elk movement
# ============================================================================
#
# Needs: install.packages("moveHMM")

library(moveHMM)

# one row per GPS fix: elk ID, easting and northing (km), distance to water (m)
elk <- read.csv("https://tdruiz-stat5710.share.connect.posit.cloud/data/elk-tracks.csv")
table(elk$ID)

## ---------------------------------------------------------------------------
## 1. STEPS AND TURNING ANGLES
## ---------------------------------------------------------------------------

# step length (km) between consecutive fixes, turning angle (radians) between
# consecutive steps, computed within each elk
data <- prepData(elk, type = "UTM", coordNames = c("x", "y"))
head(data)

plot(data, compact = TRUE, ask = FALSE)        # tracks, steps, angles

## ---------------------------------------------------------------------------
## 2. A TWO-STATE MODEL
## ---------------------------------------------------------------------------

# given state j: step ~ gamma(mean mu_j, sd sigma_j), plus a point mass at
# zero for steps of length 0; angle ~ von Mises(mean m_j, concentration kappa_j)
step_par0  <- c(mu = c(0.1, 1), sigma = c(0.1, 1), zeromass = c(0.01, 0.001))
angle_par0 <- c(mean = c(pi, 0), kappa = c(1, 1))

m2 <- fitHMM(data = data, nbStates = 2,
             stepPar0 = step_par0, anglePar0 = angle_par0)
m2

## ---------------------------------------------------------------------------
## 3. INTERPRETING THE STATES
## ---------------------------------------------------------------------------

plot(m2, ask = FALSE, plotTracks = TRUE)       # fitted distributions, tracks by state

# transition matrix: the off-diagonal entry in row i is plogis(beta for i -> j)
b <- m2$mle$beta
Gamma <- matrix(c(1 - plogis(b[1]), plogis(b[1]),
                  plogis(b[2]), 1 - plogis(b[2])), 2, 2, byrow = TRUE)
Gamma

# long-run share of time in each state
e <- eigen(t(Gamma))
Re(e$vectors[, 1]) / sum(Re(e$vectors[, 1]))

# expected visit length, in fixes
1 / (1 - diag(Gamma))

# most likely state sequence
states <- viterbi(m2)
table(states) / length(states)
plotStates(m2, animals = "elk-115", ask = FALSE)

## ---------------------------------------------------------------------------
## EXTENSIONS
## ---------------------------------------------------------------------------

# (a) distance to water on the transition probabilities
# data$dist_water <- as.numeric(scale(data$dist_water))
# m2w <- fitHMM(data = data, nbStates = 2, stepPar0 = step_par0,
#               anglePar0 = angle_par0, formula = ~ dist_water)
# plotStationary(m2w)

# (b) three states
# step_par0_3  <- c(mu = c(0.1, 0.5, 3), sigma = c(0.05, 0.5, 1),
#                   zeromass = c(0.01, 0.001, 0.001))
# angle_par0_3 <- c(mean = c(pi, pi, 0), kappa = c(1, 1, 1))
# m3 <- fitHMM(data = data, nbStates = 3,
#              stepPar0 = step_par0_3, anglePar0 = angle_par0_3)
# AIC(m2, m3)

# (c) one elk at a time (drop the zero-mass parameters if an elk has no zero steps)
# d <- data[data$ID == "elk-115", ]
# p0 <- if (any(d$step == 0, na.rm = TRUE)) step_par0 else step_par0[1:4]
# m_115 <- fitHMM(data = d, nbStates = 2, stepPar0 = p0, anglePar0 = angle_par0)