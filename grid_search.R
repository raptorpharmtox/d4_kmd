library(dplyr) # data wrangling

library(zeallot) # multi-assignment
# Visualization:
library(ggplot2)
library(hrbrthemes)
theme_set(theme_ipsum_rc(
  base_size = 14, subtitle_size = 16, axis_title_size = 12
))

library(ggpubr)

set.seed(19530727)

kmd_kneedle <- function(vmax, km, max_conc){
  y_0 <- 0
  y_max_conc <- (vmax * max_conc) / (km + max_conc)
  
  slope <- (y_max_conc - 0) / (max_conc - 0.0)
  
  y_hats <- NULL
  rates <- NULL
  for(i in seq(1, max_conc+1, 1)){
    rate = (vmax * i) / (km + i)
    rates[i] <- rate
  }
  
  rate_distance <- NULL
  
  max_rate_distance <- 0.0
  max_rate_distance_coord <- 0
  
  for(i in seq(1, max_conc+1, 1)){
    y_hat <- slope * i
    y_hats[i] <- (y_hat)
    dist_numerator <- abs((rates[max_conc - 1] - 0) * i - (max_conc - 0) * rates[i] + (max_conc * 0) - (rates[max_conc-1] * 0))
    dist_denominator <- sqrt((rates[max_conc - 1] - 0)^2 + (max_conc - 0)^2)
    rate_dist <- dist_numerator / dist_denominator
    if(rate_dist > max_rate_distance){
      max_rate_distance <- rate_dist
      max_rate_distance_coord <- i
    }
    rate_distance[i] <- (rate_dist)
  }
  
  rates_rotated <- NULL
  y1_hats <- NULL
  
  for(i in seq(1, max_conc+1, 1)){
    rate <- (vmax * i) / (km + i) - (slope * i)
    rates_rotated[i] <- (rate)
    y1_hats[i] <- ((slope * i) - (slope * i))
  }
  
  #     if(plot == True):
  #         fig, ax = plt.subplots(dpi=120)
  #         plt.plot(np.arange(0, max_conc, 1), rates, color='k', alpha=0.5)
  #         plt.plot()
  #         plt.legend()
  #         plt.xlabel('[Substrate]')
  #         plt.ylabel('rate')
  #         plt.axvline(max_rate_distance_coord)
  #         plt.show()   
  
  return(max_rate_distance_coord)
  
}

kmd_kneedle(1.5, 1.9, 9*1.9)

# Grid Search
library(NMOF)
testFun <- function(x){
  y0 <- 0.88
  y1 <- y0 - ((x[1L] * y0)/(x[2L] + y0))
  y2 <- y1 - ((x[1L] * y1)/(x[2L] + y1))
  y3 <- y2 - ((x[1L] * y2)/(x[2L] + y2))
  y4 <- y3 - ((x[1L] * y3)/(x[2L] + y3))
  obs <- c(0.88, 0.41, 0.13, 0.053, 0.043)
  numerator <- sum((y0 - obs[1])^2, (y1 - obs[2])^2, (y2 - obs[3])^2,
                   (y3 - obs[4])^2, (y4 - obs[5])^2)
  rmse <- sqrt(numerator / 5)
  return(rmse)
}


sol <- gridSearch(testFun, levels = list(vmax = seq(1, 3, 0.1), km = seq(1, 3, 0.1)))
sol$minfun
sol$minlevels

testFun3 <- function(x, obs, sd){
  mich_ment <- function(t, y, params){
    dy = -((params["vmax"] * y) / (params["km"] + y))
    return(list(dy))
  }
  
  times <- c(0, 2, 6, 12, 24)
  c(vmax, km, y0, sigma, n) %<-% c(x[1L], x[2L], obs[1], sd, length(times))
  
  mm_rate <- deSolve::ode(
    y0, times, mich_ment,
    parms = c("vmax" = vmax, "km" = km)
  ) %>%
    as.data.frame %>%
    setNames(c("time", "y"))
  #setNames(c("time", "y")) %>%
  #mutate(y_obs = y + rnorm(n, 0, sigma))
  numerator <- sum((mm_rate$y[1] - obs[1])^2, (mm_rate$y[2] - obs[2])^2, (mm_rate$y[3] - obs[3])^2,
                   (mm_rate$y[4] - obs[4])^2, (mm_rate$y[5] - obs[5])^2)
  rmse <- sqrt(numerator / 5)
  
}


testFun2 <- function(x, obs){
  y0 <- obs[1]
  y1 <- y0 - ((x[1L] * y0)/(x[2L] + y0))
  y2 <- y1 - ((x[1L] * y1)/(x[2L] + y1))
  y3 <- y2 - ((x[1L] * y2)/(x[2L] + y2))
  y4 <- y3 - ((x[1L] * y3)/(x[2L] + y3))
  #obs <- c(0.88, 0.41, 0.13, 0.053, 0.043)
  numerator <- sum((y0 - obs[1])^2, (y1 - obs[2])^2, (y2 - obs[3])^2,
                   (y3 - obs[4])^2, (y4 - obs[5])^2)
  rmse <- sqrt(numerator / 5)
  return(rmse)
}

y_obs <- c(0.88, 0.41, 0.13, 0.053, 0.043)

sol2 <- gridSearch(testFun3, levels = list(vmax = seq(0.1, 3, 0.1), km = seq(0.1, 3, 0.1)), y_obs, 0.13)

sol2$minlevels

## Okay, so the grid search works!
## Now I'm going to do a Monte Carlo simulation and get sounds bounds on the vmax and km.
## This will be for 75ppm

ppm_75_0_pred <- rnorm(10000, 0.88, 0.13)
ppm_75_2_pred <- rnorm(10000, 0.41, 0.11)
ppm_75_6_pred <- rnorm(10000, 0.12, 0.06)
ppm_75_12_pred <- rnorm(10000, 0.05, 0.02)
ppm_75_24_pred <- rnorm(10000, 0.04, 0.02)

kms <- NULL
vmaxes <- NULL

for(i in 1:100){
  y_obs <- c(ppm_75_0_pred[i], ppm_75_2_pred[i], ppm_75_6_pred[i], ppm_75_12_pred[i], ppm_75_24_pred[i])
  pred_km_vmax <- gridSearch(testFun3, levels = list(vmax = seq(0.1, 3, 0.1), km = seq(0.1, 3, 0.1)), y_obs, sd = 0.13)
  kms[i] <- pred_km_vmax$minlevels[[2]]
  vmaxes[i] <- pred_km_vmax$minlevels[[1]]
}

median(vmaxes)
median(kms)

quantile(kms, c(0.25, 0.50, 0.75))
quantile(vmaxes, c(0.25, 0.50, 0.75))

kmd_kneedle(1.2, 2.9, 9*2.9)
kmd_kneedle(1.2, 2.9, 19*2.9)

mich_ment <- function(t, y, params){
  dy = -((params["vmax"] * y) / (params["km"] + y))
  return(list(dy))
}

times <- c(0, 2, 6, 12, 24)
c(vmax, km, y0, sigma, n) %<-% c(median(vmaxes), median(kms), 0.88, 0.13, length(times))

mm_rate <- deSolve::ode(
  y0, times, mich_ment,
  parms = c("vmax" = vmax, "km" = km)
) %>%
  as.data.frame %>%
  setNames(c("time", "y"))
#setNames(c("time", "y")) %>%
#mutate(y_obs = y + rnorm(n, 0, sigma))

ggplot(mm_rate, aes(x=time)) +
  geom_line(aes(y=y), color="blue") +
  geom_point(data=data.frame(x = c(0, 2, 6, 12, 24), y = c(0.88, 0.41, 0.12, 0.05, 0.04)), aes(x, y))

png("figure1_grid.png", width = 6, height = 6, units = "in", res=600)
ggplot(mm_rate, aes(x=time)) +
  geom_line(aes(y=y), color="blue") +
  geom_point(data=data.frame(x = c(0, 2, 6, 12, 24), y = c(0.88, 0.41, 0.12, 0.05, 0.04)), aes(x, y)) +
  ylab("D4 Blood Concentration (ug/g blood)") +
  xlab("Time (hrs)")
dev.off()

numerator <- sum((mm_rate$y[1] - y_obs[1])^2, (mm_rate$y[2] - y_obs[2])^2, (mm_rate$y[3] - y_obs[3])^2,
                 (mm_rate$y[4] - y_obs[4])^2, (mm_rate$y[5] - y_obs[5])^2)
rmse <- sqrt(numerator / 5)

rmse

quantile(kms, c(0.025, 0.25, 0.50, 0.75, 0.975))
quantile(vmaxes, c(0.025, 0.25, 0.50, 0.75, 0.975))

## 90% of vmax
kmd_kneedle(median(vmaxes), median(kms), 9*median(kms))
kmd_kneedle(0.675, 1.275, 9*1.275)
kmd_kneedle(1.5, 2.9, 9*3.0)

## Spaghetti plots

mich_ment <- function(t, y, params){
  dy = -((params["vmax"] * y) / (params["km"] + y))
  return(list(dy))
}

times <- c(0, 2, 6, 12, 24)

mm_ppm_75 <- NULL

for(i in 1:100){
  c(vmax, km, y0, sigma, n) %<-% c(vmaxes[i], kms[i], ppm_75_0_pred[i], 0.13, length(times))
  mm_ppm_75_a <- deSolve::ode(
    y0, times, mich_ment,
    parms = c("vmax" = vmax, "km" = km)
  ) %>%
    as.data.frame %>%
    # setNames(c("time", "y"))
    setNames(c("time", "y")) %>%
    mutate(run = rep(i, length(times)))
  mm_ppm_75 <- rbind(mm_ppm_75, mm_ppm_75_a)
}

mean_line <- mm_ppm_75 %>%
  group_by(time) %>%
  summarize(mean_line_y = mean(y))

mean_line

ggplot(mm_ppm_75, aes(x=time)) +
  geom_line(aes(y=y, group=run)) +
  geom_line(data = mean_line, aes(x = time, y = mean_line_y), size = 1, color = "#FFAF04") +
  geom_point(data=data.frame(x = c(0, 2, 6, 12, 24), y = c(0.88, 0.41, 0.12, 0.05, 0.04)), aes(x, y))

png("figure2_grid.png", width = 6, height = 6, units = "in", res=600)
ggplot(mm_ppm_75, aes(x=time)) +
  geom_line(aes(y=y, group=run)) +
  geom_line(data = mean_line, aes(x = time, y = mean_line_y), size = 1, color = "#FFAF04") +
  geom_point(data=data.frame(x = c(0, 2, 6, 12, 24), y = c(0.88, 0.41, 0.12, 0.05, 0.04)), aes(x, y)) +
  ylab("D4 Blood Concentration (ug/g blood)") +
  xlab("Time (hrs)")
dev.off()


########
#
# Now to do the sigmoid transform of the Michaelis-Menten Curve
# Find the inflection point
# Label the inflection point and KMD range
########
vel <- ((median(vmaxes) * seq(0.01, 1000, 0.1))/(median(kms) + seq(0.01, 1000, 0.1)))
vel_plotting <- data.frame(conc = seq(0.01, 1000, 0.1), vel = vel)

vel_spline <- splinefun(x = seq(0.01, 1000, 0.1), y = vel)
which(vel_spline(1:1000, deriv = 2) > 0)
spline_concs <- seq(0.01, 1000, 0.1)
spline_concs[which(vel_spline(1:5000, deriv = 2) > 0)[1]]
vel[666]

ggplot(vel_plotting, aes(x = conc, y = vel)) +
  geom_point() +
  scale_x_continuous(trans="log10")



for(i in 1:300){
  vel[i] <- ((median(vmaxes) * i)/(median(kms) + i))
  
}



#######
## Hold Out Data from 150ppm
#######
y_150_obs <- c(2.07, 0.94, 0.34, 0.13, 0.11)

mich_ment <- function(t, y, params){
  dy = -((params["vmax"] * y) / (params["km"] + y))
  return(list(dy))
}

times <- c(0, 2, 6, 12, 24)
c(vmax, km, y0, sigma, n) %<-% c(median(vmaxes), median(kms), 2.07, 0.13, length(times))

mm_rate <- deSolve::ode(
  y0, times, mich_ment,
  parms = c("vmax" = vmax, "km" = km)
) %>%
  as.data.frame %>%
  setNames(c("time", "y"))
#setNames(c("time", "y")) %>%
#mutate(y_obs = y + rnorm(n, 0, sigma))

numerator <- sum((mm_rate$y[1] - y_150_obs[1])^2, (mm_rate$y[2] - y_150_obs[2])^2, (mm_rate$y[3] - y_150_obs[3])^2,
                 (mm_rate$y[4] - y_150_obs[4])^2, (mm_rate$y[5] - y_150_obs[5])^2)
rmse <- sqrt(numerator / 5)

rmse



ggplot(mm_rate, aes(x=time)) +
  geom_line(aes(y=y), color="blue") +
  #geom_point(data=data.frame(x = c(0, 2, 6, 12, 24), y = c(0.88, 0.41, 0.12, 0.05, 0.04)), aes(x, y))
  geom_point(data=data.frame(x = c(0, 2, 6, 12, 24), y = y_150_obs), aes(x, y))

png("figure3_grid.png", width = 6, height = 6, units = "in", res=600)
ggplot(mm_rate, aes(x=time)) +
  geom_line(aes(y=y), color="blue") +
  #geom_point(data=data.frame(x = c(0, 2, 6, 12, 24), y = c(0.88, 0.41, 0.12, 0.05, 0.04)), aes(x, y))
  geom_point(data=data.frame(x = c(0, 2, 6, 12, 24), y = y_150_obs), aes(x, y)) +
  ylab("D4 Blood Concentration (ug/g blood)") +
  xlab("Time (hrs)")
dev.off()
