library(dplyr) # data wrangling
library(rstan) # inference

options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)

library(zeallot) # multi-assignment
# Visualization:
library(ggplot2)
library(hrbrthemes)
theme_set(theme_ipsum_rc(
  base_size = 14, subtitle_size = 16, axis_title_size = 12
))

library(ggpubr)

set.seed(19530727)

pk_data <- read.table("../data_from_appendices/d4_blood_data_for_kmd.txt", sep="\t", header=TRUE)
pk_data

ppm_75 <- filter(pk_data, dose_ppm == 75)
ppm_75

mean_sd_stan_0hrs_75ppm <- "
data {
  int<lower=0> J;          // number of animals 
  real y[J];               // estimated treatment effects 
}
parameters {
  real<lower = 0> mu;
  // vector[J] theta;
  // real<lower = 0> tau;
  real<lower = 0> sigma;
}
model {
  mu ~ normal(0.90, 0.2);
  sigma ~ cauchy(0, 10);
  // tau ~ cauchy(0, 10);
  // theta ~ normal(mu, tau);
  // y ~ normal(theta, sigma);
  y ~ normal(mu, sigma);
}
"

mean_sd_stan_0hrs_75ppm_model <- stan_model(model_code = mean_sd_stan_0hrs_75ppm)

ppm_75_0hrs <- filter(ppm_75, time == 0)

ppm_75_0hrs_data <- list(
  J = 7,
  y = ppm_75_0hrs$d4_blood_conc_ug_per_g_blood
)

ppm_75_0hrs_fit <- sampling(
  mean_sd_stan_0hrs_75ppm_model,
  data = ppm_75_0hrs_data,
  warmup = 30000,
  iter= 35000,
  seed = 42L,
  chain = 3,
  control = list(adapt_delta = 0.995,
                 max_treedepth = 20)
)

print(ppm_75_0hrs_fit)


mean_sd_stan_2hrs_75ppm <- "
data {
  int<lower=0> J;          // number of animals 
  real y[J];               // estimated treatment effects 
}
parameters {
  real<lower = 0> mu;
  // vector[J] theta;
  // real<lower = 0> tau;
  real<lower = 0> sigma;
}
model {
  mu ~ normal(0.40, 0.2);
  sigma ~ cauchy(0, 10);
  // tau ~ cauchy(0, 10);
  // theta ~ normal(mu, tau);
  // y ~ normal(theta, sigma);
  y ~ normal(mu, sigma);
}
"

mean_sd_stan_2hrs_75ppm_model <- stan_model(model_code = mean_sd_stan_2hrs_75ppm)

ppm_75_2hrs <- filter(ppm_75, time == 2)

ppm_75_2hrs_data <- list(
  J = 7,
  y = ppm_75_2hrs$d4_blood_conc_ug_per_g_blood
)

ppm_75_2hrs_fit <- sampling(
  mean_sd_stan_2hrs_75ppm_model,
  data = ppm_75_2hrs_data,
  warmup = 30000,
  iter= 35000,
  seed = 42L,
  chain = 3,
  control = list(adapt_delta = 0.995,
                 max_treedepth = 20)
)

print(ppm_75_2hrs_fit)

mean_sd_stan_6hrs_75ppm <- "
data {
  int<lower=0> J;          // number of animals 
  real y[J];               // estimated treatment effects 
}
parameters {
  real<lower = 0> mu;
  // vector[J] theta;
  // real<lower = 0> tau;
  real<lower = 0> sigma;
}
model {
  mu ~ normal(0.10, 0.05);
  sigma ~ cauchy(0, 10);
  // tau ~ cauchy(0, 10);
  // theta ~ normal(mu, tau);
  // y ~ normal(theta, sigma);
  y ~ normal(mu, sigma);
}
"

mean_sd_stan_6hrs_75ppm_model <- stan_model(model_code = mean_sd_stan_6hrs_75ppm)

ppm_75_6hrs <- filter(ppm_75, time == 6)

ppm_75_6hrs_data <- list(
  J = 7,
  y = ppm_75_6hrs$d4_blood_conc_ug_per_g_blood
)

ppm_75_6hrs_fit <- sampling(
  mean_sd_stan_6hrs_75ppm_model,
  data = ppm_75_6hrs_data,
  warmup = 30000,
  iter= 35000,
  seed = 42L,
  chain = 3,
  control = list(adapt_delta = 0.995,
                 max_treedepth = 20)
)

print(ppm_75_6hrs_fit)

mean_sd_stan_12hrs_75ppm <- "
data {
  int<lower=0> J;          // number of animals 
  real y[J];               // estimated treatment effects 
}
parameters {
  real<lower = 0> mu;
  // vector[J] theta;
  // real<lower = 0> tau;
  real<lower = 0> sigma;
}
model {
  mu ~ normal(0.055, 0.05);
  sigma ~ cauchy(0, 10);
  // tau ~ cauchy(0, 10);
  // theta ~ normal(mu, tau);
  // y ~ normal(theta, sigma);
  y ~ normal(mu, sigma);
}
"

mean_sd_stan_12hrs_75ppm_model <- stan_model(model_code = mean_sd_stan_12hrs_75ppm)

ppm_75_12hrs <- filter(ppm_75, time == 12)

ppm_75_12hrs_data <- list(
  J = 7,
  y = ppm_75_12hrs$d4_blood_conc_ug_per_g_blood
)

ppm_75_12hrs_fit <- sampling(
  mean_sd_stan_12hrs_75ppm_model,
  data = ppm_75_12hrs_data,
  warmup = 30000,
  iter= 35000,
  seed = 42L,
  chain = 3,
  control = list(adapt_delta = 0.995,
                 max_treedepth = 20)
)

print(ppm_75_12hrs_fit)


mean_sd_stan_24hrs_75ppm <- "
data {
  int<lower=0> J;          // number of animals 
  real y[J];               // estimated treatment effects 
}
parameters {
  real<lower = 0> mu;
  // vector[J] theta;
  // real<lower = 0> tau;
  real<lower = 0> sigma;
}
model {
  mu ~ normal(0.04, 0.05);
  sigma ~ cauchy(0, 10);
  // tau ~ cauchy(0, 10);
  // theta ~ normal(mu, tau);
  // y ~ normal(theta, sigma);
  y ~ normal(mu, sigma);
}
"

mean_sd_stan_24hrs_75ppm_model <- stan_model(model_code = mean_sd_stan_24hrs_75ppm)

ppm_75_24hrs <- filter(ppm_75, time == 24)

ppm_75_24hrs_data <- list(
  J = 7,
  y = ppm_75_24hrs$d4_blood_conc_ug_per_g_blood
)

ppm_75_24hrs_fit <- sampling(
  mean_sd_stan_24hrs_75ppm_model,
  data = ppm_75_24hrs_data,
  warmup = 30000,
  iter= 35000,
  seed = 42L,
  chain = 3,
  control = list(adapt_delta = 0.995,
                 max_treedepth = 20)
)

print(ppm_75_24hrs_fit)

save.image(file="model_means.RData")

load(file="model_means.RData")

mich_ment_stan_code <- "
functions {
  real[] freefall(real t,        // time
                  real[] y,      // state
                  real[] theta,  // parameters
                  real[] x_r,    // data (real)
                  int[] x_i) {   // data (integer))
    real dydt[1];
    //  theta[1] is vmax, theta[2] is km
    dydt[1] = -1 * ((theta[1] * y[1]) / (theta[2] + y[1]));
    // dydt[1] = (x_r[1] * theta[2] - theta[1] * y[1]);
    return dydt;
  }
}
data {
  int<lower = 0>  T;
  real<lower=0>             t0;
  real<lower = t0> times[T];
  real<lower=-10>            y0[1];
  real<lower=-10>             y_obs[T, 1];
}
transformed data {
  real x_r[1];
  int  x_i[0];
    x_r[1] = 1;
}
parameters {
  real<lower = 0> sigma;    // noise
  real<lower = 0> theta[2]; // [vmax, km]
}
model {
  real y[T, 1];
  // Priors:
  sigma ~ cauchy(0, 5);
  theta[1] ~ normal(2, 5);
  theta[2] ~ normal(4, 2); 
  // Likelihood:
  y = integrate_ode_bdf(freefall, y0, t0, times, theta, x_r, x_i);
  y_obs[, 1] ~ normal(y[, 1], sigma);
}
"

mich_ment_model <- stan_model(model_code = mich_ment_stan_code)

times <- c(0, 2, 6, 12, 24)

n <- length(times)

ppm_75_vmax = NULL
ppm_75_km = NULL

# y_obs <- array(mm_rate$y_obs[-1], dim = c(n - 1, 1))
# y_obs[y_obs < 0] <- 0

for(i in 1:100){
  y_conc <- c(rstan::extract(ppm_75_0hrs_fit)$mu[i],
              rstan::extract(ppm_75_2hrs_fit)$mu[i], 
              rstan::extract(ppm_75_6hrs_fit)$mu[i], 
              rstan::extract(ppm_75_12hrs_fit)$mu[i],
              rstan::extract(ppm_75_24hrs_fit)$mu[i])
  
  mich_ment_data <- list(
    T = n - 1,
    t0 = 0,
    times = times[-1],
    #y0 = array(20.0, dim=c(1)),
    y0 = array(rstan::extract(ppm_75_0hrs_fit)$mu[i], dim=c(1)),
    #y_obs = array(mm_rate$y_obs[-1], dim = c(n - 1, 1))
    y_obs = array(y_conc, dim=c(n-1, 1))
    #     y_obs = y_obs
  )
  
  mich_ment_fit <- sampling(
    mich_ment_model,
    data = mich_ment_data,
    warmup = 4000,
    iter= 5000,
    seed = 42L,
    chain = 3
  )
  
  #print(mich_ment_fit)
  print(i)
  ppm_75_vmax[i] <- mean(rstan::extract(mich_ment_fit)$theta[,1])
  ppm_75_km[i] <- mean(rstan::extract(mich_ment_fit)$theta[,2])
}

ppm_75_vmax
ppm_75_km

save.image("220706_params.RData")

mich_ment <- function(t, y, params){
  dy = -((params["vmax"] * y) / (params["km"] + y))
  return(list(dy))
}

times <- c(0, 2, 6, 12, 24)
c(vmax, km, y0, sigma, n) %<-% c(mean(ppm_75_vmax), mean(ppm_75_km), mean(rstan::extract(ppm_75_0hrs_fit)$mu), 0.12, length(times))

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

save.image(file="220706_after_mm.RData")




#START HERE
load(file="220706_after_mm.Rdata")


mich_ment <- function(t, y, params){
  dy = -((params["vmax"] * y) / (params["km"] + y))
  return(list(dy))
}

times <- c(0, 2, 6, 12, 24)

mm_ppm_75 <- NULL

for(i in 1:100){
  c(vmax, km, y0, sigma, n) %<-% c(ppm_75_vmax[i], ppm_75_km[i], rstan::extract(ppm_75_0hrs_fit)$mu[i], 0.12, length(times))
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

min(ppm_75_vmax)
max(ppm_75_vmax)
min(ppm_75_km)
max(ppm_75_km)


d4_concentrations <- seq(0, 150, 1)
d4_v_low <- (3.39*d4_concentrations)/(3.49 + d4_concentrations)
d4_v_low_df <- data.frame(concentrations = d4_concentrations, velocity = d4_v_low, vmkm = rep("low", 151))

d4_v_high <- (7.64*d4_concentrations)/(5.01 + d4_concentrations)
d4_v_high_df <- data.frame(concentrations = d4_concentrations, velocity = d4_v_high, vmkm = rep("high", 151))

d4_v_low_high_df <- as.data.frame(rbind(d4_v_low_df, d4_v_high_df))

ggplot(d4_v_low_high_df, aes(x=concentrations, y=velocity, group = vmkm, color = vmkm)) +
  geom_line()


substrate_conc_95_vmax <- list(low_vmax_km = 19*min(ppm_75_km), high_vmax_km = 19*max(ppm_75_km))
substrate_conc_90_vmax <- list(low_vmax_km = 9*min(ppm_75_km), high_vmax_km = 9*max(ppm_75_km))
print("KMD range for 95% Vmax")
kmd_kneedle(1.57, 4.51, substrate_conc_95_vmax$low_vmax_km)
kmd_kneedle(3.72, 5.21, substrate_conc_95_vmax$high_vmax_km)

print("KMD range for 90% Vmax")
kmd_kneedle(1.57, 4.51, substrate_conc_90_vmax$low_vmax_km)
kmd_kneedle(3.72, 5.21, substrate_conc_90_vmax$high_vmax_km)


ppm_700 <- filter(pk_data, dose_ppm == 700)
ppm_700

mean_sd_stan_0hrs_700ppm <- "
data {
  int<lower=0> J;          // number of animals 
  real y[J];               // estimated treatment effects 
}
parameters {
  real<lower = 0> mu;
  // vector[J] theta;
  // real<lower = 0> tau;
  real<lower = 0> sigma;
}
model {
  mu ~ normal(11.0, 0.2);
  sigma ~ cauchy(0, 10);
  // tau ~ cauchy(0, 10);
  // theta ~ normal(mu, tau);
  // y ~ normal(theta, sigma);
  y ~ normal(mu, sigma);
}
"

mean_sd_stan_0hrs_700ppm_model <- stan_model(model_code = mean_sd_stan_0hrs_700ppm)

ppm_700_0hrs <- filter(ppm_700, time == 0)

ppm_700_0hrs_data <- list(
  J = 12,
  y = ppm_700_0hrs$d4_blood_conc_ug_per_g_blood
)

save.image(file = "240103_700ppm.RData")

load(file = "240103_700ppm.RData")

ppm_700_0hrs_fit <- sampling(
  mean_sd_stan_0hrs_700ppm_model,
  data = ppm_700_0hrs_data,
  warmup = 30000,
  iter= 35000,
  seed = 42L,
  chain = 3,
  control = list(adapt_delta = 0.995,
                 max_treedepth = 20)
)

print(ppm_700_0hrs_fit)

mean_sd_stan_2hrs_700ppm <- "
data {
  int<lower=0> J;          // number of animals 
  real y[J];               // estimated treatment effects 
}
parameters {
  real<lower = 0> mu;
  // vector[J] theta;
  // real<lower = 0> tau;
  real<lower = 0> sigma;
}
model {
  mu ~ normal(5.27, 0.2);
  sigma ~ cauchy(0, 10);
  // tau ~ cauchy(0, 10);
  // theta ~ normal(mu, tau);
  // y ~ normal(theta, sigma);
  y ~ normal(mu, sigma);
}
"

mean_sd_stan_2hrs_700ppm_model <- stan_model(model_code = mean_sd_stan_2hrs_700ppm)

ppm_700_2hrs <- filter(ppm_700, time == 2)

ppm_700_2hrs_data <- list(
  J = 12,
  y = ppm_700_2hrs$d4_blood_conc_ug_per_g_blood
)

ppm_700_2hrs_fit <- sampling(
  mean_sd_stan_2hrs_700ppm_model,
  data = ppm_700_2hrs_data,
  warmup = 30000,
  iter= 35000,
  seed = 42L,
  chain = 3,
  control = list(adapt_delta = 0.995,
                 max_treedepth = 20)
)

print(ppm_700_2hrs_fit)

mean_sd_stan_6hrs_700ppm <- "
data {
  int<lower=0> J;          // number of animals 
  real y[J];               // estimated treatment effects 
}
parameters {
  real<lower = 0> mu;
  // vector[J] theta;
  // real<lower = 0> tau;
  real<lower = 0> sigma;
}
model {
  mu ~ normal(2.0, 0.05);
  sigma ~ cauchy(0, 10);
  // tau ~ cauchy(0, 10);
  // theta ~ normal(mu, tau);
  // y ~ normal(theta, sigma);
  y ~ normal(mu, sigma);
}
"

mean_sd_stan_6hrs_700ppm_model <- stan_model(model_code = mean_sd_stan_6hrs_700ppm)

ppm_700_6hrs <- filter(ppm_700, time == 6)

ppm_700_6hrs_data <- list(
  J = 12,
  y = ppm_700_6hrs$d4_blood_conc_ug_per_g_blood
)

ppm_700_6hrs_fit <- sampling(
  mean_sd_stan_6hrs_700ppm_model,
  data = ppm_700_6hrs_data,
  warmup = 30000,
  iter= 35000,
  seed = 42L,
  chain = 3,
  control = list(adapt_delta = 0.995,
                 max_treedepth = 20)
)

print(ppm_700_6hrs_fit)



mean_sd_stan_12hrs_700ppm <- "
data {
  int<lower=0> J;          // number of animals 
  real y[J];               // estimated treatment effects 
}
parameters {
  real<lower = 0> mu;
  // vector[J] theta;
  // real<lower = 0> tau;
  real<lower = 0> sigma;
}
model {
  mu ~ normal(0.73, 0.05);
  sigma ~ cauchy(0, 10);
  // tau ~ cauchy(0, 10);
  // theta ~ normal(mu, tau);
  // y ~ normal(theta, sigma);
  y ~ normal(mu, sigma);
}
"

mean_sd_stan_12hrs_700ppm_model <- stan_model(model_code = mean_sd_stan_12hrs_700ppm)

ppm_700_12hrs <- filter(ppm_700, time == 12)

ppm_700_12hrs_data <- list(
  J = 12,
  y = ppm_700_12hrs$d4_blood_conc_ug_per_g_blood
)

ppm_700_12hrs_fit <- sampling(
  mean_sd_stan_12hrs_700ppm_model,
  data = ppm_700_12hrs_data,
  warmup = 30000,
  iter= 35000,
  seed = 42L,
  chain = 3,
  control = list(adapt_delta = 0.995,
                 max_treedepth = 20)
)

print(ppm_700_12hrs_fit)


mean_sd_stan_24hrs_700ppm <- "
data {
  int<lower=0> J;          // number of animals 
  real y[J];               // estimated treatment effects 
}
parameters {
  real<lower = 0> mu;
  // vector[J] theta;
  // real<lower = 0> tau;
  real<lower = 0> sigma;
}
model {
  mu ~ normal(0.54, 0.05);
  sigma ~ cauchy(0, 10);
  // tau ~ cauchy(0, 10);
  // theta ~ normal(mu, tau);
  // y ~ normal(theta, sigma);
  y ~ normal(mu, sigma);
}
"

mean_sd_stan_24hrs_700ppm_model <- stan_model(model_code = mean_sd_stan_24hrs_700ppm)

ppm_700_24hrs <- filter(ppm_700, time == 24)

ppm_700_24hrs_data <- list(
  J = 12,
  y = ppm_700_24hrs$d4_blood_conc_ug_per_g_blood
)

ppm_700_24hrs_fit <- sampling(
  mean_sd_stan_24hrs_700ppm_model,
  data = ppm_700_24hrs_data,
  warmup = 30000,
  iter= 35000,
  seed = 42L,
  chain = 3,
  control = list(adapt_delta = 0.995,
                 max_treedepth = 20)
)

print(ppm_700_24hrs_fit)






