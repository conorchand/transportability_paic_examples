library(tidyverse)
library(kableExtra)

calculate_logRR <- function() {

  log_mu_A <- mu_P + beta1 * x
  log_mu_B <- mu_P + beta1 * x + gamma_B + beta2_B * x
  log_mu_C <- mu_P + beta1 * x + gamma_C + beta2_C * x
  
  # Conditional means (risks) under log link
  pi_A <- exp(log_mu_A)
  pi_B <- exp(log_mu_B)
  pi_C <- exp(log_mu_C)
  
  if (max(pi_A) >= 1 || max(pi_B) >= 1 || max(pi_C) >= 1) {
    stop("Probabilities exceeded 1. Reduce mu_P / effects so exp(linear predictor) < 1.")
  }
  
  # --- Individual conditional log RRs ---
  logRR_BA_x <- log(pi_B / pi_A)  # = gamma_B + beta2_B*x
  logRR_CA_x <- log(pi_C / pi_A)  # = gamma_C + beta2_C*x
  logRR_BC_x <- log(pi_B / pi_C)  # = (gamma_B-gamma_C) + (beta2_B-beta2_C)*x
  
  # --- Population-average conditional log RRs ---
  d_BA <- mean(logRR_BA_x)
  d_CA <- mean(logRR_CA_x)
  d_BC <- mean(logRR_BC_x)
  
  # --- Marginal log RRs (log of ratio of marginal risks) ---
  pi_A_m <- mean(pi_A)
  pi_B_m <- mean(pi_B)
  pi_C_m <- mean(pi_C)
  
  Delta_BA <- log(pi_B_m / pi_A_m)
  Delta_CA <- log(pi_C_m / pi_A_m)
  Delta_BC <- log(pi_B_m / pi_C_m)
  
  tibble(
    d_BA = d_BA,
    d_CA = d_CA,
    d_BC = d_BC,
    Delta_BA = Delta_BA,
    Delta_CA = Delta_CA,
    Delta_BC = Delta_BC,
    diff_BC = Delta_BC - d_BC
  )
}

# Covariate draw
set.seed(1)
x_unif <- runif(n = 1e6, min = -1, max = 1)

# Parameters (picked to keep probabilities < 1)
mu_P   <- -3.0
beta1  <- -0.8

# Treatment main effects on log-risk scale
gamma_B <- log(1.40)
gamma_C <- log(1.10)

# Effect modification terms on log-risk scale
beta2_B <- -0.6
beta2_C <- -0.6

j <- 1
myseq <- seq(from = -0.5, to = 0.5, by = 0.05)

logRR_cond_df <- data.frame(
  mean_x = rep(0, length(myseq)),
  logRR_cond_BC_SEMA = rep(0, length(myseq)),
  logRR_cond_BC_noSEMA = rep(0, length(myseq))
)

logRR_marg_df <- data.frame(
  mean_x = rep(0, length(myseq)),
  logRR_marg_BC_SEMA = rep(0, length(myseq)),
  logRR_marg_BC_noSEMA = rep(0, length(myseq))
)

diff_df <- data.frame(
  mean_x = rep(0, length(myseq)),
  diff_SEMA = rep(0, length(myseq)),
  diff_noSEMA = rep(0, length(myseq))
)


for (i in myseq) {
  x <- x_unif - i
  x_m <- round(mean(x), 2)
  
  # --- SEMA case (beta2_C = beta2_B) ---
  beta2_C <- beta2_B
  temp_run_sema <- calculate_logRR()
  
  # --- No-SEMA case (treatment-specific effect modification) ---
  beta2_C <- beta2_B - 0.4
  temp_run_nosema <- calculate_logRR()
  
  logRR_cond_df[j, ] <- c(x_m, temp_run_sema$d_BC, temp_run_nosema$d_BC)
  logRR_marg_df[j, ] <- c(x_m, temp_run_sema$Delta_BC, temp_run_nosema$Delta_BC)
  
  diff_df[j, ] <- c(x_m, temp_run_sema$diff_BC, temp_run_nosema$diff_BC)
  
  j <- j + 1
}

logRR_cond_df_t <- pivot_longer(
  logRR_cond_df,
  cols = logRR_cond_BC_SEMA:logRR_cond_BC_noSEMA
) %>%
  mutate(SEMA = if_else(name == "logRR_cond_BC_SEMA", "Yes", "No")) %>%
  select(mean_x, SEMA, value) %>%
  mutate(Effect = "Population-average conditional log RR (B vs C)")

logRR_marg_df_t <- pivot_longer(
  logRR_marg_df,
  cols = logRR_marg_BC_SEMA:logRR_marg_BC_noSEMA
) %>%
  mutate(SEMA = if_else(name == "logRR_marg_BC_SEMA", "Yes", "No")) %>%
  select(mean_x, SEMA, value) %>%
  mutate(Effect = "Marginal log RR (B vs C)")

logRR_df_all <- bind_rows(logRR_cond_df_t, logRR_marg_df_t)

comparator_point <- logRR_df_all %>% filter(mean_x %in% c(0))
close_points <- logRR_df_all %>% filter(mean_x %in% c(-0.1))
far_points <- logRR_df_all %>% filter(mean_x %in% c(-0.4))

# Also keep the difference between marginal and pop-avg conditional (should be ~0 under SEMA for log link model)
diff_df_t <- pivot_longer(diff_df, cols = diff_SEMA:diff_noSEMA) %>%
  mutate(SEMA = if_else(name == "diff_SEMA", "Yes", "No")) %>%
  select(mean_x, SEMA, diff = value)

# Effect plot (log RR only)

ggplot() +
  geom_vline(xintercept=0,color="gray70",lty="dotted") +
  geom_hline(data=comparator_point,aes(yintercept=value,color=SEMA),lty="dotted") +
  geom_line(data=logRR_df_all, aes(x=mean_x,y=value,color=SEMA)) +
  xlab("Difference in Mean Covariate X Between Target and Comparator Populations") +
  ylab("True Treatment Effect for B vs. C") +
  theme_bw() + 
  geom_point(data=comparator_point,aes(x=mean_x,y=value), color="gray60",shape=1,size=3.5) + 
  geom_label(data=close_points,aes(x=mean_x,y=value,label="P2"), color="green",size=3) +
  geom_label(data=far_points,aes(x=mean_x,y=value,label="P3"), color="green",size=3) +
  theme(legend.position="bottom", legend.box="vertical",legend.margin=margin(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major = element_line(colour = "gray95")) +
  facet_wrap(~as.factor(Effect))

ggsave("FigureC4_RR.pdf", plot = last_plot())

# Bias plot (bias defined relative to comparator population value within each Effect and SEMA)

logRR_df_all_bias <- left_join(
  logRR_df_all,
  comparator_point %>% rename(truth = value) %>% select(-mean_x),
  by = c("SEMA", "Effect")
) %>%
  mutate(value_bias = value - truth)

close_points_bias <- left_join(
  close_points,
  comparator_point %>% rename(truth = value) %>% select(-mean_x),
  by = c("SEMA", "Effect")
) %>%
  mutate(value_bias = value - truth)

far_points_bias <- left_join(
  far_points,
  comparator_point %>% rename(truth = value) %>% select(-mean_x),
  by = c("SEMA", "Effect")
) %>%
  mutate(value_bias = value - truth)

ggplot() +
  geom_line(data=logRR_df_all_bias, aes(x=mean_x,y=value_bias,color=SEMA)) +
  geom_vline(xintercept=0,color="gray70",lty="dotted") +
  geom_hline(data=comparator_point,aes(yintercept=0),color="gray70",lty="dotted") +
  xlab("Difference in Mean Covariate X Between Target and Comparator Populations") +
  ylab(expression("Bias in " * italic(Delta)[BC] * " if Directly Transported from Comparator to Target Population")) +
  theme_bw() + 
  geom_point(data=comparator_point,aes(x=mean_x,y=0), color="gray60",shape=1,size=3.5) + 
  geom_label(data=close_points_bias,aes(x=mean_x,y=value_bias,label="P2"), color="green",size=3) +
  geom_label(data=far_points_bias,aes(x=mean_x,y=value_bias,label="P3"), color="green",size=3) +
  theme(legend.position="bottom", legend.box="vertical",legend.margin=margin(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major = element_line(colour = "gray95")) +
  facet_wrap(~as.factor(Effect))

ggsave("FigureC5_RR.pdf", plot = last_plot())