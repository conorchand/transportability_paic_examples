# Load necessary library
library(tidyverse)
library(kableExtra)

calculate_logOR <- function(x, mu_P, beta1, beta2_B, beta2_C, gamma_B, gamma_C) {
  
  # Individual-level conditional log-ORs (vs A) and implied B vs C
  gamma_B_A <- gamma_B + beta2_B * x
  gamma_C_A <- gamma_C + beta2_C * x
  gamma_B_C <- gamma_B_A - gamma_C_A
  
  # Population-average conditional effects (average linear predictor contrasts)
  d_B_A_P <- mean(gamma_B_A)
  d_C_A_P <- mean(gamma_C_A)
  d_B_C_P <- mean(gamma_B_C)
  
  # Event probs (model on logit scale)
  eta_A <- mu_P + beta1 * x
  eta_B <- mu_P + beta1 * x + gamma_B + beta2_B * x
  eta_C <- mu_P + beta1 * x + gamma_C + beta2_C * x
  
  pi_A_P_mean <- mean(plogis(eta_A))
  pi_B_P_mean <- mean(plogis(eta_B))
  pi_C_P_mean <- mean(plogis(eta_C))
  
  # Marginal log-ORs via qlogis(mean risk)
  Delta_B_A_P <- qlogis(pi_B_P_mean) - qlogis(pi_A_P_mean)
  Delta_C_A_P <- qlogis(pi_C_P_mean) - qlogis(pi_A_P_mean)
  Delta_B_C_P <- qlogis(pi_B_P_mean) - qlogis(pi_C_P_mean)
  
  data.frame(
    d_B_A_P = d_B_A_P,
    d_C_A_P = d_C_A_P,
    d_B_C_P = d_B_C_P,
    Delta_B_A_P = Delta_B_A_P,
    Delta_C_A_P = Delta_C_A_P,
    Delta_B_C_P = Delta_B_C_P
  )
}


# Define the range of the covariate x
set.seed(1)
x_unif <- runif(n=1000000, -1, 1)

mu_P <- 0
beta1 <- -1
beta2_B <- -3 
beta2_C <- -3 
gamma_B <- -3
gamma_C <- -4

j<-1
myseq <- seq(from=-0.5,to=0.5,by=0.1/2)

lOR_cond_df <- data.frame(mean_x=rep(0,length(myseq)),
                          lOR_cond_BC_SEMA=rep(0,length(myseq)),
                          lOR_cond_BC_noSEMA=rep(0,length(myseq)))

lOR_marg_df <- data.frame(mean_x=rep(0,length(myseq)),
                          lOR_marg_BC_SEMA=rep(0,length(myseq)),
                          lOR_marg_BC_noSEMA=rep(0,length(myseq)))

for(i in myseq){
  x <- x_unif - i
  print(mean(x))
  x_m <- round(mean(x), 2)
  
  # SEMA
  temp_run_sema <- calculate_logOR(
    x = x, mu_P = mu_P, beta1 = beta1,
    beta2_B = beta2_B, beta2_C = -3,
    gamma_B = gamma_B, gamma_C = gamma_C
  )
  
  # No SEMA
  temp_run_nosema <- calculate_logOR(
    x = x, mu_P = mu_P, beta1 = beta1,
    beta2_B = beta2_B, beta2_C = -4,
    gamma_B = gamma_B, gamma_C = gamma_C
  )
  
  lOR_cond_df[j,] <- cbind(x_m, temp_run_sema[,"d_B_C_P"],     temp_run_nosema[,"d_B_C_P"])
  lOR_marg_df[j,] <- cbind(x_m, temp_run_sema[,"Delta_B_C_P"], temp_run_nosema[,"Delta_B_C_P"])
  j <- j + 1
}

lOR_cond_df_t <- pivot_longer(data=lOR_cond_df, cols=lOR_cond_BC_SEMA:lOR_cond_BC_noSEMA) %>%
  mutate(name=case_when(
    name=="lOR_cond_BC_SEMA" ~ "Yes",
    name=="lOR_cond_BC_noSEMA" ~ "No")) %>%
  rename(SEMA=name)

lOR_marg_df_t <- pivot_longer(data=lOR_marg_df, cols=lOR_marg_BC_SEMA:lOR_marg_BC_noSEMA) %>%
  mutate(name=case_when(
    name=="lOR_marg_BC_SEMA" ~ "Yes",
    name=="lOR_marg_BC_noSEMA" ~ "No")) %>%
  rename(SEMA=name)

lOR_df_all <- rbind(lOR_cond_df_t %>% 
                      mutate(Effect="Conditional Log Odds Ratio"),
                    lOR_marg_df_t %>% 
                      mutate(Effect="Marginal Log Odds Ratio")
)

comparator_point <- lOR_df_all %>% filter(abs(mean_x - (0)) == min(abs(mean_x - (0))))
close_points <- lOR_df_all %>% filter(abs(mean_x - (-0.1)) == min(abs(mean_x - (-0.1))))
far_points   <- lOR_df_all %>% filter(abs(mean_x - (-0.4)) == min(abs(mean_x - (-0.4))))

# Effect plot

ggplot() +
  geom_vline(xintercept=0,color="gray70",lty="dotted") +
  geom_hline(data=comparator_point,aes(yintercept=value,color=SEMA),lty="dotted") +
  geom_line(data=lOR_df_all, aes(x=mean_x,y=value,color=SEMA)) +
  xlab("Difference in Mean Covariate X Between Target and Comparator Populations") +
  ylab("True Treatment Effect for B vs. C") +
  theme_bw() + 
  geom_point(data=comparator_point,aes(x=mean_x,y=value), color="gray60",shape=1,size=3.5) + 
  geom_label(data=close_points,aes(x=mean_x,y=value,label="P2"), color="green",size=3) +
  geom_label(data=far_points,aes(x=mean_x,y=value,label="P3"), color="green",size=3) +
  ylim(0,2) +
  theme(legend.position="bottom", legend.box="vertical",legend.margin=margin(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major = element_line(colour = "gray95")) +
  facet_wrap(~as.factor(Effect))

ggsave("FigureC2.pdf",plot=last_plot())

# Bias plot

truth_df <- comparator_point %>%
  rename(truth = value) %>%
  select(SEMA, Effect, truth) %>%
  distinct()

lOR_df_all <- left_join(lOR_df_all, truth_df, by=c("SEMA","Effect")) %>%
  mutate(value_bias = value - truth)

close_points <- left_join(close_points, truth_df, by=c("SEMA","Effect")) %>%
  mutate(value_bias = value - truth)

far_points <- left_join(far_points, truth_df, by=c("SEMA","Effect")) %>%
  mutate(value_bias = value - truth)

ggplot() +
  geom_line(data=lOR_df_all, aes(x=mean_x,y=value_bias,color=SEMA)) +
  geom_vline(xintercept=0,color="gray70",lty="dotted") +
  geom_hline(yintercept = 0, color="gray70", lty="dotted") +
  xlab("Difference in Mean Covariate X Between Target and Comparator Populations") +
  ylab(expression("Bias in " * italic(Delta)[BC] * " if Directly Transported from Comparator to Target Population")) +
  theme_bw() + 
  geom_point(data=comparator_point,aes(x=mean_x,y=0), color="gray60",shape=1,size=3.5) + 
  geom_label(data=close_points,aes(x=mean_x,y=value_bias,label="P2"), color="green",size=3) +
  geom_label(data=far_points,aes(x=mean_x,y=value_bias,label="P3"), color="green",size=3) +
  theme(legend.position="bottom", legend.box="vertical",legend.margin=margin(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major = element_line(colour = "gray95")) +
  facet_wrap(~as.factor(Effect))

ggsave("Figure6_OR.pdf",plot=last_plot())