
# Load necessary library
library(tidyverse)
library(kableExtra)

# Define the range of the covariate x
set.seed(1)
x_unif <- runif(n=1000000, -1, 1)

# original 0 to 10
time <- seq(0,3,by=0.01)

S_mu <- -1 #original -1
S_beta1 <- log(0.25)
S_beta2_B <- log(0.9) #original log(0.7)
S_beta2_C <- log(0.9)
S_gamma_B <- log(0.4)
S_gamma_C <- log(0.6)
nu <- 1.5 # original 2

rmst_weibullPH <- function(eta, nu, tau) {
  # RMST = (1/nu) * exp(-eta/nu) * Gamma(1/nu) * pgamma(exp(eta)*tau^nu; shape=1/nu, rate=1)
  s <- 1 / nu
  z <- exp(eta) * (tau^nu)
  (1 / nu) * exp(-eta / nu) * gamma(s) * pgamma(z, shape = s, rate = 1)
}


weibull_funs_anch <- function(
    x,
    time,
    nu,
    S_mu,
    S_beta1,
    S_beta2_B,
    S_beta2_C,
    S_gamma_B,
    S_gamma_C,
    block_size = 1e5
) {
  N    <- length(x)
  Tlen <- length(time)
  tau  <- max(time)
  
  # Precompute time-only pieces
  t_pow_nu <- time^nu
  base_h   <- nu * time^(nu - 1)
  base_h[1] <- base_h[2]  # mimic your smoothing choice
  
  # Linear predictors (same as your current anchored spec)
  eta_A <- S_mu + S_beta1 * x
  eta_B <- S_mu + S_beta1 * x + S_gamma_B + S_beta2_B * x
  eta_C <- S_mu + S_beta1 * x + S_gamma_C + S_beta2_C * x
  
  # Intensities
  lam_A <- exp(eta_A)
  lam_B <- exp(eta_B)
  lam_C <- exp(eta_C)
  
  # ---- Accumulators for RMST (conditional, per individual) ----
  sum_RMST_A <- 0
  sum_RMST_B <- 0
  sum_RMST_C <- 0
  
  sum_d_rmst_BA <- 0
  sum_d_rmst_CA <- 0
  sum_d_rmst_BC <- 0
  
  sum_log_r_rmst_BA <- 0
  sum_log_r_rmst_CA <- 0
  sum_log_r_rmst_BC <- 0
  
  # ---- Chunked loop over patients ----
  for (start in seq(1, N, by = block_size)) {
    end <- min(start + block_size - 1, N)
    idx <- start:end
    
    # RMST per individual (analytic; no survival matrices needed)
    etaA_blk <- eta_A[idx]
    etaB_blk <- eta_B[idx]
    etaC_blk <- eta_C[idx]
    
    RMST_A_blk <- rmst_weibullPH(etaA_blk, nu, tau)
    RMST_B_blk <- rmst_weibullPH(etaB_blk, nu, tau)
    RMST_C_blk <- rmst_weibullPH(etaC_blk, nu, tau)
    
    sum_RMST_A <- sum_RMST_A + sum(RMST_A_blk)
    sum_RMST_B <- sum_RMST_B + sum(RMST_B_blk)
    sum_RMST_C <- sum_RMST_C + sum(RMST_C_blk)
    
    # Conditional RMST contrasts (averages over individuals)
    sum_d_rmst_BA <- sum_d_rmst_BA + sum(RMST_B_blk - RMST_A_blk)
    sum_d_rmst_CA <- sum_d_rmst_CA + sum(RMST_C_blk - RMST_A_blk)
    sum_d_rmst_BC <- sum_d_rmst_BC + sum(RMST_B_blk - RMST_C_blk)
    
    sum_log_r_rmst_BA <- sum_log_r_rmst_BA + sum(log(RMST_B_blk / RMST_A_blk))
    sum_log_r_rmst_CA <- sum_log_r_rmst_CA + sum(log(RMST_C_blk / RMST_A_blk))
    sum_log_r_rmst_BC <- sum_log_r_rmst_BC + sum(log(RMST_B_blk / RMST_C_blk))
  }
  
  # ---- RMST: marginal RMST equals mean conditional RMST (linearity) ----
  RMST_marg_A <- sum_RMST_A / N
  RMST_marg_B <- sum_RMST_B / N
  RMST_marg_C <- sum_RMST_C / N
  
  # Conditional RMST effects (population averages of individual contrasts)
  d.rmst_cond_BA <- sum_d_rmst_BA / N
  d.rmst_cond_CA <- sum_d_rmst_CA / N
  d.rmst_cond_BC <- sum_d_rmst_BC / N
  
  r.rmst_cond_BA <- exp(sum_log_r_rmst_BA / N)
  r.rmst_cond_CA <- exp(sum_log_r_rmst_CA / N)
  r.rmst_cond_BC <- exp(sum_log_r_rmst_BC / N)
  
  # Marginal RMST effects
  d.rmst_marg_BA <- RMST_marg_B - RMST_marg_A
  d.rmst_marg_CA <- RMST_marg_C - RMST_marg_A
  d.rmst_marg_BC <- RMST_marg_B - RMST_marg_C
  
  r.rmst_marg_BA <- RMST_marg_B / RMST_marg_A
  r.rmst_marg_CA <- RMST_marg_C / RMST_marg_A
  r.rmst_marg_BC <- RMST_marg_B / RMST_marg_C
  
  list(
    # RMST effects
    d.rmst_cond_BA = d.rmst_cond_BA,
    r.rmst_cond_BA = r.rmst_cond_BA,
    d.rmst_cond_CA = d.rmst_cond_CA,
    r.rmst_cond_CA = r.rmst_cond_CA,
    d.rmst_cond_BC = d.rmst_cond_BC,
    r.rmst_cond_BC = r.rmst_cond_BC,
    
    d.rmst_marg_BA = d.rmst_marg_BA,
    r.rmst_marg_BA = r.rmst_marg_BA,
    d.rmst_marg_CA = d.rmst_marg_CA,
    r.rmst_marg_CA = r.rmst_marg_CA,
    d.rmst_marg_BC = d.rmst_marg_BC,
    r.rmst_marg_BC = r.rmst_marg_BC
  )
}



j<-1
myseq <- seq(from=-0.5,to=0.5,by=0.1/2)

rmst_df <- data.frame(mean_x=rep(0,length(myseq)),
                      d.rmst_cond_BC=rep(0,length(myseq)),
                      r.rmst_cond_BC=rep(0,length(myseq)),
                      d.rmst_marg_BC=rep(0,length(myseq)),
                      r.rmst_marg_BC=rep(0,length(myseq)))

for(i in myseq){
  x <- x_unif - i
  print(mean(x))
  x_m <- round(mean(x),2)
  ex1_temp <- weibull_funs_anch(
    x = x,
    time = time,
    nu = nu,
    S_mu = S_mu,
    S_beta1 = S_beta1,
    S_beta2_B = S_beta2_B,
    S_beta2_C = S_beta2_C,
    S_gamma_B = S_gamma_B,
    S_gamma_C = S_gamma_C,
    block_size = 1e5
  )
  rmst_df[j,] <- cbind(x_m,
                       ex1_temp$d.rmst_cond_BC,
                       ex1_temp$r.rmst_cond_BC,
                       ex1_temp$d.rmst_marg_BC,
                       ex1_temp$r.rmst_marg_BC)
  j<-j+1
}

rmst_df_t <- pivot_longer(data=rmst_df, cols=d.rmst_cond_BC:r.rmst_marg_BC)

## No SEMA
S_beta2_C <- log(0.7)

rmst_df_nosema <- data.frame(mean_x=rep(0,length(myseq)),
                             d.rmst_cond_BC=rep(0,length(myseq)),
                             r.rmst_cond_BC=rep(0,length(myseq)),
                             d.rmst_marg_BC=rep(0,length(myseq)),
                             r.rmst_marg_BC=rep(0,length(myseq)))

j<-1
for(i in myseq){
  x <- x_unif - i
  print(mean(x))
  x_m <- round(mean(x),2)
  ex1_temp <- weibull_funs_anch(
    x = x,
    time = time,
    nu = nu,
    S_mu = S_mu,
    S_beta1 = S_beta1,
    S_beta2_B = S_beta2_B,
    S_beta2_C = S_beta2_C,
    S_gamma_B = S_gamma_B,
    S_gamma_C = S_gamma_C,
    block_size = 1e5
  )
  rmst_df_nosema[j,] <- cbind(x_m,
                              ex1_temp$d.rmst_cond_BC,
                              ex1_temp$r.rmst_cond_BC,
                              ex1_temp$d.rmst_marg_BC,
                              ex1_temp$r.rmst_marg_BC)
  j<-j+1
}

rmst_df_nosema_t <- pivot_longer(data=rmst_df_nosema, cols=d.rmst_cond_BC:r.rmst_marg_BC)

rmst_df_all <- rbind(rmst_df_t %>% mutate(SEMA="With SEMA"),
                     rmst_df_nosema_t %>% mutate(SEMA="Without SEMA"))


rmst_df_all2 <- rmst_df_all %>% 
  mutate(value=ifelse(name %in% c("r.rmst_cond_BC","r.rmst_marg_BC"),log(value),value)) %>%
  filter(name != "d.rmst_cond_BC") %>%
  mutate(name = case_when(
    name=="d.rmst_marg_BC" ~ "Conditional or Marginal Difference in RMST",
    name=="r.rmst_marg_BC" ~ "Marginal Log Ratio of RMST",
    name=="r.rmst_cond_BC" ~ "Conditional Log Ratio of RMST"
  )) %>%
  rename(Effect=name) %>%
  mutate(Effect_Type=case_when(
    Effect=="Conditional or Marginal Difference in RMST"~"Difference",
    TRUE ~ "Ratio"
  ))


comparator_point <- rmst_df_all2 %>% filter(mean_x %in% c(0))
close_points <- rmst_df_all2 %>% filter(mean_x %in% c(-0.1))
far_points <- rmst_df_all2 %>% filter(mean_x %in% c(-0.4))

rmst_df_all2 <- rmst_df_all2 %>% mutate(
  Effect=factor(Effect,levels=c(
    "Conditional or Marginal Difference in RMST",
    "Conditional Log Ratio of RMST",
    "Marginal Log Ratio of RMST"
  )),
  SEMA=case_when(
    SEMA=="With SEMA" ~ "Yes",
    SEMA=="Without SEMA" ~ "No"
  )
)

comparator_point <- comparator_point %>%
  mutate(Effect=factor(Effect,levels=c(
    "Conditional or Marginal Difference in RMST",
    "Conditional Log Ratio of RMST",
    "Marginal Log Ratio of RMST"
  )),
  SEMA=case_when(
    SEMA=="With SEMA" ~ "Yes",
    SEMA=="Without SEMA" ~ "No"
  )
  )

my_labeller <- c(`Conditional or Marginal Difference in RMST`="Conditional or Marginal \n Difference in RMST",
                 `Conditional Log Ratio of RMST`="Conditional \n Log Ratio of RMST",
                 `Marginal Log Ratio of RMST`="Marginal \n Log Ratio of RMST")


# Effect plot

ggplot() +
  geom_vline(xintercept=0,color="gray70",lty="dotted") +
  geom_hline(data=comparator_point,aes(yintercept=value,color=SEMA),lty="dotted") +
  geom_line(data=rmst_df_all2, aes(x=mean_x,y=value,color=SEMA)) +
  xlab("Difference in Mean Covariate X Between Target and Comparator Populations") +
  ylab("True Treatment Effect for B vs. C") +
  theme_bw() + 
  geom_point(data=comparator_point,aes(x=mean_x,y=value), color="gray60",shape=1,size=3.5) + 
  geom_label(data=close_points,aes(x=mean_x,y=value,label="P2"), color="green",size=3) +
  geom_label(data=far_points,aes(x=mean_x,y=value,label="P3"), color="green",size=3) +
  ylim(0,0.35) +
  # guides(fill=guide_legend(nrow=2,byrow=TRUE)) +
  theme(legend.position="bottom", legend.box="vertical",legend.margin=margin(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major = element_line(colour = "gray95")) +
  facet_wrap(~as.factor(Effect),
             labeller=as_labeller(my_labeller))


ggsave("FigureC3_RMST.pdf",plot=last_plot())


# Bias plot

rmst_df_all2 <- left_join(rmst_df_all2,
                          comparator_point %>%
                            rename(truth=value) %>%
                            select(-mean_x),
                          by=c("SEMA","Effect","Effect_Type")) %>%
  mutate(value_bias=value-truth)

close_points <- close_points %>%
  mutate(Effect=factor(Effect,levels=c(
    "Conditional or Marginal Difference in RMST",
    "Conditional Log Ratio of RMST",
    "Marginal Log Ratio of RMST"
  )),
  SEMA=case_when(
    SEMA=="With SEMA" ~ "Yes",
    SEMA=="Without SEMA" ~ "No"
  )
  )

far_points <- far_points %>%
  mutate(Effect=factor(Effect,levels=c(
    "Conditional or Marginal Difference in RMST",
    "Conditional Log Ratio of RMST",
    "Marginal Log Ratio of RMST"
  )),
  SEMA=case_when(
    SEMA=="With SEMA" ~ "Yes",
    SEMA=="Without SEMA" ~ "No"
  )
  )

close_points <- left_join(close_points,
                          comparator_point %>%
                            rename(truth=value) %>%
                            select(-mean_x),
                          by=c("SEMA","Effect","Effect_Type")) %>%
  mutate(value_bias=value-truth)

far_points <- left_join(far_points,
                        comparator_point %>%
                          rename(truth=value) %>%
                          select(-mean_x),
                        by=c("SEMA","Effect","Effect_Type")) %>%
  mutate(value_bias=value-truth)

ggplot() +
  geom_line(data=rmst_df_all2, aes(x=mean_x,y=value_bias,color=SEMA)) +
  geom_vline(xintercept=0,color="gray70",lty="dotted") +
  geom_hline(data=comparator_point,aes(yintercept=0),color="gray70",lty="dotted") +
  xlab("Difference in Mean Covariate X Between Target and Comparator Populations") +
  ylab(expression("Bias in " * italic(Delta)[BC] * " if Directly Transported from Comparator to Target Population")) +
  theme_bw() + 
  geom_point(data=comparator_point,aes(x=mean_x,y=0), color="gray60",shape=1,size=3.5) + 
  geom_label(data=close_points,aes(x=mean_x,y=value_bias,label="P2"), color="green",size=3) +
  geom_label(data=far_points,aes(x=mean_x,y=value_bias,label="P3"), color="green",size=3) +
  # guides(fill=guide_legend(nrow=2,byrow=TRUE)) +
  theme(legend.position="bottom", legend.box="vertical",legend.margin=margin(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major = element_line(colour = "gray95")) +
  facet_wrap(~as.factor(Effect),
             labeller=as_labeller(my_labeller))

ggsave("Figure 7_RMST.pdf",plot=last_plot())
