# Load necessary library
library(tidyverse)
library(kableExtra)

mu_P <- 20
beta1 <- 10
beta2_B <- 2 
gamma_B <- 10
gamma_C <- 5

# Define the range of the covariate x
set.seed(1)
x_unif <- runif(n=1000000, -1, 1)

# Make the DGM a pure function
calculate_meandiff <- function(x, mu_P, beta1, beta2_B, beta2_C, gamma_B, gamma_C) {
  # Individual outcomes
  yi_A_P <- mu_P + beta1 * x
  yi_B_P <- mu_P + beta1 * x + gamma_B + beta2_B * x
  yi_C_P <- mu_P + beta1 * x + gamma_C + beta2_C * x
  
  # Individual-level differences
  gamma_B_A <- yi_B_P - yi_A_P
  gamma_C_A <- yi_C_P - yi_A_P
  gamma_B_C <- yi_B_P - yi_C_P
  
  # Population-average conditional treatment effects
  d_B_A_P <- mean(gamma_B_A)
  d_C_A_P <- mean(gamma_C_A)
  d_B_C_P <- mean(gamma_B_C)
  
  # Population-average marginal outcomes
  yi_B_P_mean <- mean(yi_B_P)
  yi_C_P_mean <- mean(yi_C_P)
  yi_A_P_mean <- mean(yi_A_P)
  
  # Marginal contrasts
  Delta_B_A_P <- yi_B_P_mean - yi_A_P_mean
  Delta_C_A_P <- yi_C_P_mean - yi_A_P_mean
  Delta_B_C_P <- yi_B_P_mean - yi_C_P_mean
  
  data.frame(
    d_B_A_P = d_B_A_P,
    d_C_A_P = d_C_A_P,
    d_B_C_P = d_B_C_P,
    Delta_B_A_P = Delta_B_A_P,
    Delta_C_A_P = Delta_C_A_P,
    Delta_B_C_P = Delta_B_C_P
  )
}

j <- 1
myseq <- seq(from = -0.5, to = 0.5, by = 0.05)

meandiff_df <- data.frame(
  mean_x = rep(0, length(myseq)),
  md_cond_BC_SEMA = rep(0, length(myseq)),
  md_cond_BC_noSEMA = rep(0, length(myseq))
)

for (i in myseq) {
  x <- x_unif - i
  print(mean(x))
  x_m <- round(mean(x),2)
  
  # SEMA: beta2_C = 2
  temp_run_sema <- calculate_meandiff(
    x = x, mu_P = mu_P, beta1 = beta1,
    beta2_B = beta2_B, beta2_C = 2,
    gamma_B = gamma_B, gamma_C = gamma_C
  )
  
  # No SEMA: beta2_C = -4
  temp_run_nosema <- calculate_meandiff(
    x = x, mu_P = mu_P, beta1 = beta1,
    beta2_B = beta2_B, beta2_C = -4,
    gamma_B = gamma_B, gamma_C = gamma_C
  )
  
  meandiff_df[j, ] <- cbind(
    x_m,
    temp_run_sema[, "Delta_B_C_P"],
    temp_run_nosema[, "Delta_B_C_P"]
  )
  j <- j + 1
}

meandiff_df_t <- meandiff_df %>%
  pivot_longer(cols = md_cond_BC_SEMA:md_cond_BC_noSEMA) %>%
  mutate(
    name = case_when(
      name == "md_cond_BC_SEMA" ~ "Yes",
      name == "md_cond_BC_noSEMA" ~ "No"
    )
  ) %>%
  rename(SEMA = name, value = value, mean_x = mean_x)

# label effect
meandiff_df_t <- meandiff_df_t %>% mutate(Effect = "Mean Difference (B vs C)")

# per-group selection for comparator / close / far
comparator_point <- meandiff_df_t %>%
  group_by(Effect, SEMA) %>%
  slice(which.min(abs(mean_x - 0))) %>%
  ungroup()

close_points <- meandiff_df_t %>%
  group_by(Effect, SEMA) %>%
  slice(which.min(abs(mean_x - (-0.1)))) %>%
  ungroup()

far_points <- meandiff_df_t %>%
  group_by(Effect, SEMA) %>%
  slice(which.min(abs(mean_x - (-0.4)))) %>%
  ungroup()

comparator_point <- meandiff_df_t %>% filter(mean_x %in% c(0))
close_points <- meandiff_df_t %>% filter(mean_x %in% c(-0.1))
far_points <- meandiff_df_t %>% filter(mean_x %in% c(-0.4))

# Effect plot
ggplot() +
  geom_line(data = meandiff_df_t, aes(x = mean_x, y = value, color = SEMA)) +
  xlab("Difference in Mean Covariate X Between Target and Comparator Populations") +
  ylab("True Mean Difference for B vs. C in Target Population P") +
  theme_bw() +
  geom_vline(xintercept = 0, color = "gray70", lty = "dotted") +
  geom_label(aes(x = 0.18, y = 4.5,
                 label = expression(
                   atop(
                     "1. " * italic(Delta)[BC(AC)] * " identified by MAIC/STC",
                     "(comparator population P1, " * mu[X] == 0 * ")"
                   )
                 )
  ), size = 3.5, color = "gray60") +
  geom_point(data = comparator_point, aes(x = mean_x, y = value), color = "gray60", shape = 1, size = 3.5, fill = "black") +
  geom_label(data = close_points, aes(x = mean_x, y = value, label = "P2"), color = "green", size = 3) +
  geom_label(data = far_points, aes(x = mean_x, y = value, label = "P3"), color = "green", size = 3) +
  geom_label(aes(x = -0.25, y = 5.5, label = expression("2. Counterfactual " * italic(Delta)[BC] * " in target populations P2 and P3")),
             size = 3.5, color = "green") +
  theme(panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major = element_line(colour = "gray95"))

ggsave("FigureC1_MD.pdf", plot = last_plot(), device = cairo_pdf)


## Bias plot

truth_df <- comparator_point %>%
  rename(truth = value) %>%
  select(SEMA, Effect, truth) %>%
  distinct()

meandiff_df_t <- left_join(meandiff_df_t, truth_df, by=c("SEMA","Effect")) %>%
  mutate(value_bias = value - truth)

close_points <- left_join(close_points, truth_df, by=c("SEMA","Effect")) %>%
  mutate(value_bias = value - truth)

far_points <- left_join(far_points, truth_df, by=c("SEMA","Effect")) %>%
  mutate(value_bias = value - truth)

ggplot() +
  geom_line(data=meandiff_df_t, aes(x=mean_x,y=value_bias,color=SEMA)) +
  xlab("Difference in Mean Covariate X Between Target and Comparator Populations") +
  ylab(expression("Bias in " * italic(Delta)[BC] * " if Directly Transported from Comparator to Target Population")) +
  theme_bw() +
  geom_vline(xintercept=0,color="gray70",lty="dotted") + 
  geom_label(aes(x=0.18,y=4.5-5,
                 # label = expression("1. " * Delta[BC(AC)] * " identified by MAIC/STC (circle at " * (mu[X] == 0)*")")
                 label = expression(
                   atop(
                     "1. " * italic(Delta)[BC(AC)] * " identified by MAIC/STC",
                     "(comparator population P1, " * mu[X] == 0 * ")"
                   )
                 )
  ),
  size=3.5,color="gray60") +
  geom_point(data=comparator_point,aes(x=mean_x,y=0), color="gray60",shape=1,size=3.5, fill="black") +  
  geom_label(data=close_points,aes(x=mean_x,y=value_bias,label="P2"), color="green",size=3) +
  geom_label(data=far_points,aes(x=mean_x,y=value_bias,label="P3"), color="green",size=3) +
  geom_label(aes(x=-0.25,y=5.5-5,
                 #label="2. True Δ[BC] in two different target \n populations (P1 and P2)"),
                 label=expression("2. Counterfactual " * italic(Delta)[BC] * " in target populations P2 and P3")),
             size=3.5,
             color="green") +
  theme(panel.grid.minor.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major = element_line(colour = "gray95")) +
  geom_segment(
    aes(x = -0.4, xend = -0.4, y = 0-0.15, yend = as.numeric(far_points[2,6])+0.15),
    inherit.aes = FALSE,
    color = "gray80",
    linewidth = 0.4,
    linetype = "solid",
    arrow = arrow(length = unit(0.3, "cm"))
  ) +
  geom_segment(
    aes(x = -0.1, xend = -0.1, y = 0-0.15, yend = as.numeric(close_points[2,6])+0.15),
    inherit.aes = FALSE,
    color = "gray80",
    linewidth = 0.4,
    linetype = "solid",
    arrow = arrow(length = unit(0.3, "cm"))
  ) +
  annotate(
    "text",
    x = -0.385,
    y = -1,
    label = "Transport bias if SEMA \nis violated = -2.4",
    hjust = 0,
    size = 3,
    color = "gray40"
  ) 

ggsave("Figure5_MD.pdf", plot = last_plot(), device = cairo_pdf)
