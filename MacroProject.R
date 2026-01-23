############################################################
# Working and Retirement Years: A Life-Cycle Approach (SANTIAGO DIAZ ESPITIA)
############################################################
#### LABOR SUPPLY AND WORK DECISIONS ANALYSIS (VECTORIZED) ####
rm(list = ls())
graphics.off()
BASELINE_DISWORK <- 0.4
BASELINE_UNEM_B <- 0.5
packages <- c(
  "ggplot2",
  "gridExtra",
  "reshape2",
  "ineq",
  "tidyverse",
  "Rtauchen",
  "cowplot",
  "grid"
)

# Install missing packages
installed_packages <- rownames(installed.packages())
for (pkg in packages) {
  if (!pkg %in% installed_packages) {
    install.packages(pkg, dependencies = TRUE)
  }
}

# Load packages
invisible(lapply(packages, library, character.only = TRUE))



u_vec <- function(x, gamma) {
  if (gamma != 1) {
    return(((x)^(1-gamma) - 1) / (1-gamma))
  } else {
    return(log(x))
  }
}

b_vec <- function(x, phi, gammab) {
  return(phi * (x + 1.5)^(1-gammab) / (1-gammab))
}

precompute_taxes <- function(y_states, tau) {
  taxes <- numeric(length(y_states))
  
  if (tau == 2) {
    for (i in seq_along(y_states)) {
      if (y_states[i] <= 1) taxes[i] <- 0.05
      else if (y_states[i] <= 2) taxes[i] <- 0.1
      else taxes[i] <- 0.3
    }
  } else if (tau == 1) {
    taxes <- rep(0.1, length(y_states))
  } else {
    taxes <- rep(0, length(y_states))
  }
  
  return(taxes)
}


vfi_lc_fast <- function(
    beta = 0.96,
    R = 1.02, 
    amin = 0,
    amax = 50, 
    Na = 301,
    T = 80,
    gamma = 2, 
    Ret = 46,
    pension = 1,
    y_states = c(1,2,3),
    me_states = c(0.1, 0.2, 0.4),
    s = 1 - c(
      0.013054, 0.014088, 0.015075, 0.016150, 0.017324, 0.018460, 0.019921,
      0.021541, 0.023476, 0.025685, 0.028219, 0.030546, 0.034523, 0.037655,
      0.042211, 0.046538, 0.052311, 0.058338, 0.064645, 0.071961, 0.079677,
      0.089580, 0.100503, 0.112498, 0.125607, 0.139858, 0.155262, 0.171809,
      0.189467, 0.208176, 0.227850, 0.248376, 0.269615, 0.291405, 0.313565,
      1.000000
    ),
    nsim = 1000,
    a0 = 0,
    tau = 0,
    diswork = 0,
    unem_b = 0,
    phi = 1.69,
    gammab = 1.5,
    b_bar = 0,
    tau_me = 0,
    Pi = matrix(c(
      0.9, 0.1, 0,
      0.1, 0.8, 0.1,
      0, 0.1, 0.9
    ), nrow = 3, byrow = TRUE)
    ,
    Pi_me = matrix(c(
      0.8, 0.18, 0.02,
      0.4, 0.4, 0.2,
      0.20, 0.30, 0.50
    ), nrow = 3, byrow = TRUE)) {
  
  agrid <- seq(from = amin, to = amax, length = Na)
  Ny <- length(y_states)
  Nme <- length(me_states)
  
  tax_rates <- precompute_taxes(y_states, tau)

  bequest_values <- b_vec(agrid, phi, gammab)
  
  
  V_retired <- array(0, dim = c(Na, Nme, T - Ret + 2))
  Cpolicy_retired <- array(0, dim = c(Na, Nme, T - Ret + 1))
  Apolicy_retired <- array(0, dim = c(Na, Nme, T - Ret + 1))
  
  # Terminal condition
  for (i in 1:Na) {
    for (me_idx in 1:Nme) {
      V_retired[i, me_idx, (T - Ret + 2)] <- bequest_values[i]
    }
  }
  
  V_retired[agrid < 0, ,(T-Ret+2)] <- -1e10
  
  for (t in (T - Ret + 1):1) {
    for (me_idx in 1:Nme) {
      me_today <- me_states[me_idx]
      
      for (i in 1:Na) {
        a_today <- agrid[i]
        

        c_vec <-  R*a_today + pension - agrid - me_today * (1 - tau_me)
        

        valid <- c_vec > 0
        
        if (sum(valid) > 0) {
          
          u_vals <- rep(-1e10, Na)
          u_vals[valid] <- u_vec(c_vec[valid], gamma)
          
          
          EV_vec <- V_retired[, , (t + 1)] %*% Pi_me[me_idx, ]
          
          
          v_vals <- u_vals + beta * (s[t] * EV_vec + (1 - s[t]) * bequest_values)
          
          
          idx <- which.max(v_vals)
          V_retired[i, me_idx, t] <- v_vals[idx]
          Cpolicy_retired[i, me_idx, t] <- c_vec[idx]
          Apolicy_retired[i, me_idx, t] <- agrid[idx]
        } else {
          V_retired[i, me_idx, t] <- -1e10
          Cpolicy_retired[i, me_idx, t] <- 0
          Apolicy_retired[i, me_idx, t] <- amin
        }
      }
    }
  }
  
  
  V_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Cpolicy_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Apolicy_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Workpolicy <- array(0, dim = c(Na, Ny, (Ret - 1)))
  
  
  t <- Ret - 1
  for (y_idx in 1:Ny) {
    y_today <- y_states[y_idx]
    tax <- tax_rates[y_idx]
    
    for (i in 1:Na) {
      a_today <- agrid[i]
      
      c_no_work <-  R*a_today + unem_b - agrid
      valid_no_work <- c_no_work > 0
      
      v_no_work <- rep(-1e10, Na)
      if (sum(valid_no_work) > 0) {
        u_no_work <- u_vec(c_no_work[valid_no_work], gamma)
        EV_no_work <- V_retired[valid_no_work, , 1] %*% c(1, 0, 0)
        v_no_work[valid_no_work] <- u_no_work + beta * EV_no_work
      }
      
      c_work <- R*a_today + (1 - tax) * y_today - agrid
      valid_work <- c_work > 0
      
      v_work <- rep(-1e10, Na)
      if (sum(valid_work) > 0) {
        u_work <- u_vec(c_work[valid_work], gamma)
        EV_work <- V_retired[valid_work, , 1] %*% c(1, 0, 0)
        v_work[valid_work] <- u_work - diswork + beta * EV_work
      }
      
      idx_no_work <- which.max(v_no_work)
      idx_work <- which.max(v_work)
      
      if (v_work[idx_work] > v_no_work[idx_no_work]) {
        V_work[i, y_idx, t] <- v_work[idx_work]
        Cpolicy_work[i, y_idx, t] <- c_work[idx_work]
        Apolicy_work[i, y_idx, t] <- agrid[idx_work]
        Workpolicy[i, y_idx, t] <- 1
      } else {
        V_work[i, y_idx, t] <- v_no_work[idx_no_work]
        Cpolicy_work[i, y_idx, t] <- c_no_work[idx_no_work]
        Apolicy_work[i, y_idx, t] <- agrid[idx_no_work]
        Workpolicy[i, y_idx, t] <- 0
      }
    }
  }
  
  for (t in (Ret - 2):1) {
    for (y_idx in 1:Ny) {
      y_today <- y_states[y_idx]
      tax <- tax_rates[y_idx]
      
      for (i in 1:Na) {
        a_today <- agrid[i]
        
        
        c_no_work <- R*a_today + unem_b - agrid
        valid_no_work <- c_no_work > 0
        
        v_no_work <- rep(-1e10, Na)
        if (sum(valid_no_work) > 0) {
          u_no_work <- u_vec(c_no_work[valid_no_work], gamma)
          EV_no_work <- V_work[valid_no_work, , (t + 1)] %*% Pi[y_idx, ]
          v_no_work[valid_no_work] <- u_no_work + beta * EV_no_work
        }
        
        
        c_work <- R*a_today + (1 - tax) * y_today - agrid
        valid_work <- c_work > 0
        
        v_work <- rep(-1e10, Na)
        if (sum(valid_work) > 0) {
          u_work <- u_vec(c_work[valid_work], gamma)
          EV_work <- V_work[valid_work, , (t + 1)] %*% Pi[y_idx, ]
          v_work[valid_work] <- u_work - diswork + beta * EV_work
        }
        

        idx_no_work <- which.max(v_no_work)
        idx_work <- which.max(v_work)
        
        if (v_work[idx_work] > v_no_work[idx_no_work]) {
          V_work[i, y_idx, t] <- v_work[idx_work]
          Cpolicy_work[i, y_idx, t] <- c_work[idx_work]
          Apolicy_work[i, y_idx, t] <- agrid[idx_work]
          Workpolicy[i, y_idx, t] <- 1
        } else {
          V_work[i, y_idx, t] <- v_no_work[idx_no_work]
          Cpolicy_work[i, y_idx, t] <- c_no_work[idx_no_work]
          Apolicy_work[i, y_idx, t] <- agrid[idx_no_work]
          Workpolicy[i, y_idx, t] <- 0
        }
      }
    }
  }
  

  n_sim <- nsim
  a_sim_all <- matrix(0, nrow = n_sim, ncol = T + 1)
  c_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  y_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  me_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  work_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  
  set.seed(1)
  for (sim in 1:n_sim) {
    a_sim <- numeric(T + 1)
    c_sim <- numeric(T)
    y_sim <- numeric(T)
    me_sim <- numeric(T)
    work_sim <- numeric(T)
    y_idx <- 2
    
    a_sim[1] <- a0
    
    for (t in 1:(Ret - 1)) {
      idx_des <- which.min(abs(agrid - a_sim[t]))
      work_sim[t] <- Workpolicy[idx_des, y_idx, t]
      a_sim[(t + 1)] <- Apolicy_work[idx_des, y_idx, t]
      
      if (work_sim[t] == 1) {
        y_sim[t] <- y_states[y_idx]
        tax <- tax_rates[y_idx]
        c_sim[t] <- R*a_sim[t] + (1 - tax) * y_sim[t] - a_sim[(t + 1)]
      } else {
        y_sim[t] <- unem_b
        c_sim[t] <- R*a_sim[t] + y_sim[t] - a_sim[(t + 1)]
      }
      
      y_idx <- sample(1:Ny, size = 1, prob = Pi[y_idx, ])
    }
    
    for (t in Ret:T) {
      if (t == Ret) {
        me_idx <- sample(1:Nme, size = 1, prob = c(1, 0, 0))
      }
      
      idx_des <- which.min(abs(agrid - a_sim[t]))
      a_sim[(t + 1)] <- Apolicy_retired[idx_des, me_idx, (t - (Ret - 1))]
      
      y_sim[t] <- pension
      work_sim[t] <- 0
      me_sim[t] <- me_states[me_idx]
      c_sim[t] <- R*a_sim[t] + y_sim[t] - a_sim[(t + 1)] - me_sim[t] * (1 - tau_me)
      
      me_idx <- sample(1:Nme, size = 1, prob = Pi_me[me_idx, ])
    }
    
    a_sim_all[sim, ] <- a_sim
    c_sim_all[sim, ] <- c_sim
    y_sim_all[sim, ] <- y_sim
    me_sim_all[sim, ] <- me_sim
    work_sim_all[sim, ] <- work_sim
  }
  
  
  return(list(
    V_work = V_work,
    Cpolicy_work = Cpolicy_work,
    Apolicy_work = Apolicy_work,
    V_retired = V_retired,
    Cpolicy_retired = Cpolicy_retired,
    Apolicy_retired = Apolicy_retired,
    WorkPolicy = Workpolicy,
    a_sim_all = a_sim_all,
    c_sim_all = c_sim_all,
    y_sim_all = y_sim_all,
    me_sim_all = me_sim_all,
    work_sim_all = work_sim_all,
    agrid = agrid,
    y_states = y_states,
    me_states = me_states
  ))
}

##### Initial Simulations ####
"R*Beta<1 as the only possibility in order to have a stationary wealth distribution."

cat("Running baseline model...\n")
T<-80
Ret<-46
d = (T-Ret+1)
rep(1,d)
results_baseline <- vfi_lc_fast(unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK)

"When being constrained even if I would like to get into debt I will not be able to do it, therefore
consumption will not follow the expected decreasing path w/o uncertainty."


ages<-1:T
ages_asset<-1:(T+1)
avg_c <- colMeans(results_baseline$c_sim_all)
avg_y <- colMeans(results_baseline$y_sim_all)
avg_a <- colMeans(results_baseline$a_sim_all)
avg_me <- colMeans(results_baseline$me_sim_all)
avg_work <- colMeans(results_baseline$work_sim_all)
max(results_baseline$a_sim_all)


df_lifecycle <- data.frame(
  Age = c((ages+19), (ages+19), (ages+19), (ages_asset+19)),
  Value = c(avg_c, avg_y, avg_me, avg_a),
  Variable = c(
    rep("Consumption", length(ages)),
    rep("Labor Income", length(ages)),
    rep("Medical Expenditures", length(ages)),
    rep("Asset Holdings", length(ages_asset))
  )
)


df_lifecycle$Variable <- factor(df_lifecycle$Variable, 
                                levels = c("Labor Income", "Medical Expenditures", 
                                           "Asset Holdings", "Consumption"))

ggplot(df_lifecycle, aes(x = Age, y = Value, color = Variable, linetype = Variable)) +
  geom_line(linewidth = 1.2) +
  geom_vline(xintercept = 65, linetype = "dashed", color = "gray50", linewidth = 0.8) +
  scale_color_manual(values = c("Labor Income" = "darkgreen",
                                "Medical Expenditures" = "darkorange",
                                "Asset Holdings" = "darkred",
                                "Consumption" = "darkblue")) +
  scale_linetype_manual(values = c("Labor Income" = "solid",
                                   "Medical Expenditures" = "solid",
                                   "Asset Holdings" = "solid",
                                   "Consumption" = "solid")) +
  labs(
    title = "Life-Cycle Profiles (Average)",
    x = "Age",
    y = "Average Level",
    color = "",
    linetype = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    legend.key.width = unit(1.5, "cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  ) +
  annotate("text", x = 65, y = max(df_lifecycle$Value) * 0.95, 
           label = "Retirement", hjust = -0.1, color = "gray50", size = 4)



df_lifecycle_facet <- df_lifecycle

ggplot(df_lifecycle_facet, aes(x = Age, y = Value)) +
  geom_line(aes(color = Variable), linewidth = 1.2) +
  geom_vline(xintercept = 65, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  facet_wrap(~ Variable, scales = "free_y", ncol = 2) +
  labs(
    title = "Life-Cycle Profiles (Average)",
    subtitle = "",
    x = "Age",
    y = "Average Level",
    caption = ""
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5, color = "gray40"),
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 11),
    strip.background = element_rect(fill = "gray95", color = NA),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(hjust = 0, color = "gray40", size = 10)
  )


df_retired <- data.frame(
  Assets = rep(results_baseline$agrid, 3),
  Value = c(results_baseline$V_retired[,1,2],
            results_baseline$V_retired[,2,2],
            results_baseline$V_retired[,3,2]),
  MedicalExpenditure = rep(c("Low Medical Exp.", "Medium Medical Exp.", "High Medical Exp."), 
                           each = length(results_baseline$agrid))
)

df_retired$MedicalExpenditure <- factor(df_retired$MedicalExpenditure,
                                        levels = c("Low Medical Exp.", "Medium Medical Exp.", "High Medical Exp."))

ggplot(df_retired, aes(x = Assets, y = Value, color = MedicalExpenditure)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c("Low Medical Exp." = "darkorange",
                                "Medium Medical Exp." = "darkgreen",
                                "High Medical Exp." = "darkblue")) +
  labs(
    title = "Value Function at Age 66",
    x = "Assets",
    y = "Value",
    color = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )


df_work <- data.frame(
  Assets = rep(results_baseline$agrid, 3),
  Value = c(results_baseline$V_work[,1,45],
            results_baseline$V_work[,2,45],
            results_baseline$V_work[,3,45]),
  Income = rep(c("Low Income", "Medium Income", "High Income"), 
               each = length(results_baseline$agrid))
)

df_work$Income <- factor(df_work$Income,
                         levels = c("Low Income", "Medium Income", "High Income"))

ggplot(df_work, aes(x = Assets, y = Value, color = Income)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c("Low Income" = "darkorange",
                                "Medium Income" = "darkgreen",
                                "High Income" = "darkblue")) +
  labs(
    title = "Value Function at Age 45",
    x = "Assets",
    y = "Value",
    color = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )





df_work_policy <- data.frame(
  Assets = rep(results_baseline$agrid, 3),
  Work = c(results_baseline$WorkPolicy[,1,45],
            results_baseline$WorkPolicy[,2,45],
            results_baseline$WorkPolicy[,3,45]),
  Income = rep(c("Low Income", "Medium Income", "High Income"), 
               each = length(results_baseline$agrid))
)

df_work_policy$Income <- factor(df_work_policy$Income,
                         levels = c("Low Income", "Medium Income", "High Income"))

ggplot(df_work_policy, aes(x = Assets, y = Work, color = Income)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c("Low Income" = "darkorange",
                                "Medium Income" = "darkgreen",
                                "High Income" = "darkblue")) +
  labs(
    title = "Work Policy at Age 64",
    x = "Assets",
    y = "Value",
    color = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )




df_work_policy <- data.frame(
  Assets = rep(results_baseline$agrid, 3),
  Work = c(results_baseline$Cpolicy_work[,1,20],
           results_baseline$Cpolicy_work[,2,20],
           results_baseline$Cpolicy_work[,3,20]),
  Income = rep(c("Low Income", "Medium Income", "High Income"), 
               each = length(results_baseline$agrid))
)

df_work_policy$Income <- factor(df_work_policy$Income,
                                levels = c("Low Income", "Medium Income", "High Income"))

ggplot(df_work_policy, aes(x = Assets, y = Work, color = Income)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c("Low Income" = "darkorange",
                                "Medium Income" = "darkgreen",
                                "High Income" = "darkblue")) +
  labs(
    title = "Work Policy at Age 64",
    x = "Assets",
    y = "Value",
    color = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )





q_c <- apply(results_baseline$c_sim_all, 2, quantile, probs = c(0.25, 0.5, 0.75))

q_y <- apply(results_baseline$y_sim_all, 2, quantile, probs = c(0.25, 0.5, 0.75))

q_a <- apply(results_baseline$a_sim_all, 2, quantile, probs = c(0.25, 0.5, 0.75))


q_me <- apply(results_baseline$me_sim_all, 2, quantile, probs = c(0.25, 0.5, 0.75))


df_quantiles <- data.frame(
  Age = rep(c(ages + 19, ages + 19, ages_asset + 19, ages + 19), each = 3),
  Value = c(
    as.vector(q_c),
    as.vector(q_y),
    as.vector(q_a),
    as.vector(q_me)
  ),
  Quantile = rep(c("25th", "50th", "75th"), 
                 times = length(ages) + length(ages) + length(ages_asset) + length(ages)),
  Variable = c(
    rep("Consumption", length(ages) * 3),
    rep("Labor Income", length(ages) * 3),
    rep("Asset Holdings", length(ages_asset) * 3),
    rep("Medical Expenditures", length(ages) * 3)
  )
)


df_quantiles$Variable <- factor(df_quantiles$Variable, 
                                levels = c("Labor Income", "Medical Expenditures", 
                                           "Asset Holdings", "Consumption"))
df_quantiles$Quantile <- factor(df_quantiles$Quantile, 
                                levels = c("25th", "50th", "75th"))


ggplot(df_quantiles, aes(x = Age, y = Value, color = Quantile, linetype = Quantile)) +
  geom_line(linewidth = 1.1) +
  geom_vline(xintercept = 65, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  facet_wrap(~ Variable, scales = "free_y", ncol = 2) +
  scale_color_manual(values = c("25th" = "#2E86AB", 
                                "50th" = "#A23B72", 
                                "75th" = "#F18F01")) +
  scale_linetype_manual(values = c("25th" = "dotted", 
                                   "50th" = "solid", 
                                   "75th" = "dashed")) +
  labs(
    title = "Life-Cycle Profiles: Distribution Across Individuals",
    subtitle = "Quantiles of each variable at each age",
    x = "Age",
    y = "Level",
    color = "Quantile",
    linetype = "Quantile"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 11),
    strip.background = element_rect(fill = "gray95", color = NA),
    panel.grid.minor = element_blank(),
    legend.key.width = unit(1.5, "cm")
  )

results_baseline_die <- vfi_lc_fast(unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK)
results_baseline_surv <- vfi_lc_fast(s=rep(1,d),unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK)
colMeans(results_baseline_die$a_sim_all)
colMeans(results_baseline_surv$a_sim_all)

mean_a_die  <- colMeans(results_baseline_die$a_sim_all)
mean_a_surv <- colMeans(results_baseline_surv$a_sim_all)

mean_a_die  <- colMeans(results_baseline_die$a_sim_all)
mean_a_surv <- colMeans(results_baseline_surv$a_sim_all)

df_assets <- data.frame(
  Age = c(seq_along(mean_a_die)+19, seq_along(mean_a_surv)+19),
  Value = c(mean_a_die, mean_a_surv),
  Scenario = c(
    rep("With death risk", length(mean_a_die)),
    rep("Certain survival", length(mean_a_surv))
  )
)

df_assets$Scenario <- factor(df_assets$Scenario, 
                             levels = c("With death risk", "Certain survival"))

ggplot(df_assets, aes(x = Age, y = Value, color = Scenario, linetype = Scenario)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = c("With death risk" = "#d62728",
                                "Certain survival" = "#1f77b4")) +
  scale_linetype_manual(values = c("With death risk" = "solid",
                                   "Certain survival" = "dashed")) +
  labs(
    title = "Asset Accumulation Comparison",
    x = "Age",
    y = "Assets",
    color = "",
    linetype = ""
  ) +
  ggtitle("Life-Cycle Asset Accumulation (Average)") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    legend.key.width = unit(1.5, "cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )




n_paths <- 50
ages_asset <- 1:(T+1)


df_assets <- data.frame(
  Age = rep(ages_asset+19, n_paths),
  Assets = c(t(results_baseline$a_sim_all[1:n_paths, ])),
  SimID = rep(1:n_paths, each = length(ages_asset))
)


avg_assets <- colMeans(results_baseline$a_sim_all)
df_avg <- data.frame(Age = ages_asset, Assets = avg_assets)


 ggplot() +
  geom_line(data = df_assets, 
            aes(x = Age, y = Assets, group = SimID), 
            alpha = 0.2, linewidth = 0.5, color = "steelblue") +
  geom_line(data = df_avg, 
            aes(x = Age+19, y = Assets), 
            color = "darkred", linewidth = 1.5, linetype = "solid") +
  geom_vline(xintercept = 65, linetype = "dashed", color = "gray50", linewidth = 0.8) +
  labs(
    title = "Individual Asset Accumulation Paths",
    subtitle = sprintf("Showing %d simulated individuals (red line = average)", n_paths),
    x = "Age",
    y = "Assets"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  ) +
  annotate("text", x = 65, y = max(df_assets$Assets) * 0.95, 
           label = "Retirement", hjust = -0.1, color = "gray50", size = 4)

dim(results_baseline$a_sim_all)

### PERCENTILES OF ASSETS AT AGES 35 AND 80 ###

assets_age_35 <- results_baseline$a_sim_all[, 16]
assets_age_80 <- results_baseline$a_sim_all[, 61]

percentiles <- c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)

pct_age_35 <- quantile(assets_age_35, probs = percentiles, na.rm = TRUE)
pct_age_80 <- quantile(assets_age_80, probs = percentiles, na.rm = TRUE)

percentile_table <- data.frame(
  Percentile = paste0(percentiles * 100, "%"),
  Age_35 = round(pct_age_35, 2),
  Age_80 = round(pct_age_80, 2)
)

print(percentile_table, row.names = FALSE)

colnames(percentile_table) <- c("Percentile", "Age 35", "Age 80")

grid.newpage()

pushViewport(viewport(
  layout = grid.layout(
    nrow = 2, ncol = 1,
    heights = unit(c(0.6, 9.4), "cm")
  )
))

# Title
grid.text(
  "Asset Distribution Percentiles at Ages 35 and 80",
  vp = viewport(layout.pos.row = 1),
  gp = gpar(fontsize = 16, fontface = "bold")
)

tt <- ttheme_default()

# Table
grid.table(
  percentile_table,
  rows = NULL,
  theme = tt,
  vp = viewport(layout.pos.row = 2)
)



#### Value and Policy Functions ####
 
ages <- c(1, 45, 46)  
age_labels <- c("Age 20 (Working Year)", "Age 64 (Working Year)", "Age 65 (Retired)")
 
 
 all_plots <- list()
 
 for(i in 1:3) {
   age_idx <- ages[i]
   
   if(i <= 2) { 
     df_v <- data.frame(
       Assets = rep(results_baseline$agrid, 3),
       Value = c(results_baseline$V_work[,1,age_idx],
                 results_baseline$V_work[,2,age_idx],
                 results_baseline$V_work[,3,age_idx]),
       Income = rep(c("Low", "Medium", "High"), each = length(results_baseline$agrid))
     )
     
     p1 <- ggplot(df_v, aes(x = Assets, y = Value, color = Income)) +
       geom_line(linewidth = 1) +
       labs(title = "Value Function", x = "Assets", y = "") +
       theme_minimal() + theme(legend.position = "bottom")
     
     df_c <- data.frame(
       Assets = rep(results_baseline$agrid, 3),
       Consumption = c(results_baseline$Cpolicy_work[,1,age_idx],
                       results_baseline$Cpolicy_work[,2,age_idx],
                       results_baseline$Cpolicy_work[,3,age_idx]),
       Income = rep(c("Low", "Medium", "High"), each = length(results_baseline$agrid))
     )
     
     p2 <- ggplot(df_c, aes(x = Assets, y = Consumption, color = Income)) +
       geom_line(linewidth = 1) +
       labs(title = "Consumption", x = "Assets", y = "") +
       theme_minimal() + theme(legend.position = "bottom")
     
     df_l <- data.frame(
       Assets = rep(results_baseline$agrid, 3),
       Labor = c(results_baseline$WorkPolicy[,1,age_idx],
                 results_baseline$WorkPolicy[,2,age_idx],
                 results_baseline$WorkPolicy[,3,age_idx]),
       Income = rep(c("Low", "Medium", "High"), each = length(results_baseline$agrid))
     )
     
     p3 <- ggplot(df_l, aes(x = Assets, y = Labor, color = Income)) +
       geom_line(linewidth = 1) +
       labs(title = "Labor Participation", x = "Assets", y = "") +
       theme_minimal() + theme(legend.position = "bottom")
     
     df_a <- data.frame(
       Assets = rep(results_baseline$agrid, 3),
       NextAssets = c(results_baseline$Apolicy_work[,1,age_idx],
                      results_baseline$Apolicy_work[,2,age_idx],
                      results_baseline$Apolicy_work[,3,age_idx]),
       Income = rep(c("Low", "Medium", "High"), each = length(results_baseline$agrid))
     )
     
     p4 <- ggplot(df_a, aes(x = Assets, y = NextAssets, color = Income)) +
       geom_line(linewidth = 1) +
       labs(title = "Assets (t+1)", x = "Assets", y = "") +
       theme_minimal() + theme(legend.position = "bottom")
     
   } else { 
     df_v <- data.frame(
       Assets = rep(results_baseline$agrid, 3),
       Value = c(results_baseline$V_retired[,1,1],
                 results_baseline$V_retired[,2,1],
                 results_baseline$V_retired[,3,1]),
       MedExp = rep(c("Low", "Medium", "High"), each = length(results_baseline$agrid))
     )
     
     p1 <- ggplot(df_v, aes(x = Assets, y = Value, color = MedExp)) +
       geom_line(linewidth = 1) +
       labs(title = "Value Function", x = "Assets", y = "", color = "Medical Exp.") +
       theme_minimal() + theme(legend.position = "bottom")
     
     # Consumption Policy
     df_c <- data.frame(
       Assets = rep(results_baseline$agrid, 3),
       Consumption = c(results_baseline$Cpolicy_retired[,1,1],
                       results_baseline$Cpolicy_retired[,2,1],
                       results_baseline$Cpolicy_retired[,3,1]),
       MedExp = rep(c("Low", "Medium", "High"), each = length(results_baseline$agrid))
     )
     
     p2 <- ggplot(df_c, aes(x = Assets, y = Consumption, color = MedExp)) +
       geom_line(linewidth = 1) +
       labs(title = "Consumption", x = "Assets", y = "", color = "Medical Exp.") +
       theme_minimal() + theme(legend.position = "bottom")
     
     
     p3 <- ggplot() + theme_void() + 
       annotate("text", x = 0.5, y = 0.5, label = "Not Working\n(Retired)", size = 6)
     
  
     df_a <- data.frame(
       Assets = rep(results_baseline$agrid, 3),
       NextAssets = c(results_baseline$Apolicy_retired[,1,1],
                      results_baseline$Apolicy_retired[,2,1],
                      results_baseline$Apolicy_retired[,3,1]),
       MedExp = rep(c("Low", "Medium", "High"), each = length(results_baseline$agrid))
     )
     
     p4 <- ggplot(df_a, aes(x = Assets, y = NextAssets, color = MedExp)) +
       geom_line(linewidth = 1) +
       labs(title = "Assets (t+1)", x = "Assets", y = "", color = "Medical Exp.") +
       theme_minimal() + theme(legend.position = "bottom")
   }
   
   
   all_plots[[i]] <- grid.arrange(p1, p2, p3, p4, ncol = 2, top = age_labels[i])
 } 
 
 
 
#### Pension Generosity Effects #####


cat("Analyzing pension generosity effects...\n")

pension_grid <- seq(0, 2, by=0.2)
n_pension <- length(pension_grid)


work_prob_40_45 <- numeric(n_pension)
work_prob_35_39 <- numeric(n_pension)
work_prob_30_34 <- numeric(n_pension)
work_prob_1_20 <- numeric(n_pension)
work_prob_all <- numeric(n_pension)
effective_ret_ages <- numeric(n_pension)
mean_assets_at_46 <- numeric(n_pension)

for(i in seq_along(pension_grid)) {
  cat(sprintf("  Pension level: %.1f\n", pension_grid[i]))
  res <- vfi_lc_fast(pension = pension_grid[i],unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK)
  
  work_prob_40_45[i] <- mean(res$work_sim_all[, 40:45])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_1_20[i] <- mean(res$work_sim_all[, 1:20])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets_at_46[i] <- mean(res$a_sim_all[, 46])
  
  lfp_temp <- colMeans(res$work_sim_all)
  eff_ret <- which(lfp_temp[1:(Ret-1)] < 0.5)[1]
  effective_ret_ages[i] <- ifelse(is.na(eff_ret), Ret, eff_ret)
}

df_pension <- data.frame(
  pension = rep(pension_grid, 4),
  work_prob = c(work_prob_1_20,work_prob_30_34, work_prob_35_39, work_prob_40_45),
  age_group = rep(c("Ages 20-39","Ages 49-53", "Ages 54-58", "Ages 59-64"), each = n_pension)
)

ggplot(df_pension, aes(x = pension, y = work_prob, color = age_group)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  labs(title = "Labor Force Participation Rate by Pension Generosity",
       x = "Pension Level",
       y = "Rate",
       color = "Age Group") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )+
  theme(legend.position = "bottom")

df_ret_age <- data.frame(
  pension = pension_grid, 
  eff_ret_age = effective_ret_ages,
  mean_assets = mean_assets_at_46
)


ggplot(df_ret_age, aes(x = pension, y = mean_assets)) +
  geom_line(size = 1.2, color = "darkblue") +
  geom_point(size = 3, color = "darkblue") +
  labs(title = "Mean Assets at Age 65",
       x = "Pension Level",
       y = "Assets") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )


#### Bequests and Labor Supply #####

cat("Analyzing bequest importance effects...\n")

phi_grid <- seq(0, 5, by=0.8)
n_phi <- length(phi_grid)


work_prob_40_45 <- numeric(n_phi)
work_prob_35_39 <- numeric(n_phi)
work_prob_30_34 <- numeric(n_phi)
work_prob_20_33 <- numeric(n_phi)
work_prob_1_20 <- numeric(n_phi)
work_prob_all <- numeric(n_phi)
effective_ret_ages <- numeric(n_phi)
mean_assets_at_46 <- numeric(n_phi)

for(i in seq_along(phi_grid)) {
  cat(sprintf(" Bequest Preference Parameter: %.1f\n", phi_grid[i]))
  res <- vfi_lc_fast(phi = phi_grid[i],unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK)
  
  work_prob_40_45[i] <- mean(res$work_sim_all[, 40:45])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_20_33[i] <- mean(res$work_sim_all[, 20:33])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets_at_46[i] <- mean(res$a_sim_all[, 46])

}

df_phi <- data.frame(
  phi = rep(phi_grid, 4),
  work_prob = c(work_prob_20_33,work_prob_30_34, work_prob_35_39, work_prob_40_45),
  age_group = rep(c("Ages 39-52","Ages 49-53", "Ages 54-58", "Ages 59-64"), each = n_phi)
)

ggplot(df_phi, aes(x = phi, y = work_prob, color = age_group)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  labs(title = "Labor Force Participation Rate by Bequest Preference",
       x = expression(phi),
       y = "Rate",
       color = "Age Group") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.6)
  )+
  theme(legend.position = "bottom")

ggplot(data.frame(phi = phi_grid, mean_assets = mean_assets_at_46), aes(x = phi, y = mean_assets)) +
  geom_line(size = 1.2, color = "darkblue") +
  geom_point(size = 3, color = "darkblue") +
  labs(title = "Mean Assets at Age 65",
       x = expression(phi),
       y = "Assets") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )


#### Precautionary Savings Motive ####


cat("\nDecomposing precautionary savings motives...\n")


results_baseline <- vfi_lc_fast(pension = 1.5,unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK)

res_no_me_risk <- vfi_lc_fast(pension = 1.5,unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK,me_states= rep(mean(c(0.1,0.1,0.1)),3)) # No medical risk

res_no_income_risk <- vfi_lc_fast(pension = 1.5,unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK,y_states = c(2, 2, 2)) # No income risk

df_precautionary <- data.frame(
  age = rep(1:(T+1), 3),
  assets = c(colMeans(results_baseline$a_sim_all[, 1:(T+1)]),
             colMeans(res_no_me_risk$a_sim_all[, 1:(T+1)]),
             colMeans(res_no_income_risk$a_sim_all[, 1:(T+1)])),
  scenario = rep(c("Baseline (Both Risks)", "No Medical Risk", "No Income Risk"), 
                 each = (T+1))
)

p_precautionary <- ggplot(df_precautionary, aes(x = age+19, y = assets, 
                                                color = scenario)) +
  geom_line(size = 1.2) +
  geom_vline(xintercept = 65, linetype = "dashed", alpha = 0.5) +
  labs(title = "Precautionary Savings by Risk Source",
       subtitle = "Which risk drives saving behavior?",
       x = "Age", 
       y = "Mean Assets", 
       color = "Scenario",
       caption = "Note: Pension benefit set to 1.5, Medical State to 0.1 and Income to 2") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "bottom",
    plot.caption = element_text(hjust = 0, size = 10, color = "gray50")
  )
p_precautionary

#### Effect of Increasing Risk Aversion ####


cat("Analyzing Risk Aversion Effects...\n")

riskav_grid <- c(seq(1, 5, by=0.5))
n_riskav <- length(riskav_grid)


work_prob_40_45 <- numeric(n_riskav)
work_prob_35_39 <- numeric(n_riskav)
work_prob_30_34 <- numeric(n_riskav)
work_prob_1_20 <- numeric(n_riskav)
work_prob_all <- numeric(n_riskav)
mean_assets <- numeric(n_riskav)

for(i in seq_along(riskav_grid)) {
  cat(sprintf(" Risk Aversion : %.1f\n", riskav_grid[i]))
  res <- vfi_lc_fast(gamma = riskav_grid[i] , unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK)
  work_prob_40_45[i] <- mean(res$work_sim_all[, 40:45])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_1_20[i] <- mean(res$work_sim_all[, 1:20])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets[i] <- mean(res$a_sim_all)
  
}

df_ret <- data.frame(
  riskav = rep(riskav_grid, 4),
  work_prob = c(work_prob_1_20,work_prob_30_34, work_prob_35_39, work_prob_40_45),
  age_group = rep(c("Ages 20-39","Ages 49-53", "Ages 54-58", "Ages 59-64"), each = n_riskav)
)

ggplot(df_ret, aes(x = riskav, y = work_prob, color = age_group)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  labs(title = "Labor Force Participation Rate by Degree of Risk Aversion",
       x = expression(gamma),
       y = "Rate",
       color = "Age Group") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )+
  theme(legend.position = "bottom")

ggplot(data.frame(disfact = riskav_grid, mean_assets = mean_assets), 
       aes(x = disfact, y = mean_assets)) +
  geom_line(linewidth = 1.2, color = "darkblue") +
  geom_point(size = 3, color = "darkblue") +
  labs(title = "Mean Assets by Risk Aversion",
       x = expression(gamma),
       y = "Mean Assets") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )



#### Effect of Increasing the Discount Rate ####

disfact_grid <- seq(0.8,0.99, by=0.03)
n_disfact <- length(disfact_grid)


work_prob_40_45 <- numeric(n_disfact)
work_prob_35_39 <- numeric(n_disfact)
work_prob_30_34 <- numeric(n_disfact)
work_prob_1_20 <- numeric(n_disfact)
work_prob_all <- numeric(n_disfact)
mean_assets <- numeric(n_disfact)

for(i in seq_along(disfact_grid)) {
  cat(sprintf("Discount Factor : %.3f\n", disfact_grid[i]))
  res <- vfi_lc_fast(gamma = disfact_grid[i] , unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK)
  work_prob_40_45[i] <- mean(res$work_sim_all[, 40:45])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_1_20[i] <- mean(res$work_sim_all[, 1:20])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets[i] <- mean(res$a_sim_all)
  
}

df_ret <- data.frame(
  disfact = rep(disfact_grid, 4),
  work_prob = c(work_prob_1_20,work_prob_30_34, work_prob_35_39, work_prob_40_45),
  age_group = rep(c("Ages 20-39","Ages 49-53", "Ages 54-58", "Ages 59-64"), each = n_disfact)
)

ggplot(df_ret, aes(x = disfact, y = work_prob, color = age_group)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  labs(title = "Labor Force Participation Rate by Discount Factor",
       x = expression(beta),
       y = "Rate",
       color = "Age Group") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )+
  theme(legend.position = "bottom")


ggplot(data.frame(disfact = disfact_grid, mean_assets = mean_assets), 
       aes(x = disfact, y = mean_assets)) +
  geom_line(linewidth = 1.2, color = "darkblue") +
  geom_point(size = 3, color = "darkblue") +
  labs(title = "Mean Assets by Discount Factor",
       x = expression(beta),
       y = "Mean Assets") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )

#### Co-Payment for Medical Expenditures Analysis ####


taume_grid <- seq(0, 1, by=0.2)
n_taume <- length(taume_grid)


work_prob_40_44 <- numeric(n_taume)
work_prob_35_39 <- numeric(n_taume)
work_prob_30_34 <- numeric(n_taume)
work_prob_1_33 <- numeric(n_taume)
work_prob_1_20 <- numeric(n_taume)
work_prob_all <- numeric(n_taume)
mean_assets_at_46 <- numeric(n_taume)
mean_assets_at_20 <- numeric(n_taume)

for(i in seq_along(taume_grid)) {
  cat(sprintf(" Co-payment for Medical Expenses: %.1f\n", taume_grid[i]))
  res <- vfi_lc_fast(tau_me =taume_grid[i], unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK)
  
  work_prob_40_44[i] <- mean(res$work_sim_all[, 40:45])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_1_20[i] <- mean(res$work_sim_all[, 1:33])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets_at_46[i] <- mean(res$a_sim_all[, 46])
  mean_assets_at_20[i] <- mean(res$a_sim_all[, 20])
  
}

df_med <- data.frame(
  taume = rep(taume_grid, 3),
  work_prob = c(work_prob_1_20, work_prob_35_39, work_prob_40_44),
  age_group = rep(c("Ages 20-52", "Ages 54-58", "Ages 59-64"), each = n_taume)
)

ggplot(df_med, aes(x = taume, y = work_prob, color = age_group)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  labs(title = "Labor Force Participation by Medical Co-payment Rate",
       x = expression(tau[m]),
       y = "Labor Force Participation Rate",
       color = "Age Group") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )+
  theme(legend.position = "bottom")

ggplot(
  df_med |>
    dplyr::group_by(age_group) |>
    dplyr::mutate(
      trend = work_prob - work_prob[taume == min(taume)]
    ),
  aes(x = taume, y = trend)
) +
  geom_hline(yintercept = 0, color = "gray65", linewidth = 0.4) +
  geom_line(linewidth = 1.3, color = "steelblue") +
  facet_wrap(~ age_group, nrow = 1) +
  labs(
    title = "Response of Labor Force Participation to Medical Co-payment Rates",
    x = expression(tau[m]),
    y = "Change in Labor Force Participation Rate"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )



library(ggplot2)
library(tidyr)

df_med_assets <- data.frame(
  taume = taume_grid,
  Age_46 = mean_assets_at_46,
  Age_20 = mean_assets_at_20
)

df_long <- df_med_assets %>%
  pivot_longer(cols = c(Age_46, Age_20), 
               names_to = "Age_Group", 
               values_to = "Mean_Assets")

ggplot(df_long, aes(x = taume, y = Mean_Assets,
                    color = Age_Group, group = Age_Group)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  scale_color_discrete(
    labels = c("Age_46" = "Age 65",
               "Age_20" = "Age 39")
  ) +
  labs(
    title = "Mean Assets by Age Group",
    x = expression(tau[m]),
    y = "Mean Assets",
    color = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.background = element_blank(),
    legend.key = element_blank()
  )



#### What is the effect of a progressive income tax on Labor Supply####


tax_grid <- seq(0, 2, by=1)
n_tax <- length(tax_grid)

age_groups <- list(
  "Ages 20-43" = 1:24,
  "Ages 44-48" = 25:29,
  "Ages 49-53" = 30:34,
  "Ages 54-58" = 35:39,
  "Ages 59-64" = 40:45
)


quantiles_to_calc <- c(0.1, 0.25, 0.5, 0.75, 0.9)
n_age_groups <- length(age_groups)


asset_quantiles_by_age <- array(NA, 
                                dim = c(n_tax, n_age_groups, length(quantiles_to_calc)),
                                dimnames = list(
                                  tax = paste0("tau_", tax_grid),
                                  age_group = names(age_groups),
                                  quantile = paste0("q", quantiles_to_calc * 100)
                                ))

work_prob_40_45 <- numeric(n_tax)
work_prob_35_39 <- numeric(n_tax)
work_prob_30_34 <- numeric(n_tax)
work_prob_25_29 <- numeric(n_tax)
work_prob_20_24 <- numeric(n_tax)
work_prob_all <- numeric(n_tax)
mean_assets_at_46 <- numeric(n_tax)

for(i in seq_along(tax_grid)) {
  cat(sprintf("Tax Scheme: %.1f\n", tax_grid[i]))
  res <- vfi_lc_fast(tau = tax_grid[i],unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK)
  
  work_prob_20_24[i] <- mean(res$work_sim_all[, 1:24])
  work_prob_25_29[i] <- mean(res$work_sim_all[, 25:29])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_40_45[i] <- mean(res$work_sim_all[, 40:45])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets_at_46[i] <- mean(res$a_sim_all[, 46])
  
  # Calculate quantiles for each age group
  for(j in seq_along(age_groups)) {
    age_cols <- age_groups[[j]]
    # Take mean assets across the age range for each individual
    assets_in_group <- rowMeans(res$a_sim_all[, age_cols, drop = FALSE])
    asset_quantiles_by_age[i, j, ] <- quantile(assets_in_group, probs = quantiles_to_calc)
  }
}

df_tax <- data.frame(
  tax_scheme = rep(c("No Tax (τ=0)", "Flat Tax (τ=1)", "Progressive (τ=2)"), 5),
  work_prob = c(work_prob_20_24, work_prob_25_29, work_prob_30_34, 
                work_prob_35_39, work_prob_40_45),
  age_group = rep(c("Ages 20-43", "Ages 44-48", "Ages 49-53", 
                    "Ages 54-58", "Ages 59-64"), each = n_tax)
)

df_tax$tax_scheme <- factor(df_tax$tax_scheme, 
                            levels = c("No Tax (τ=0)", "Flat Tax (τ=1)", "Progressive (τ=2)"))


df_tax$age_group <- factor(df_tax$age_group, 
                           levels = c("Ages 20-43", "Ages 44-48", "Ages 49-53", 
                                      "Ages 54-58", "Ages 59-64"))

ggplot(df_tax, aes(x = age_group, y = work_prob, 
                   color = tax_scheme, group = tax_scheme)) +
  geom_line(linewidth = 1.3) +
  geom_point(size = 4) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(
    title = "Labor Force Participation by Age Group and Tax Scheme",
    x = "Age Group",
    y = "Labor Force Participation Rate",
    color = "Tax Scheme"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )



 df_assets <- data.frame(
   tax_scheme = c("No Tax (τ=0)", "Flat Tax (τ=1)", "Progressive (τ=2)"),
   mean_assets = mean_assets_at_46
 )
 
df_assets$tax_scheme <- factor(df_assets$tax_scheme, 
                                levels = c("No Tax (τ=0)", "Flat Tax (τ=1)", "Progressive (τ=2)"))
 
ggplot(df_assets, aes(x = tax_scheme, y = mean_assets)) +
   geom_col(fill = "steelblue", width = 0.6) +
   geom_text(aes(label = sprintf("%.2f", mean_assets)), 
             vjust = -0.5, size = 5, fontface = "bold") +
   labs(
     title = "Mean Assets at Retirement (Age 45)",
     x = "Tax Scheme",
     y = "Mean Assets"
   ) +
   theme_minimal(base_size = 14) +
   theme(
     plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
     plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
     panel.grid.major.x = element_blank(),
     panel.grid.minor = element_blank()
   )
 

df_quantiles_age <- expand.grid(
  tax_scheme = c("No Tax (τ=0)", "Flat Tax (τ=1)", "Progressive (τ=2)"),
  age_group = names(age_groups),
  quantile = c("10th", "25th", "50th (Median)", "75th", "90th"),
  stringsAsFactors = FALSE
)

df_quantiles_age$assets <- as.vector(asset_quantiles_by_age)

df_quantiles_age$tax_scheme <- factor(df_quantiles_age$tax_scheme, 
                                      levels = c("No Tax (τ=0)", "Flat Tax (τ=1)", "Progressive (τ=2)"))
df_quantiles_age$age_group <- factor(df_quantiles_age$age_group, 
                                     levels = names(age_groups))
df_quantiles_age$quantile <- factor(df_quantiles_age$quantile, 
                                    levels = c("10th", "25th", "50th (Median)", "75th", "90th"))


ggplot(df_quantiles_age, aes(x = age_group, y = assets, 
                             color = tax_scheme, group = tax_scheme)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  facet_wrap(~quantile, scales = "free_y", ncol = 3) +
  scale_color_manual(values = c("#2E86AB", "#A23B72", "#F18F01")) +
  labs(
    title = "Asset Accumulation Over Life Cycle by Percentile",
    x = "Age Group",
    y = "Assets",
    color = "Tax Scheme"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8)
  )



#### Wealth inequality over the life-cycle under Different Tax Regimes ####
T=80
Ret=46
results_baseline <- vfi_lc_fast(tau=0,unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK)
results_flat <- vfi_lc_fast(tau=1,unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK)
results_progressive <- vfi_lc_fast(tau = 2,unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK)

wealth_gini_base <- apply(results_baseline$a_sim_all, 2, Gini)
wealth_gini_flat <- apply(results_flat$a_sim_all, 2, Gini)
wealth_gini_progre<-apply(results_progressive$a_sim_all, 2, Gini)



df_wealth_paths <- data.frame(
  age = (1:81)+19,
  t(results_baseline$a_sim_all[1:100,])
)

# Reshape to long format
df_wealth_paths_long <- df_wealth_paths %>%
  pivot_longer(cols = -age, names_to = "individual", values_to = "assets")

# Find permanent depletion point (first time hitting zero and never recovering)
df_zero_points <- df_wealth_paths_long %>%
  group_by(individual) %>%
  arrange(age) %>%
  mutate(
    below_threshold = assets < 0.01,
    # Check if all subsequent values are also below threshold
    permanent_depletion = below_threshold & 
      sapply(1:n(), function(i) all(assets[i:n()] < 0.01))
  ) %>%
  filter(permanent_depletion) %>%
  slice(1) %>%  # Take the first point of permanent depletion
  ungroup()

ggplot(df_wealth_paths_long, aes(x = age, y = assets, group = individual)) +
  geom_line(alpha = 0.6, linewidth = 0.8, color = "steelblue") +
  geom_point(data = df_zero_points, aes(x = age, y = assets), 
             color = "red", size = 3, alpha = 0.8, inherit.aes = FALSE) +
  geom_vline(xintercept = 65, linetype = "dashed", color = "red", alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "blue", alpha = 0.7) +
  scale_x_continuous(labels = function(x) x) +
  labs(title = "Individual Wealth Paths (100 Individuals)",
       x = "Age",
       y = "Assets",
       caption = "") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    plot.caption = element_text(hjust = 0, color = "gray40", size = 10)
  )

df_gini <- data.frame(
  age = 1:(T+1),
  gini = c(wealth_gini_base, wealth_gini_flat, wealth_gini_progre),
  scenario = rep(c("Baseline", "Flat", "Progressive"), each = (T+1))
)

ggplot(df_gini, aes(x = age+19, y = gini, color = scenario)) +
  geom_line(linewidth = 1) +
  labs(title = "Wealth Inequality Over the Life Cycle",
       x = "Age",
       y = "Gini Coefficient",
       color = "Scenario") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )+
  theme(legend.position = "bottom")+
  geom_vline(xintercept = 65, linetype = "dashed", alpha = 0.5)

wealth_her_base <- apply(results_baseline$a_sim_all, 2, Herfindahl)
wealth_her_flat <- apply(results_flat$a_sim_all, 2, Herfindahl)
wealth_her_progre<-apply(results_progressive$a_sim_all, 2, Herfindahl)

df_her <- data.frame(
  age = 1:45,
  her = c(wealth_her_base[1:45],
          wealth_her_flat[1:45],
          wealth_her_progre[1:45]),
  scenario = rep(c("Baseline", "Flat", "Progressive"), each = 45)
)
ggplot(df_her, aes(x = age+19, y = her, color = scenario)) +
  geom_line(size = 1.2)+
  labs(title = "Wealth Concentration Over The Working Life",
       x = "Age",
       y = "HHI",
       color = "Scenario") +
  theme(legend.position = "bottom")+
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )+
  theme(legend.position = "bottom")

library(patchwork)

p1 <- ggplot(df_gini, aes(x = age+19, y = gini, color = scenario)) +
  geom_line(linewidth = 1) +
  labs(title = "Wealth Inequality over the Life Cycle",
       x = "Age",
       y = "Gini Coefficient",
       color = "Scenario") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "bottom"
  ) +
  geom_vline(xintercept = 65, linetype = "dashed", alpha = 0.5)

p2 <- ggplot(df_her, aes(x = age+19, y = her, color = scenario)) +
  geom_line(linewidth = 1) +
  labs(title = "Wealth Concentration over the Working Life",
       x = "Age",
       y = "HHI",
       color = "Scenario") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "bottom"
  )

# Combine them side by side
p1 + p2 + plot_layout(guides = "collect") & theme(legend.position = "bottom")


# Separate by initial retirement wealth
wealth_at_ret <- results_baseline$a_sim_all[, 46]

# Bottom quartile (poor)
poor_idx <- which(wealth_at_ret < quantile(wealth_at_ret, 0.25))
# Top quartile (rich)  
rich_idx <- which(wealth_at_ret > quantile(wealth_at_ret, 0.75))

poor_hit_zero <- apply(results_baseline$a_sim_all[poor_idx, 46:81], 1, 
                       function(x) which(x < 0.0001)[1])
rich_hit_zero <- apply(results_baseline$a_sim_all[rich_idx, 46:81], 1,
                       function(x) which(x < 0.0001)[1])

cat("Poor hit zero at age:", mean(poor_hit_zero, na.rm=T) + 45+19, "\n")
cat("Rich hit zero at age:", mean(rich_hit_zero, na.rm=T) + 45+19, "\n")

df_assets <- data.frame(
  age = rep(46:80, 2),
  mean_assets = c(
    colMeans(results_baseline$a_sim_all[rich_idx, 46:80]),
    colMeans(results_baseline$a_sim_all[poor_idx, 46:80])
  ),
  group = rep(c("High Wealth at retirement", " Low Wealth at retirement"), each = 35)
)

ggplot(df_assets, aes(x = age+19, y = mean_assets, color = group)) +
  geom_line(linewidth = 1) +
  labs(title = "Asset Depletion by Wealth at Retirement",
       x = "Age",
       y = "Mean Assets",
       color = "Group") +
  theme_minimal(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "bottom"
  )


poor_consumption <- colMeans(results_baseline$c_sim_all[poor_idx, 46:80])
rich_consumption <- colMeans(results_baseline$c_sim_all[rich_idx, 46:80])


df_consumption <- data.frame(
  age = rep(46:80, 2),
  consumption = c(poor_consumption, rich_consumption),
  group = rep(c("High Wealth", "Low Wealth"), each = 35)
)

# Consumption paths plot
ggplot(df_consumption, aes(x = age+19, y = consumption, color = group)) +
  geom_line(linewidth = 1) +
  labs(title = "Consumption Paths by Wealth at Retirement",
       x = "Age",
       y = "Consumption",
       color = "") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "bottom"
  )


ages_to_plot <- c(10, 30, 40)
colors <- c("blue", "red", "green")
line_types <- c(1, 2, 3)

plot(NULL, xlim=range(results_baseline$a_sim_all[, ages_to_plot]), ylim=c(0, 1),
     xlab="Wealth", ylab="Empirical CDF",
     main="Wealth Distribution at Different Ages")
grid()

for(i in 1:length(ages_to_plot)) {
  age <- ages_to_plot[i]
  assets_at_age <- results_baseline$a_sim_all[, age]
  
  
  x <- sort(unique(assets_at_age))
  n <- length(assets_at_age)
  f <- sapply(x, function(val) sum(assets_at_age <= val) / n)
  
  # Plot ECDF
  lines(x, f, col=colors[i], lty=line_types[i], lwd=2)
}

legend("bottomright", legend=paste("Age", ages_to_plot),
       col=colors, lty=line_types, lwd=2)

ages_to_plot <- c(10,20,75)
df_wealth_dist <- data.frame(
  wealth = c(results_baseline$a_sim_all[, ages_to_plot]),
  age = rep(paste("Age", ages_to_plot+19), each=nrow(results_baseline$a_sim_all))
)

ggplot(df_wealth_dist, aes(x=wealth, color=age)) +
  geom_line(stat="ecdf", linewidth =1) +
  labs(title="Wealth Distribution at Different Ages",
       y="Empirical CDF",
       x="Wealth",
       color="") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )+
  theme(legend.position = "bottom")



#### Parameter Configuration for Employment Decision ####

cat("Testing different parameter combinations...\n")
test_params <- expand.grid(
  diswork = c(0.1, 0.3, 0.5, 0.8),
  unem_b = c(0, 0.4, 0.8, 1.2)
)

cat("Param combinations that generate work variation:\n")
for(i in 1:nrow(test_params)) {
  res <- vfi_lc_fast(pension = 1, 
                diswork = test_params$diswork[i],
                unem_b = test_params$unem_b[i])
  work_rate <- mean(res$work_sim_all[,1:45])
  cat(sprintf(" diswork=%.1f, unem_b=%.1f => work rate=%.2f\n", test_params$diswork[i], test_params$unem_b[i], work_rate))
}

results <- data.frame()

for(i in 1:nrow(test_params)) {
  res <- vfi_lc_fast(
    diswork = test_params$diswork[i],
    unem_b  = test_params$unem_b[i]
  )
  
  work_rate <- mean(res$work_sim_all[, 1:45])
  
  results <- rbind(
    results,
    data.frame(
      diswork  = test_params$diswork[i],
      unem_b   = test_params$unem_b[i],
      workrate = work_rate
    )
  )
}

library(ggplot2)

ggplot(results, aes(x = factor(diswork), y = factor(unem_b), fill = workrate)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(
    low = "#d73027", 
    mid = "#fee090", 
    high = "#4575b4",
    midpoint = 0.5,
    limits = c(0, 1),
    labels = function(x) paste0(round(x*100), "%")
  ) +
  labs(
    title = "Average Labor Force Participation Rate (20- to 64-year-old individuals)",
    x = "Disutility of Work",
    y = "Unemployment Benefit",
    fill = "",
    caption = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid = element_blank(),
    legend.position = "right"
  )



#### Labor Supply Decision by Income State and Assets ####

results_baseline <- vfi_lc_fast(unem_b = BASELINE_UNEM_B, 
                           diswork = BASELINE_DISWORK)


cat("\nAnalyzing work decisions by state...\n")


if(!is.null(results_baseline$WorkPolicy) && length(dim(results_baseline$WorkPolicy)) == 3) {
  age_to_analyze <- 45
  
  work_by_assets_income <- data.frame(
    assets = rep(results_baseline$agrid, 3),
    work_decision = c(results_baseline$WorkPolicy[, 1, age_to_analyze],
                      results_baseline$WorkPolicy[, 2, age_to_analyze],
                      results_baseline$WorkPolicy[, 3, age_to_analyze]),
    income_state = rep(c("Low (1)", "Medium (2)", "High (3)"), 
                       each = length(results_baseline$agrid))
  )
  
  ggplot(work_by_assets_income, aes(x = assets, y = work_decision, 
                                          color = income_state)) +
    geom_line(size = 1.2) +
    labs(title = sprintf("Work Decision by Asset Level (Age %d)", age_to_analyze),
         subtitle = "Shows asset threshold where agents stop working",
         x = "Assets",
         y = "Work Decision",
         color = "Income State") +
    scale_y_continuous(breaks = c(0, 1), limits = c(-0.1, 1.1)) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "bottom")
} else {
  
ggplot() + 
    annotate("text", x = 0.5, y = 0.5, 
             label = "WorkPolicy data not available\n(everyone works in baseline)", 
             size = 6) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
    )
}





#### UNEMPLOYMENT DURATION ANALYSIS BY UNEMPLOYMENT BENEFIT ACROSS AGES ####


compute_duration_by_age <- function(results, max_age = 45) {
  
  work_sim <- results$work_sim_all
  n_sim <- nrow(work_sim)
  
  
  age_stats <- data.frame(
    age = 1:max_age,
    unem_rate = NA,
    mean_duration = NA,
    median_duration = NA
  )
  
  for (age in 1:max_age) {
    
    unemployed <- work_sim[, age] == 0
    age_stats$unem_rate[age] <- mean(unemployed)
    
    if (age > 1) {
      durations <- numeric(sum(unemployed))
      idx <- 1
      
      for (sim in which(unemployed)) {
        spell_length <- 1
        for (past_age in (age-1):1) {
          if (work_sim[sim, past_age] == 0) {
            spell_length <- spell_length + 1
          } else {
            break
          }
        }
        durations[idx] <- spell_length
        idx <- idx + 1
      }
      
      if (length(durations) > 0) {
        age_stats$mean_duration[age] <- mean(durations)
        age_stats$median_duration[age] <- median(durations)
      }
    } else {
      
      age_stats$mean_duration[age] <- ifelse(age_stats$unem_rate[age] > 0, 1, NA)
      age_stats$median_duration[age] <- ifelse(age_stats$unem_rate[age] > 0, 1, NA)
    }
  }
  
  return(age_stats)
}


unem_b_values <- c(0, 0.4, 0.8,1.2)


all_age_results <- data.frame()

cat("\n=== COMPUTING UNEMPLOYMENT DURATION BY BENEFIT LEVEL ACROSS AGES ===\n")

for (ub in unem_b_values) {
  cat(sprintf("\nProcessing unem_b = %.1f...\n", ub))
  
  
  res <- vfi_lc_fast(
    diswork = BASELINE_DISWORK,
    unem_b = ub
  )
  
  
  age_stats <- compute_duration_by_age(res, max_age = 45)
  
  
  age_stats$unem_b <- ub
  
  
  all_age_results <- rbind(all_age_results, age_stats)
  
  cat(sprintf("  Mean unemployment rate: %.2f%%\n", 
              mean(age_stats$unem_rate, na.rm = TRUE) * 100))
}

all_age_results$unem_b_label <- factor(
  all_age_results$unem_b,
  levels = unem_b_values
)



p1 <- ggplot(all_age_results, aes(x = age + 19, y = unem_rate * 100, 
                                  color = unem_b_label, group = unem_b)) +
  geom_line(size = 1) +
  labs(
    title = "Unemployment Rate by Age",
    x = "Age",
    y = "Unemployment Rate (%)"
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )


p2 <- ggplot(all_age_results[!is.na(all_age_results$mean_duration), ], 
             aes(x = age + 19, y = mean_duration, 
                 color = unem_b_label, group = unem_b)) +
  geom_line(size = 1) +
  labs(
    title = "Mean Unemployment Duration by Age",
    x = "Age",
    y = "Mean Duration (periods)"
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )


p_legend <- ggplot(all_age_results, aes(x = age + 19, y = unem_rate * 100, 
                                        color = unem_b_label, group = unem_b)) +
  geom_line(size = 1) +
  scale_color_brewer(palette = "Set1", name = expression(unem[b])) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "bottom")

legend <- get_legend(p_legend)


grid.arrange(
  arrangeGrob(p1, p2, ncol = 2),
  legend,
  ncol = 1,
  heights = c(10, 0.8)
)


all_age_results %>%
  group_by(unem_b) %>%
  summarise(
    mean_unem_rate = mean(unem_rate, na.rm = TRUE) * 100,
    mean_duration = mean(mean_duration, na.rm = TRUE),
    median_duration = mean(median_duration, na.rm = TRUE)
  )


#### Pension Generosity Effects Tauchen's Method and Simulation #####

library(Rtauchen)
rhocoef<-0.9
varinerr<-0.1
results_tm = Rtauchen(10, sqrt(varinerr), rhocoef,2)
process<-Tgrid(10, sqrt(varinerr), rhocoef,2)
y_states_tauch<-exp(process)
Pi_tauch<-results_tm
-2*sqrt(varinerr/(1-rhocoef^2))
2*sqrt(varinerr/(1-rhocoef^2))

Ret=45
BASELINE_DISWORK <- 0.4
cat("Analyzing pension generosity effects...\n")

pension_grid <- seq(0, 2/4,by=0.1)
n_pension <- length(pension_grid)


work_prob_40_45 <- numeric(n_pension)
work_prob_35_39 <- numeric(n_pension)
work_prob_30_34 <- numeric(n_pension)
work_prob_1_20 <- numeric(n_pension)
work_prob_all <- numeric(n_pension)
effective_ret_ages <- numeric(n_pension)
mean_assets_at_46 <- numeric(n_pension)

for(i in seq_along(pension_grid)) {
  cat(sprintf("  Pension level: %.3f\n", pension_grid[i]))
  res <- vfi_lc_fast(pension = pension_grid[i],y_states=y_states_tauch,
                     unem_b =  0.2, diswork = BASELINE_DISWORK,
                     Pi=Pi_tauch)
  
  work_prob_40_45[i] <- mean(res$work_sim_all[, 40:45])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_1_20[i] <- mean(res$work_sim_all[, 1:20])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets_at_46[i] <- mean(res$a_sim_all[, 46])
  
  lfp_temp <- colMeans(res$work_sim_all)
  eff_ret <- which(lfp_temp[1:(Ret-1)] < 0.5)[1]
  effective_ret_ages[i] <- ifelse(is.na(eff_ret), Ret, eff_ret)
}

df_pension <- data.frame(
  pension = rep(pension_grid, 4),
  work_prob = c(work_prob_1_20,work_prob_30_34, work_prob_35_39, work_prob_40_45),
  age_group = rep(c("Ages 20-39","Ages 49-53", "Ages 54-58", "Ages 59-64"), each = n_pension)
)

ggplot(df_pension, aes(x = pension, y = work_prob, color = age_group)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  labs(title = "Labor Force Participation Rate by Pension Generosity",
       x = "Pension Level",
       y = "Rate",
       color = "Age Group",
       caption = "Note: Unemployment Benefits set to 0.2") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "bottom",
    plot.caption = element_text(hjust = 0, size = 10, color = "gray50")
  )

df_ret_age <- data.frame(
  pension = pension_grid, 
  eff_ret_age = effective_ret_ages,
  mean_assets = mean_assets_at_46
)

ggplot(df_ret_age, aes(x = pension, y = mean_assets)) +
  geom_line(size = 1.2, color = "darkblue") +
  geom_point(size = 3, color = "darkblue") +
  labs(title = "Mean Assets at Age 65",
       x = "Pension Level",
       y = "Assets") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )

library(Rtauchen)

set.seed(1)
rhocoef <- 0.9
varinerr <- 0.1
results <- Rtauchen(100, sqrt(varinerr), rhocoef, 2)
process <- Tgrid(100, sqrt(varinerr), rhocoef, 2)
T <- 500
z_sim <- numeric(T)
z_sim[1] <- process[2]
for(t in 1:T){
  current_index <- which(process == z_sim[t])
  z_sim[t+1] <- sample(process, size = 1, prob = results[current_index, ])
}
ar_model <- gets::arx(z_sim, ar = 1, mc = FALSE)
estimated_rho <- coef(ar_model)[1]
estimated_var <- ar_model$sigma2
plot(z_sim, type = 'l', 
     main = "Simulated Tauchen Process", 
     ylab = expression(s[t]), 
     xlab = "Periods",
     col = "steelblue",
     lwd = 1.5,
     las = 1,
     bty = "l")
grid(col = "gray90", lty = 1)
text(x = T * 0.75, y = max(z_sim) * 0.9, 
     labels = bquote(hat(rho) == .(round(estimated_rho, 3))),
     cex = 1.2,
     col = "darkred",
     pos = 4)
text(x = T * 0.88, y = max(z_sim) * 0.9, 
     labels = bquote(hat(sigma)[u]^2 == .(round(estimated_var, 3))),
     cex = 1.2,
     col = "darkred",
     pos = 4)

##### TEST VFI CODE (NOT VECTORIZED) #####


vfi_lc<-function(
    beta = 0.96,
    R = 1.02, 
    amin = 0,
    amax = 50, 
    Na = 301,
    T = 80,
    gamma = 2, 
    Ret = 46,
    pension = 1,
    y_states = c(1,2,3),
    me_states = c(0.1, 0.2, 0.4),
    s = 1 - c(
      0.013054, 0.014088, 0.015075, 0.016150, 0.017324, 0.018460, 0.019921,
      0.021541, 0.023476, 0.025685, 0.028219, 0.030546, 0.034523, 0.037655,
      0.042211, 0.046538, 0.052311, 0.058338, 0.064645, 0.071961, 0.079677,
      0.089580, 0.100503, 0.112498, 0.125607, 0.139858, 0.155262, 0.171809,
      0.189467, 0.208176, 0.227850, 0.248376, 0.269615, 0.291405, 0.313565,
      1.000000
    ),
    nsim = 1000,
    a0 = 0,
    tau = 0,
    diswork = 0,
    unem_b = 0,
    phi = 1.69,
    gammab = 1.5,
    b_bar = 0,
    tau_me = 0,
    Pi = matrix(c(
      0.9, 0.1, 0,
      0.1, 0.8, 0.1,
      0, 0.1, 0.9
    ), nrow = 3, byrow = TRUE)
    ,
    Pi_me = matrix(c(
      0.8, 0.18, 0.02,
      0.4, 0.4, 0.2,
      0.20, 0.30, 0.50
    ), nrow = 3, byrow = TRUE)){
  
  if (tau==2){
    progressive_tax<- function(y) {
      if (y <= 1) {
        tax <- 0.05
      } else if (y <= 2) {
        tax <-0.1
      } else  {
        tax <- 0.3
      }
      return(tax)
    }
  }
  
  if (tau==0){
    progressive_tax<- function(y) {
      if (y <= 1) {
        tax <- 0 
      } else if (y <= 2) {
        tax <-0
      } else {
        tax <- 0
      }
      return(tax)
    }
  }
  
  if (tau==1){
    progressive_tax<- function(y) {
      if (y <= 1) {
        tax <- 0.1
      } else if (y <= 2) {
        tax <-0.1
      } else {
        tax <- 0.1
      }
      return(tax)
    }
  }
  
  u<-function(x){
    if (gamma!=1){
      ((x)^(1-gamma)-1)/(1-gamma)
    }else{
      log(x)
    }
  }
  
  b<-function(x){
    phi*(x+1.5)^(1-gammab)/(1-gammab)
    
  }
  
  agrid = seq(from = amin, to = amax, length=Na)
  Ny = length(y_states)
  Nme = length(me_states)
  
  V_retired <- array(0, dim = c(Na,Nme,T-Ret+2)) # On the T-Ret+2 year you die
  Cpolicy_retired <- array(0, dim = c(Na,Nme,T-Ret+1))
  Apolicy_retired <- array(0, dim = c(Na,Nme,T-Ret+1))
  
  for (i in 1:Na) {
    for (me_idx in 1:Nme) {
      V_retired[i, me_idx, (T-Ret+2)] <- b(agrid[i])
    }
  }
  V_retired[agrid < 0, ,(T-Ret+2)] <- -1e10
  
  for (t in (T-Ret+1):1) {
    for (i in 1:Na){
      for (me_idx in 1:Nme){
        a_today<-agrid[i]
        y_today<-pension
        vTemp <- numeric(Na)
        me_today<-me_states[me_idx]
        for (j in 1:Na){
          a_next <- agrid[j]
          c<-R*a_today+y_today-a_next-me_today*(1-tau_me)
          bequest_value <- b(a_next)
          if (c>0){
            EV_next <- sum(Pi_me[me_idx, ] * V_retired[j, , (t + 1)]) # Given the state we are in we must get expected value of choosing a=a_j summing accross states. 
            vTemp[j] <- u(c) + beta * (s[t] * EV_next + (1 -s[t]) * bequest_value)
          } else {
            vTemp[j]<--1e10
          }
        }
        
        idx <- which.max(vTemp)
        V_retired[i,me_idx ,t] <- vTemp[idx]
        Cpolicy_retired[i,me_idx,t] <- R * a_today + y_today - agrid[idx]-me_today*(1-tau_me)
        Apolicy_retired[i,me_idx,t] <- agrid[idx]
        
      }
    }
  }
  
  V_work <- array(0, dim = c(Na,Ny,(Ret-1)))
  Cpolicy_work <- array(0, dim = c(Na,Ny, (Ret-1)))
  Apolicy_work <- array(0, dim = c(Na,Ny ,(Ret-1)))
  Workpolicy <- array(0, dim = c(Na, Ny, (Ret-1)))
  
  for (t in (Ret-1):(Ret-1)) {
    for (i in 1:Na) {
      for (y_idx in 1:Ny) {
        a_today <- agrid[i]
        y_today <- y_states[y_idx]
        
        vTemp_no_work<-numeric(Na)
        
        for (j in 1:Na) {
          a_next <- agrid[j]
          
          tax<-progressive_tax(y_today)
          
          c <- R * a_today +unem_b - a_next
          
          if (c > 0) {
            EV_next <- sum(c(1,0,0) * V_retired[j, , ((t + 1)-(Ret-1))])
            #EV_next <- sum(Pi[y_idx,] * V_retired[j, , ((t + 1)-(Ret-1))])
            vTemp_no_work[j] <- u(c) + beta * EV_next
          } else {
            vTemp_no_work[j]<--1e10
          }
        }
        
        idx_no_work <- which.max(vTemp_no_work)
        V_no_work <- vTemp_no_work[idx_no_work]
        
        
        vTemp_choowork<-numeric(Na)
        
        for (j in 1:Na) {
          a_next <- agrid[j]
          
          tax<-progressive_tax(y_today)
          
          c <- R * a_today + (1-tax)*y_today - a_next
          
          if (c > 0) {
            EV_next <- sum(c(1,0,0) * V_retired[j, , ((t + 1)-(Ret-1))])
            #EV_next <- sum(Pi[y_idx,] * V_retired[j, , ((t + 1)-(Ret-1))])
            vTemp_choowork[j] <- u(c)-diswork + beta * EV_next
          } else {
            vTemp_choowork[j]<--1e10
          }
        }
        
        idx_choowork <- which.max(vTemp_choowork)
        V_choowork <- vTemp_choowork[idx_choowork]
        
        
        if (V_choowork > V_no_work) {
          V_work[i, y_idx, t] <- V_choowork
          Cpolicy_work[i, y_idx, t] <- R * a_today + (1-tax)*y_today - agrid[idx_choowork]
          Workpolicy[i, y_idx, t] <- 1
          Apolicy_work[i, y_idx, t] <- agrid[idx_choowork]
        } else {
          V_work[i, y_idx, t] <- V_no_work
          Cpolicy_work[i, y_idx, t] <- R * a_today + unem_b - agrid[idx_no_work]
          Workpolicy[i, y_idx, t] <- 0
          Apolicy_work[i, y_idx, t] <- agrid[idx_no_work]
        }
        
      }
    }
  }
  
  for (t in (Ret-2):1) {
    for (i in 1:Na) {
      for (y_idx in 1:Ny) {
        a_today <- agrid[i]
        y_today <- y_states[y_idx]
        
        # Option 1: Don't work (receive only unemployment benefits)
        vTemp_no_work <- numeric(Na)
        for (j in 1:Na) {
          a_next <- agrid[j]
          c <- R * a_today + unem_b - a_next
          
          if (c > 0) {
            EV_next <- sum(Pi[y_idx, ] * V_work[j, , (t + 1)])
            vTemp_no_work[j] <- u(c) + beta * EV_next
          } else {
            vTemp_no_work[j] <- -1e10
          }
        }
        idx_no_work <- which.max(vTemp_no_work)
        V_no_work <- vTemp_no_work[idx_no_work]
        
        # Option 2: Work (receive income with taxes)
        vTemp_choowork <- numeric(Na)
        for (j in 1:Na) {
          a_next <- agrid[j]
          tax <- progressive_tax(y_today)
          c <- R * a_today + (1 - tax) * y_today - a_next
          
          if (c > 0) {
            EV_next <- sum(Pi[y_idx, ] * V_work[j, , (t + 1)])
            vTemp_choowork[j] <- u(c) - diswork + beta * EV_next
          } else {
            vTemp_choowork[j] <- -1e10
          }
        }
        idx_choowork <- which.max(vTemp_choowork)
        V_choowork <- vTemp_choowork[idx_choowork]
        
        # Choose whether to work or not
        if (V_choowork > V_no_work) {
          V_work[i, y_idx, t] <- V_choowork
          Cpolicy_work[i, y_idx, t] <- R * a_today + (1 - tax) * y_today - agrid[idx_choowork]
          Apolicy_work[i, y_idx, t] <- agrid[idx_choowork]
          Workpolicy[i, y_idx, t] <- 1  # Choose to work
        } else {
          V_work[i, y_idx, t] <- V_no_work
          Cpolicy_work[i, y_idx, t] <- R * a_today + unem_b - agrid[idx_no_work]
          Apolicy_work[i, y_idx, t] <- agrid[idx_no_work]
          Workpolicy[i, y_idx, t] <- 0  # Choose not to work
        }
      }
    }
  }
  
  n_sim <- 1000  # Number of simulations
  a_sim_all <- matrix(0, nrow = n_sim, ncol = T + 1)
  c_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  y_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  me_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  work_sim_all <- matrix(0, nrow = n_sim, ncol = T)  # NEW: Store work decisions
  
  # set.seed(1)
  # for (sim in 1:n_sim) {
  #   a_sim <- numeric(T + 1)
  #   c_sim <- numeric(T)
  #   y_sim <- numeric(T)
  #   me_sim <- numeric(T)
  #   work_sim <- numeric(T)
  #   y_idx <- 2
  #   
  #   a_sim[1] <- a0
  #   
  #   for (t in 1:(Ret-1)) {
  #     
  #     idx_des <- which.min(abs(agrid - a_sim[t]))
  #     work_sim[t] <- Workpolicy[idx_des, y_idx, t]
  #     
  #     f <- approxfun(agrid, Cpolicy_work[, y_idx, t], rule = 1)
  #     c_sim[t] <- f(a_sim[t])
  #     
  #     #fa <- approxfun(agrid, Apolicy_work[, y_idx, t], rule = 1)
  #     #a_sim[(t+1)] <- fa(a_sim[t])
  #     
  #     if (work_sim[t] == 1) {
  #       y_sim[t] <- y_states[y_idx]
  #       tax <- progressive_tax(y_sim[t])
  #       a_sim[(t + 1)] <- max(R * a_sim[t] + (1 - tax) * y_sim[t] - c_sim[t], amin)
  #     } else {
  #       y_sim[t] <- unem_b
  #       a_sim[(t + 1)] <- max(R * a_sim[t] + y_sim[t] - c_sim[t],amin)
  #     }
  #     
  #     y_idx <- sample(1:Ny, size = 1, prob = Pi[y_idx, ])
  #   }
  #   
  #   
  #   for (t in Ret:T) {
  #     
  #     if (t == Ret) {
  #       me_idx <- sample(1:Nme, size = 1, prob = c(1,0,0))
  #     }
  #     
  #     f <- approxfun(agrid, Cpolicy_retired[, me_idx, (t-(Ret-1))], rule = 1)
  #     c_sim[t] <- f(a_sim[t])
  #     
  #     y_sim[t] <- pension
  #     work_sim[t] <- 0
  #     me_sim[t] <- me_states[me_idx]
  #     
  #     #fa <- approxfun(agrid, Apolicy_retired[, me_idx, (t-(Ret-1))], rule = 1)
  #     #a_sim[(t+1)] <- fa(a_sim[t])
  #     a_sim[(t + 1)] <- max(R * a_sim[t] + y_sim[t] - c_sim[t] - me_sim[t]*(1-tau_me),amin)
  #     me_idx <- sample(1:Nme, size = 1, prob = Pi_me[me_idx, ])
  #   }
  #   
  #   a_sim_all[sim, ] <- a_sim
  #   c_sim_all[sim, ] <- c_sim
  #   y_sim_all[sim, ] <- y_sim
  #   me_sim_all[sim, ] <- me_sim
  #   work_sim_all[sim, ] <- work_sim
  # }
  
  set.seed(1)
  for (sim in 1:n_sim) {
    a_sim <- numeric(T + 1)
    c_sim <- numeric(T)
    y_sim <- numeric(T)
    me_sim <- numeric(T)
    work_sim <- numeric(T)
    y_idx <- 2

    a_sim[1] <- a0

    for (t in 1:(Ret-1)) {

      idx_des <- which.min(abs(agrid - a_sim[t]))
      work_sim[t] <- Workpolicy[idx_des, y_idx, t]

      # Use nearest grid point for asset policy
      a_sim[(t+1)] <- Apolicy_work[idx_des, y_idx, t]

      # Back out consumption from budget constraint
      if (work_sim[t] == 1) {
        y_sim[t] <- y_states[y_idx]
        tax <- progressive_tax(y_sim[t])
        c_sim[t] <- R * a_sim[t] + (1 - tax) * y_sim[t] - a_sim[(t + 1)]
      } else {
        y_sim[t] <- unem_b
        c_sim[t] <- R * a_sim[t] + y_sim[t] - a_sim[(t + 1)]
      }

      y_idx <- sample(1:Ny, size = 1, prob = Pi[y_idx, ])
    }


    for (t in Ret:T) {

      if (t == Ret) {
        me_idx <- sample(1:Nme, size = 1, prob = c(1,0,0))
      }

      idx_des <- which.min(abs(agrid - a_sim[t]))

      # Use nearest grid point for asset policy
      a_sim[(t+1)] <- Apolicy_retired[idx_des, me_idx, (t-(Ret-1))]

      y_sim[t] <- pension
      work_sim[t] <- 0
      me_sim[t] <- me_states[me_idx]

      # Back out consumption from budget constraint
      c_sim[t] <- R * a_sim[t] + y_sim[t] - a_sim[(t + 1)] - me_sim[t]*(1-tau_me)

      me_idx <- sample(1:Nme, size = 1, prob = Pi_me[me_idx, ])
    }

    a_sim_all[sim, ] <- a_sim
    c_sim_all[sim, ] <- c_sim
    y_sim_all[sim, ] <- y_sim
    me_sim_all[sim, ] <- me_sim
    work_sim_all[sim, ] <- work_sim
  }
  
  return(list(
    V_work = V_work,
    Cpolicy_work = Cpolicy_work,
    Apolicy_work = Apolicy_work,
    V_retired = V_retired,
    Cpolicy_retired = Cpolicy_retired,
    Apolicy_retired = Apolicy_retired,
    WorkPolicy=Workpolicy,
    a_sim_all = a_sim_all,
    c_sim_all = c_sim_all,
    y_sim_all = y_sim_all,
    me_sim_all = me_sim_all,
    work_sim_all = work_sim_all,
    agrid = agrid,
    y_states = y_states,
    me_states = me_states
  ))
}

#### SPEED IMPROVEMENTS COMPARISON #####

system.time({
  res_old <- vfi_lc(unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK)
})

cat("\nRunning optimized version...\n")
system.time({
  res_new <- vfi_lc_fast(unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK)
})

cat("\nVerifying results match...\n")
cat("Max difference in work policy:", max(abs(res_old$WorkPolicy - res_new$WorkPolicy)), "\n")
cat("Max difference in consumption (Working Years):", max(abs(res_old$Cpolicy_work - res_new$Cpolicy_work)), "\n")



#### SMM Simulation/Estimation ####


gamma_grid <- seq(1, 4, length = 10)


moments <- sapply(gamma_grid, function(g) {
  set.seed(1)  # remove this line if you want fully random simulations each time
  res <- vfi_lc_fast(
    gamma   = g,
    unem_b  = BASELINE_UNEM_B,
    diswork = BASELINE_DISWORK
  )
  sd(res$c_sim_all)
})


df <- data.frame(
  gamma = gamma_grid,
  sd_c  = moments
)


ggplot(df, aes(x = gamma, y = sd_c)) +
  geom_line(size = 1) +
  labs(
    x = expression(gamma),
    y = "Pooled Standard Deviation of Consumption",
    title = "Effect of Risk Aversion on Consumption Volatility"
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
    legend.position = "none",
    panel.grid.minor = element_blank()
  )

vfi_lc_fast <- function(
    beta = 0.96,
    R = 1.02, 
    amin = 0,
    amax = 50, 
    Na = 301,
    T = 80,
    gamma = 2, 
    Ret = 46,
    pension = 1,
    y_states = c(1,2,3),
    me_states = c(0.1, 0.2, 0.4),
    s = 1 - c(
      0.013054, 0.014088, 0.015075, 0.016150, 0.017324, 0.018460, 0.019921,
      0.021541, 0.023476, 0.025685, 0.028219, 0.030546, 0.034523, 0.037655,
      0.042211, 0.046538, 0.052311, 0.058338, 0.064645, 0.071961, 0.079677,
      0.089580, 0.100503, 0.112498, 0.125607, 0.139858, 0.155262, 0.171809,
      0.189467, 0.208176, 0.227850, 0.248376, 0.269615, 0.291405, 0.313565,
      1.000000
    ),
    nsim = 1000,
    a0 = 0,
    tau = 0,
    diswork = 0,
    unem_b = 0,
    phi = 1.69,
    gammab = 1.5,
    b_bar = 0,
    tau_me = 0,
    Pi = matrix(c(
      0.9, 0.1, 0,
      0.1, 0.8, 0.1,
      0, 0.1, 0.9
    ), nrow = 3, byrow = TRUE)
    ,
    Pi_me = matrix(c(
      0.8, 0.18, 0.02,
      0.4, 0.4, 0.2,
      0.20, 0.30, 0.50
    ), nrow = 3, byrow = TRUE)) {
  
  agrid <- seq(from = amin, to = amax, length = Na)
  Ny <- length(y_states)
  Nme <- length(me_states)
  
  tax_rates <- precompute_taxes(y_states, tau)
  
  bequest_values <- b_vec(agrid, phi, gammab)
  
  
  V_retired <- array(0, dim = c(Na, Nme, T - Ret + 2))
  Cpolicy_retired <- array(0, dim = c(Na, Nme, T - Ret + 1))
  Apolicy_retired <- array(0, dim = c(Na, Nme, T - Ret + 1))
  
  # Terminal condition
  for (i in 1:Na) {
    for (me_idx in 1:Nme) {
      V_retired[i, me_idx, (T - Ret + 2)] <- bequest_values[i]
    }
  }
  
  V_retired[agrid < 0, ,(T-Ret+2)] <- -1e10
  
  for (t in (T - Ret + 1):1) {
    for (me_idx in 1:Nme) {
      me_today <- me_states[me_idx]
      
      for (i in 1:Na) {
        a_today <- agrid[i]
        
        
        c_vec <-  R*a_today + pension - agrid - me_today * (1 - tau_me)
        
        
        valid <- c_vec > 0
        
        if (sum(valid) > 0) {
          
          u_vals <- rep(-1e10, Na)
          u_vals[valid] <- u_vec(c_vec[valid], gamma)
          
          
          EV_vec <- V_retired[, , (t + 1)] %*% Pi_me[me_idx, ]
          
          
          v_vals <- u_vals + beta * (s[t] * EV_vec + (1 - s[t]) * bequest_values)
          
          
          idx <- which.max(v_vals)
          V_retired[i, me_idx, t] <- v_vals[idx]
          Cpolicy_retired[i, me_idx, t] <- c_vec[idx]
          Apolicy_retired[i, me_idx, t] <- agrid[idx]
        } else {
          V_retired[i, me_idx, t] <- -1e10
          Cpolicy_retired[i, me_idx, t] <- 0
          Apolicy_retired[i, me_idx, t] <- amin
        }
      }
    }
  }
  
  
  V_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Cpolicy_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Apolicy_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Workpolicy <- array(0, dim = c(Na, Ny, (Ret - 1)))
  
  
  t <- Ret - 1
  for (y_idx in 1:Ny) {
    y_today <- y_states[y_idx]
    tax <- tax_rates[y_idx]
    
    for (i in 1:Na) {
      a_today <- agrid[i]
      
      c_no_work <-  R*a_today + unem_b - agrid
      valid_no_work <- c_no_work > 0
      
      v_no_work <- rep(-1e10, Na)
      if (sum(valid_no_work) > 0) {
        u_no_work <- u_vec(c_no_work[valid_no_work], gamma)
        EV_no_work <- V_retired[valid_no_work, , 1] %*% c(1, 0, 0)
        v_no_work[valid_no_work] <- u_no_work + beta * EV_no_work
      }
      
      c_work <- R*a_today + (1 - tax) * y_today - agrid
      valid_work <- c_work > 0
      
      v_work <- rep(-1e10, Na)
      if (sum(valid_work) > 0) {
        u_work <- u_vec(c_work[valid_work], gamma)
        EV_work <- V_retired[valid_work, , 1] %*% c(1, 0, 0)
        v_work[valid_work] <- u_work - diswork + beta * EV_work
      }
      
      idx_no_work <- which.max(v_no_work)
      idx_work <- which.max(v_work)
      
      if (v_work[idx_work] > v_no_work[idx_no_work]) {
        V_work[i, y_idx, t] <- v_work[idx_work]
        Cpolicy_work[i, y_idx, t] <- c_work[idx_work]
        Apolicy_work[i, y_idx, t] <- agrid[idx_work]
        Workpolicy[i, y_idx, t] <- 1
      } else {
        V_work[i, y_idx, t] <- v_no_work[idx_no_work]
        Cpolicy_work[i, y_idx, t] <- c_no_work[idx_no_work]
        Apolicy_work[i, y_idx, t] <- agrid[idx_no_work]
        Workpolicy[i, y_idx, t] <- 0
      }
    }
  }
  
  for (t in (Ret - 2):1) {
    for (y_idx in 1:Ny) {
      y_today <- y_states[y_idx]
      tax <- tax_rates[y_idx]
      
      for (i in 1:Na) {
        a_today <- agrid[i]
        
        
        c_no_work <- R*a_today + unem_b - agrid
        valid_no_work <- c_no_work > 0
        
        v_no_work <- rep(-1e10, Na)
        if (sum(valid_no_work) > 0) {
          u_no_work <- u_vec(c_no_work[valid_no_work], gamma)
          EV_no_work <- V_work[valid_no_work, , (t + 1)] %*% Pi[y_idx, ]
          v_no_work[valid_no_work] <- u_no_work + beta * EV_no_work
        }
        
        
        c_work <- R*a_today + (1 - tax) * y_today - agrid
        valid_work <- c_work > 0
        
        v_work <- rep(-1e10, Na)
        if (sum(valid_work) > 0) {
          u_work <- u_vec(c_work[valid_work], gamma)
          EV_work <- V_work[valid_work, , (t + 1)] %*% Pi[y_idx, ]
          v_work[valid_work] <- u_work - diswork + beta * EV_work
        }
        
        
        idx_no_work <- which.max(v_no_work)
        idx_work <- which.max(v_work)
        
        if (v_work[idx_work] > v_no_work[idx_no_work]) {
          V_work[i, y_idx, t] <- v_work[idx_work]
          Cpolicy_work[i, y_idx, t] <- c_work[idx_work]
          Apolicy_work[i, y_idx, t] <- agrid[idx_work]
          Workpolicy[i, y_idx, t] <- 1
        } else {
          V_work[i, y_idx, t] <- v_no_work[idx_no_work]
          Cpolicy_work[i, y_idx, t] <- c_no_work[idx_no_work]
          Apolicy_work[i, y_idx, t] <- agrid[idx_no_work]
          Workpolicy[i, y_idx, t] <- 0
        }
      }
    }
  }
  
  
  n_sim <- nsim
  a_sim_all <- matrix(0, nrow = n_sim, ncol = T + 1)
  c_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  y_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  me_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  work_sim_all <- matrix(0, nrow = n_sim, ncol = T)
  
  for (sim in 1:n_sim) {
    a_sim <- numeric(T + 1)
    c_sim <- numeric(T)
    y_sim <- numeric(T)
    me_sim <- numeric(T)
    work_sim <- numeric(T)
    y_idx <- 2
    
    a_sim[1] <- a0
    
    for (t in 1:(Ret - 1)) {
      idx_des <- which.min(abs(agrid - a_sim[t]))
      work_sim[t] <- Workpolicy[idx_des, y_idx, t]
      a_sim[(t + 1)] <- Apolicy_work[idx_des, y_idx, t]
      
      if (work_sim[t] == 1) {
        y_sim[t] <- y_states[y_idx]
        tax <- tax_rates[y_idx]
        c_sim[t] <- R*a_sim[t] + (1 - tax) * y_sim[t] - a_sim[(t + 1)]
      } else {
        y_sim[t] <- unem_b
        c_sim[t] <- R*a_sim[t] + y_sim[t] - a_sim[(t + 1)]
      }
      
      y_idx <- sample(1:Ny, size = 1, prob = Pi[y_idx, ])
    }
    
    for (t in Ret:T) {
      if (t == Ret) {
        me_idx <- sample(1:Nme, size = 1, prob = c(1, 0, 0))
      }
      
      idx_des <- which.min(abs(agrid - a_sim[t]))
      a_sim[(t + 1)] <- Apolicy_retired[idx_des, me_idx, (t - (Ret - 1))]
      
      y_sim[t] <- pension
      work_sim[t] <- 0
      me_sim[t] <- me_states[me_idx]
      c_sim[t] <- R*a_sim[t] + y_sim[t] - a_sim[(t + 1)] - me_sim[t] * (1 - tau_me)
      
      me_idx <- sample(1:Nme, size = 1, prob = Pi_me[me_idx, ])
    }
    
    a_sim_all[sim, ] <- a_sim
    c_sim_all[sim, ] <- c_sim
    y_sim_all[sim, ] <- y_sim
    me_sim_all[sim, ] <- me_sim
    work_sim_all[sim, ] <- work_sim
  }
  
  
  return(list(
    V_work = V_work,
    Cpolicy_work = Cpolicy_work,
    Apolicy_work = Apolicy_work,
    V_retired = V_retired,
    Cpolicy_retired = Cpolicy_retired,
    Apolicy_retired = Apolicy_retired,
    WorkPolicy = Workpolicy,
    a_sim_all = a_sim_all,
    c_sim_all = c_sim_all,
    y_sim_all = y_sim_all,
    me_sim_all = me_sim_all,
    work_sim_all = work_sim_all,
    agrid = agrid,
    y_states = y_states,
    me_states = me_states
  ))
}


start<-Sys.time()

if (exists(".Random.seed")) rm(.Random.seed)
BASELINE_DISWORK <- 0.4
BASELINE_UNEM_B <- 0.5
set.seed(3)
results_baseline <- vfi_lc_fast(nsim = 500,unem_b = BASELINE_UNEM_B,diswork = BASELINE_DISWORK)

mean_c_data <- mean(results_baseline$c_sim_all)
mean_a_data <- mean(results_baseline$a_sim_all)    
mean_c_data_sq   <- mean(results_baseline$c_sim_all^2)


smm_objective <- function(x) {

  ## Solve model (YOUR solver)
  #set.seed(1)
  results <- vfi_lc_fast(nsim = 500,
    gamma   = x,
    unem_b  = BASELINE_UNEM_B,
    diswork = BASELINE_DISWORK
  )
  
  ## Simulated moments
  mean_a_sim <- mean(results$a_sim_all)
  mean_c_sim<-mean(results$c_sim_all)
  mean_c_sim_sq   <- mean(results$c_sim_all^2)
  
  ## Moment differences
  diff <- c(
    mean_c_sim-mean_c_data,
    mean_a_sim-mean_a_data,
    mean_c_sim_sq-mean_c_data_sq 
  )
  
  obj<-sum(diff^2)
  
  ## Identity weighting matrix
  return(obj)
}


gamma_init <- 1.5


est <- optim(
  par     = gamma_init,
  fn      = smm_objective,
  method  = "Brent",
  lower   = 1,
  upper   = 8
)

est$par
est$value

#set.seed(1)
results <- vfi_lc_fast(nsim = 500,
                       gamma   = est$par,
                       unem_b  = BASELINE_UNEM_B,
                       diswork = BASELINE_DISWORK
)

end<-Sys.time()
end-start



observed_sd      <- sd(results_baseline$c_sim_all)
simulated_sd     <- sd(results$c_sim_all)
true_gamma       <- 2
estimated_gamma  <- est$par


estimation_table <- data.frame(
  Statistic = c(
    "Observed Std. of Consumption",
    "Simulated Std. of Consumption",
    "True \u03B3",
    "Estimated \u03B3"
  ),
  Value = round(c(
    observed_sd,
    simulated_sd,
    true_gamma,
    estimated_gamma
  ), 4)
)

print(estimation_table, row.names = FALSE)
colnames(estimation_table) <- c("Statistic", "Value")


tt <- ttheme_minimal(
  core = list(
    fg_params = list(fontsize = 12),
    bg_params = list(col = "black", fill = NA, lwd = 0.8)
  ),
  colhead = list(
    fg_params = list(fontsize = 12, fontface = "bold"),
    bg_params = list(col = "black", fill = NA, lwd = 0.8)
  )
)


grid.newpage()

pushViewport(viewport(
  layout = grid.layout(
    nrow = 2, ncol = 1,
    heights = unit(c(0.6, 6), "cm")
  )
))


grid.text(
  "Simulated Method of Moments: Consumption Volatility",
  vp = viewport(layout.pos.row = 1),
  y = unit(0, "npc"),
  just = "bottom",
  gp = gpar(fontsize = 14, fontface = "bold")
)


grid.table(
  estimation_table,
  rows = NULL,
  theme = tt,
  vp = viewport(layout.pos.row = 2)
)

