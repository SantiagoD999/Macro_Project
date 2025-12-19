
#### LABOR SUPPLY AND WORK DECISIONS ANALYSIS ####


library(ggplot2)
library(gridExtra)
library(reshape2)
library(ineq)
library(tidyverse)
library(Rtauchen)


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

matrix(c(
  0.9, 0.1, 0,
  0.1, 0.8, 0.1,
  0, 0.1, 0.9
), nrow = 3, byrow = TRUE)

rhocoef<-0.95
varinerr<-0.01
results_tm = Rtauchen(10, sqrt(varinerr), rhocoef,2)
process<-Tgrid(10, sqrt(varinerr), rhocoef,2)
y_states_tauch<-1+exp(process)
Pi_tauch<-results_tm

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
  
  # Setup
  agrid <- seq(from = amin, to = amax, length = Na)
  Ny <- length(y_states)
  Nme <- length(me_states)
  
  tax_rates <- precompute_taxes(y_states, tau)

  bequest_values <- b_vec(agrid, phi, gammab)
  
  
  # Initialize arrays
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
  
  # RETIREMENT PERIOD BACKWARD INDUCTION (VECTORIZED)
  for (t in (T - Ret + 1):1) {
    for (me_idx in 1:Nme) {
      me_today <- me_states[me_idx]
      
      # Speed Improvement 6: Vectorize over asset choices
      for (i in 1:Na) {
        a_today <- agrid[i]
        
        # Vectorized consumption calculation
        c_vec <-  R*a_today + pension - agrid - me_today * (1 - tau_me)
        
        # Only evaluate valid consumption choices
        valid <- c_vec > 0
        
        if (sum(valid) > 0) {
          # Vectorized utility calculation
          u_vals <- rep(-1e10, Na)
          u_vals[valid] <- u_vec(c_vec[valid], gamma)
          
          # Vectorized expected value calculation
          EV_vec <- V_retired[, , (t + 1)] %*% Pi_me[me_idx, ]
          
          # Vectorized total value
          v_vals <- u_vals + beta * (s[t] * EV_vec + (1 - s[t]) * bequest_values)
          
          # Find optimal choice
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
  
  # WORKING PERIOD BACKWARD INDUCTION
  V_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Cpolicy_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Apolicy_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Workpolicy <- array(0, dim = c(Na, Ny, (Ret - 1)))
  
  # Period before retirement (special case with uniform medical transition)
  t <- Ret - 1
  for (y_idx in 1:Ny) {
    y_today <- y_states[y_idx]
    tax <- tax_rates[y_idx]
    
    for (i in 1:Na) {
      a_today <- agrid[i]
      
      # Option 1: Don't work
      c_no_work <-  R*a_today + unem_b - agrid
      valid_no_work <- c_no_work > 0
      
      v_no_work <- rep(-1e10, Na)
      if (sum(valid_no_work) > 0) {
        u_no_work <- u_vec(c_no_work[valid_no_work], gamma)
        EV_no_work <- V_retired[valid_no_work, , 1] %*% c(1, 0, 0)
        v_no_work[valid_no_work] <- u_no_work + beta * EV_no_work
      }
      
      # Option 2: Work
      c_work <- R*a_today + (1 - tax) * y_today - agrid
      valid_work <- c_work > 0
      
      v_work <- rep(-1e10, Na)
      if (sum(valid_work) > 0) {
        u_work <- u_vec(c_work[valid_work], gamma)
        EV_work <- V_retired[valid_work, , 1] %*% c(1, 0, 0)
        v_work[valid_work] <- u_work - diswork + beta * EV_work
      }
      
      # Choose best option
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
  
  # Earlier working periods
  for (t in (Ret - 2):1) {
    for (y_idx in 1:Ny) {
      y_today <- y_states[y_idx]
      tax <- tax_rates[y_idx]
      
      for (i in 1:Na) {
        a_today <- agrid[i]
        
        # Option 1: Don't work (vectorized)
        c_no_work <- R*a_today + unem_b - agrid
        valid_no_work <- c_no_work > 0
        
        v_no_work <- rep(-1e10, Na)
        if (sum(valid_no_work) > 0) {
          u_no_work <- u_vec(c_no_work[valid_no_work], gamma)
          EV_no_work <- V_work[valid_no_work, , (t + 1)] %*% Pi[y_idx, ]
          v_no_work[valid_no_work] <- u_no_work + beta * EV_no_work
        }
        
        # Option 2: Work (vectorized)
        c_work <- R*a_today + (1 - tax) * y_today - agrid
        valid_work <- c_work > 0
        
        v_work <- rep(-1e10, Na)
        if (sum(valid_work) > 0) {
          u_work <- u_vec(c_work[valid_work], gamma)
          EV_work <- V_work[valid_work, , (t + 1)] %*% Pi[y_idx, ]
          v_work[valid_work] <- u_work - diswork + beta * EV_work
        }
        
        # Choose best option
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
  
  # SIMULATION (same as before - already fairly efficient)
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
  #       tax <- tax_rates[y_idx]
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
  # 
  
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
BASELINE_DISWORK <- 0.4
BASELINE_UNEM_B <- 0.5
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

# Create a long-format data frame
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

# Set factor levels for legend order
df_lifecycle$Variable <- factor(df_lifecycle$Variable, 
                                levels = c("Labor Income", "Medical Expenditures", 
                                           "Asset Holdings", "Consumption"))

# Create the plot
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

# Plot 1: Value Function at Age 66 (Retired)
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

# Plot 2: Value Function at Age 45 (Working)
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


"If you allow for negative assets then always hitting the borrowing constraint."

# Work Optimal Policy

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


# Calculate quantiles (25th, 50th, 75th) for each variable at each age

# For consumption
q_c <- apply(results_baseline$c_sim_all, 2, quantile, probs = c(0.25, 0.5, 0.75))

# For income
q_y <- apply(results_baseline$y_sim_all, 2, quantile, probs = c(0.25, 0.5, 0.75))

# For assets
q_a <- apply(results_baseline$a_sim_all, 2, quantile, probs = c(0.25, 0.5, 0.75))

# For medical expenditures
q_me <- apply(results_baseline$me_sim_all, 2, quantile, probs = c(0.25, 0.5, 0.75))

# Create data frame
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

# Set factor levels
df_quantiles$Variable <- factor(df_quantiles$Variable, 
                                levels = c("Labor Income", "Medical Expenditures", 
                                           "Asset Holdings", "Consumption"))
df_quantiles$Quantile <- factor(df_quantiles$Quantile, 
                                levels = c("25th", "50th", "75th"))

# Create facet plot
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





# Select a subset of simulations to plot (e.g., first 50)
n_paths <- 50
ages_asset <- 1:(T+1)

# Create data frame with selected paths
df_assets <- data.frame(
  Age = rep(ages_asset+19, n_paths),
  Assets = c(t(results_baseline$a_sim_all[1:n_paths, ])),
  SimID = rep(1:n_paths, each = length(ages_asset))
)

# Calculate average path for emphasis
avg_assets <- colMeans(results_baseline$a_sim_all)
df_avg <- data.frame(Age = ages_asset, Assets = avg_assets)

# Create the plot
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


#### Pension Generosity Effects #####


cat("Analyzing pension generosity effects...\n")

pension_grid <- seq(0, 2, by=0.2)
n_pension <- length(pension_grid)

# Storage for results
work_prob_40_44 <- numeric(n_pension)
work_prob_35_39 <- numeric(n_pension)
work_prob_30_34 <- numeric(n_pension)
work_prob_1_20 <- numeric(n_pension)
work_prob_all <- numeric(n_pension)
effective_ret_ages <- numeric(n_pension)
mean_assets_at_46 <- numeric(n_pension)

for(i in seq_along(pension_grid)) {
  cat(sprintf("  Pension level: %.1f\n", pension_grid[i]))
  res <- vfi_lc_fast(pension = pension_grid[i],unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK)
  
  work_prob_40_44[i] <- mean(res$work_sim_all[, 40:44])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_1_20[i] <- mean(res$work_sim_all[, 1:20])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets_at_46[i] <- mean(res$a_sim_all[, 46])
  
  lfp_temp <- colMeans(res$work_sim_all)
  eff_ret <- which(lfp_temp[1:(Ret-1)] < 0.5)[1]
  effective_ret_ages[i] <- ifelse(is.na(eff_ret), Ret, eff_ret)
}

# Plot 1: Labor force participation by pension level
df_pension <- data.frame(
  pension = rep(pension_grid, 4),
  work_prob = c(work_prob_1_20,work_prob_30_34, work_prob_35_39, work_prob_40_44),
  age_group = rep(c("Ages 20-49","Ages 49-53", "Ages 54-58", "Ages 59-63"), each = n_pension)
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

# Plot 2: Effective retirement age and mean assets
df_ret_age <- data.frame(
  pension = pension_grid, 
  eff_ret_age = effective_ret_ages,
  mean_assets = mean_assets_at_46
)

ggplot(df_ret_age, aes(x = pension, y = eff_ret_age)) +
  geom_line(size = 1.2, color = "darkred") +
  geom_point(size = 3, color = "darkred") +
  labs(title = "Effective Retirement Age",
       x = "Pension Level",
       y = "Age") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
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

pension_grid <- seq(1, 5, by=0.8)
n_pension <- length(pension_grid)

# Storage for results
work_prob_40_44 <- numeric(n_pension)
work_prob_35_39 <- numeric(n_pension)
work_prob_30_34 <- numeric(n_pension)
work_prob_20_33 <- numeric(n_pension)
work_prob_1_20 <- numeric(n_pension)
work_prob_all <- numeric(n_pension)
effective_ret_ages <- numeric(n_pension)
mean_assets_at_46 <- numeric(n_pension)

for(i in seq_along(pension_grid)) {
  cat(sprintf(" Bequest Preference Parameter: %.1f\n", pension_grid[i]))
  res <- vfi_lc_fast(phi = pension_grid[i],unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK)
  
  work_prob_40_44[i] <- mean(res$work_sim_all[, 40:45])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_20_33[i] <- mean(res$work_sim_all[, 20:33])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets_at_46[i] <- mean(res$a_sim_all[, 46])
  
  lfp_temp <- colMeans(res$work_sim_all)
  eff_ret <- which(lfp_temp[1:(Ret-1)] < 0.5)[1]
  effective_ret_ages[i] <- ifelse(is.na(eff_ret), Ret, eff_ret)
}

# Plot 1: Labor force participation by bequest motive level
df_pension <- data.frame(
  pension = rep(pension_grid, 4),
  work_prob = c(work_prob_20_33,work_prob_30_34, work_prob_35_39, work_prob_40_44),
  age_group = rep(c("Ages 39-52","Ages 49-53", "Ages 54-58", "Ages 59-64"), each = n_pension)
)

ggplot(df_pension, aes(x = pension, y = work_prob, color = age_group)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  labs(title = "Labor Force Participation Rate by Bequest Preference",
       x = "Bequest Preference Parameter",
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

# Plot 2: Effective retirement age and mean assets
df_ret_age <- data.frame(
  pension = pension_grid, 
  eff_ret_age = effective_ret_ages,
  mean_assets = mean_assets_at_46
)

ggplot(df_ret_age, aes(x = pension, y = eff_ret_age)) +
  geom_line(size = 1.2, color = "darkred") +
  geom_point(size = 3, color = "darkred") +
  labs(title = "Effective Retirement Age",
       x = "Pension Level",
       y = "Age") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
  )

ggplot(df_ret_age, aes(x = pension, y = mean_assets)) +
  geom_line(size = 1.2, color = "darkblue") +
  geom_point(size = 3, color = "darkblue") +
  labs(title = "Mean Assets at Age 46",
       x = "Pension Level",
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

# Run counterfactuals with different risk sources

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

retage_grid <- seq(1, 5, by=0.5)
n_retage <- length(retage_grid)

# Storage for results
work_prob_40_44 <- numeric(n_retage)
work_prob_35_39 <- numeric(n_retage)
work_prob_30_34 <- numeric(n_retage)
work_prob_1_20 <- numeric(n_retage)
work_prob_all <- numeric(n_retage)
mean_assets_at_46 <- numeric(n_retage)

for(i in seq_along(retage_grid)) {
  cat(sprintf(" Risk Aversion : %.1f\n", retage_grid[i]))
  res <- vfi_lc_fast(pension=1,gamma = retage_grid[i] , unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK)
  work_prob_40_44[i] <- mean(res$work_sim_all[, 40:44])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_1_20[i] <- mean(res$work_sim_all[, 1:20])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets_at_46[i] <- mean(res$a_sim_all[, 46])
  
}

df_ret <- data.frame(
  retage = rep(retage_grid, 4),
  work_prob = c(work_prob_1_20,work_prob_30_34, work_prob_35_39, work_prob_40_44),
  age_group = rep(c("Ages 20-39","Ages 49-53", "Ages 54-58", "Ages 59-63"), each = n_retage)
)

ggplot(df_ret, aes(x = retage, y = work_prob, color = age_group)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  labs(title = "Labor Force Participation Rate by Degree of Risk Aversion",
       x = "Risk Aversion Coefficient",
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


#### Co-Payment for Medical Expenditures Analysis ####


taume_grid <- seq(0, 1, by=0.2)
n_taume <- length(taume_grid)

# Storage for results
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
       x = "Rate",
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

# Reshape data to long format for ggplot
df_med_assets <- data.frame(
  taume = taume_grid,
  Age_46 = mean_assets_at_46,
  Age_20 = mean_assets_at_20
)

df_long <- df_med_assets %>%
  pivot_longer(cols = c(Age_46, Age_20), 
               names_to = "Age_Group", 
               values_to = "Mean_Assets")

# Create the plot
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
  "Ages 59-62" = 40:45
)

# Storage for quantiles across age groups
quantiles_to_calc <- c(0.1, 0.25, 0.5, 0.75, 0.9)
n_age_groups <- length(age_groups)

# Create storage matrix
asset_quantiles_by_age <- array(NA, 
                                dim = c(n_tax, n_age_groups, length(quantiles_to_calc)),
                                dimnames = list(
                                  tax = paste0("tau_", tax_grid),
                                  age_group = names(age_groups),
                                  quantile = paste0("q", quantiles_to_calc * 100)
                                ))
# Storage for results
work_prob_40_45 <- numeric(n_tax)
work_prob_35_39 <- numeric(n_tax)
work_prob_30_34 <- numeric(n_tax)
work_prob_25_29 <- numeric(n_tax)
work_prob_20_24 <- numeric(n_tax)
work_prob_all <- numeric(n_tax)
mean_assets_at_46 <- numeric(n_tax)

for(i in seq_along(tax_grid)) {
  cat(sprintf("Tax Scheme: %.1f\n", tax_grid[i]))
  res <- vfi_lc_fast(tau = tax_grid[i],pension=1 ,unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK)
  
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

# Create data frame with proper labels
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
                           levels = c("Ages 20-24", "Ages 25-29", "Ages 49-53", 
                                      "Ages 54-58", "Ages 59-62"))

# Plot 1: Lines with age groups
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
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )+
   theme(legend.position = "bottom")


 # Plot: Mean Assets at Retirement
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
    title = "Asset Accumulation Over Life Cycle by Quantile",
    x = "Age Group",
    y = "Assets",
    color = "Tax Scheme"
  ) +
  theme_minimal(base_size = 12) +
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


# Prepare data for individual wealth paths
df_wealth_paths <- data.frame(
  age = 1:81,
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

# Individual wealth paths plot
ggplot(df_wealth_paths_long, aes(x = age, y = assets, group = individual)) +
  geom_line(alpha = 0.6, linewidth = 0.8, color = "steelblue") +
  geom_point(data = df_zero_points, aes(x = age, y = assets), 
             color = "red", size = 3, alpha = 0.8, inherit.aes = FALSE) +
  geom_vline(xintercept = 46, linetype = "dashed", color = "red", alpha = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "blue", alpha = 0.7) +
  scale_x_continuous(labels = function(x) x + 19) +
  labs(title = "Individual Wealth Paths (100 Individuals)",
       x = "Age",
       y = "Assets",
       caption = "") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    plot.caption = element_text(hjust = 0, color = "gray40", size = 10)
  )

# Plot wealth inequality evolution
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

# First plot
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

# Second plot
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

# When do they hit zero?
poor_hit_zero <- apply(results_baseline$a_sim_all[poor_idx, 46:81], 1, 
                       function(x) which(x < 0.0001)[1])
rich_hit_zero <- apply(results_baseline$a_sim_all[rich_idx, 46:81], 1,
                       function(x) which(x < 0.0001)[1])

# Compare
cat("Poor hit zero at age:", mean(poor_hit_zero, na.rm=T) + 45+19, "\n")
cat("Rich hit zero at age:", mean(rich_hit_zero, na.rm=T) + 45+19, "\n")

# Prepare data for asset depletion plot
df_assets <- data.frame(
  age = rep(46:80, 2),
  mean_assets = c(
    colMeans(results_baseline$a_sim_all[rich_idx, 46:80]),
    colMeans(results_baseline$a_sim_all[poor_idx, 46:80])
  ),
  group = rep(c("High Wealth at retirement", " Low Wealth at retirement"), each = 35)
)

# Asset depletion plot
ggplot(df_assets, aes(x = age+19, y = mean_assets, color = group)) +
  geom_line(linewidth = 1) +
  labs(title = "Asset Depletion by Wealth at Retirement",
       x = "Age",
       y = "Mean Assets",
       color = "Group") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    legend.position = "bottom"
  )


poor_consumption <- colMeans(results_baseline$c_sim_all[poor_idx, 46:80])
rich_consumption <- colMeans(results_baseline$c_sim_all[rich_idx, 46:80])


# Prepare data for consumption plot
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

# Parameters
gamma <- 2  # Your risk aversion parameter (adjust as needed)

CEV_work <- (results_progressive$V_work/results_baseline$V_work)^(1/(1-gamma)) - 1

CEV_retired <- (results_progressive$V_retired / results_baseline$V_retired)^(1/(1-gamma)) - 1

# Summary statistics
cat("CEV for Working Period:\n")
cat("Mean:", mean(CEV_work, na.rm = TRUE), "\n")
cat("Min:", min(CEV_work, na.rm = TRUE), "\n")
cat("Max:", max(CEV_work, na.rm = TRUE), "\n\n")

max_idx <- which.max(CEV_work)
cat("Linear index of maximum CEV:", max_idx, "\n")
cat("Maximum CEV value:", CEV_work[max_idx], "\n\n")

dims <- dim(results_baseline$V_work)
cat("Dimensions [asset, shock, age]:", dims, "\n\n")

# Convert linear index to 3D subscripts
max_location <- arrayInd(max_idx, dims)
age_idx <- max_location[3]
asset_idx <- max_location[1]
shock_idx <- max_location[2]

cat("Maximum CEV occurs at:\n")
cat("  Age index:", age_idx, "\n")
cat("  Asset index:", asset_idx, "\n")
cat("  Shock index:", shock_idx, "\n\n")
CEV_work[1,3,29]
(results_progressive$V_work[1,3,29]/results_baseline$V_work[1,3,29])^(1/(1-gamma))-1

"If you have high income you are going to be much worse if you face a progressive
income scheme taxation."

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
  
  # Compute ECDF manually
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
    pension = 1, 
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

# Check if WorkPolicy exists and extract it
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
  # Fallback plot if WorkPolicy unavailable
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
























#### Pension Generosity Effects Tauchen's Method #####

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
BASELINE_UNEM_B <- 0.2
cat("Analyzing pension generosity effects...\n")

pension_grid <- seq(0, 2/4,by=0.1)
n_pension <- length(pension_grid)

# Storage for results
work_prob_40_44 <- numeric(n_pension)
work_prob_35_39 <- numeric(n_pension)
work_prob_30_34 <- numeric(n_pension)
work_prob_1_20 <- numeric(n_pension)
work_prob_all <- numeric(n_pension)
effective_ret_ages <- numeric(n_pension)
mean_assets_at_46 <- numeric(n_pension)

for(i in seq_along(pension_grid)) {
  cat(sprintf("  Pension level: %.3f\n", pension_grid[i]))
  res <- vfi_lc_fast(pension = pension_grid[i],y_states=y_states_tauch,
                     unem_b = BASELINE_UNEM_B, diswork = BASELINE_DISWORK,
                     Pi=Pi_tauch)
  
  work_prob_40_44[i] <- mean(res$work_sim_all[, 40:44])
  work_prob_35_39[i] <- mean(res$work_sim_all[, 35:39])
  work_prob_30_34[i] <- mean(res$work_sim_all[, 30:34])
  work_prob_1_20[i] <- mean(res$work_sim_all[, 1:20])
  work_prob_all[i] <- mean(res$work_sim_all[, 1:45])
  mean_assets_at_46[i] <- mean(res$a_sim_all[, 46])
  
  lfp_temp <- colMeans(res$work_sim_all)
  eff_ret <- which(lfp_temp[1:(Ret-1)] < 0.5)[1]
  effective_ret_ages[i] <- ifelse(is.na(eff_ret), Ret, eff_ret)
}

# Plot 1: Labor force participation by pension level
df_pension <- data.frame(
  pension = rep(pension_grid, 4),
  work_prob = c(work_prob_1_20,work_prob_30_34, work_prob_35_39, work_prob_40_44),
  age_group = rep(c("Ages 20-49","Ages 49-53", "Ages 54-58", "Ages 59-63"), each = n_pension)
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

# Plot 2: Effective retirement age and mean assets
df_ret_age <- data.frame(
  pension = pension_grid, 
  eff_ret_age = effective_ret_ages,
  mean_assets = mean_assets_at_46
)

ggplot(df_ret_age, aes(x = pension, y = eff_ret_age)) +
  geom_line(size = 1.2, color = "darkred") +
  geom_point(size = 3, color = "darkred") +
  labs(title = "Effective Retirement Age",
       x = "Pension Level",
       y = "Age") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray40"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3)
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




##### TEST VFI CODE #####


vfi_lc<-function(
    beta = 0.96,
    R =1.02, 
    amin = 0,
    amax = 50, 
    Na = 301,
    T = 80,
    gamma = 2, 
    Ret = 46,
    pension=0,
    y_states = c(1, 2, 3),
    me_states = c(0.1,0.2,0.4),
    #d = (T-Ret+1),
    #s=rep(1,d),
    s = 1-c(
      0.013054,  # 65-66 (46)
      0.014088,  # 66-67
      0.015075,  # 67-68
      0.016150,  # 68-69
      0.017324,  # 69-70
      0.018460,  # 70-71
      0.019921,  # 71-72
      0.021541,  # 72-73
      0.023476,  # 73-74
      0.025685,  # 74-75
      0.028219,  # 75-76
      0.030546,  # 76-77
      0.034523,  # 77-78
      0.037655,  # 78-79
      0.042211,  # 79-80
      0.046538,  # 80-81
      0.052311,  # 81-82
      0.058338,  # 82-83
      0.064645,  # 83-84
      0.071961,  # 84-85
      0.079677,  # 85-86
      0.089580,  # 86-87
      0.100503,  # 87-88
      0.112498,  # 88-89
      0.125607,  # 89-90
      0.139858,  # 90-91
      0.155262,  # 91-92
      0.171809,  # 92-93
      0.189467,  # 93-94
      0.208176,  # 94-95
      0.227850,  # 95-96
      0.248376,  # 96-97
      0.269615,  # 97-98
      0.291405,  # 98-99
      0.313565,  # 99-100
      1.000000   # 100+
    ),
    nsim=1000,a0=0,tau=0,diswork=0,unem_b=0,phi=1.69,gammab=1.5,b_bar=0,tau_me=0,
    
    Pi=matrix(c(
      0.9, 0.1, 0,
      0.1, 0.8, 0.1,
      0,   0.1, 0.9
    ), nrow = 3, byrow = TRUE),Pi_me=matrix(c(
      0.8, 0.18, 0.02,
      0.4, 0.4, 0.2,
      0.20,   0.30, 0.50
    ), nrow = 3, byrow = TRUE)){
  
  agrid = seq(from = amin, to = amax, length=Na)
  Ny = length(y_states)
  Nme = length(me_states)
  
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

#### OPTIMIZED LIFE-CYCLE MODEL WITH MULTIPLE SPEED IMPROVEMENTS #####

# Speed Improvement 1: Vectorize utility and bequest functions
u_vec <- function(x, gamma) {
  if (gamma != 1) {
    return(((x)^(1-gamma) - 1) / (1-gamma))
  } else {
    return(log(x))
  }
}

b_vec <- function(x, phi, gammab) {
  return(phi * (x + 9)^(1-gammab) / (1-gammab))
}

# Speed Improvement 2: Pre-compute tax rates for all income states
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

vfi_lc <- function(
    beta = 0.96,
    R = 1.02, 
    amin = 0,
    amax = 50, 
    Na = 301,
    T = 80,
    gamma = 2, 
    Ret = 46,
    pension = 0,
    y_states = c(1, 2, 3),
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
    ), nrow = 3, byrow = TRUE),
    Pi_me = matrix(c(
      0.8, 0.18, 0.02,
      0.4, 0.4, 0.2,
      0.20, 0.30, 0.50
    ), nrow = 3, byrow = TRUE)) {
  
  # Setup
  agrid <- seq(from = amin, to = amax, length = Na)
  Ny <- length(y_states)
  Nme <- length(me_states)
  
  # Speed Improvement 3: Pre-compute taxes
  tax_rates <- precompute_taxes(y_states, tau)
  
  # Speed Improvement 4: Pre-compute bequest values for all grid points
  bequest_values <- b_vec(agrid, phi, gammab)
  
  # Speed Improvement 5: Pre-compute consumption grids
  # For retirement: C = R*a_today + pension - a_next - me*(1-tau_me)
  # For work: C = R*a_today + (1-tax)*y - a_next
  
  # Initialize arrays
  V_retired <- array(0, dim = c(Na, Nme, T - Ret + 2))
  Cpolicy_retired <- array(0, dim = c(Na, Nme, T - Ret + 1))
  Apolicy_retired <- array(0, dim = c(Na, Nme, T - Ret + 1))
  
  # Terminal condition
  for (i in 1:Na) {
    for (me_idx in 1:Nme) {
      V_retired[i, me_idx, (T - Ret + 2)] <- bequest_values[i]
    }
  }
  
  V_retired[agrid < 0, ,(T-Ret+2)] <- -1e12
  
  # RETIREMENT PERIOD BACKWARD INDUCTION (VECTORIZED)
  for (t in (T - Ret + 1):1) {
    for (me_idx in 1:Nme) {
      me_today <- me_states[me_idx]
      
      # Speed Improvement 6: Vectorize over asset choices
      for (i in 1:Na) {
        a_today <- agrid[i]
        
        # Vectorized consumption calculation
        c_vec <-  a_today + pension - agrid/R - me_today * (1 - tau_me)
        
        # Only evaluate valid consumption choices
        valid <- c_vec > 0
        
        if (sum(valid) > 0) {
          # Vectorized utility calculation
          u_vals <- rep(-1e10, Na)
          u_vals[valid] <- u_vec(c_vec[valid], gamma)
          
          # Vectorized expected value calculation
          EV_vec <- V_retired[, , (t + 1)] %*% Pi_me[me_idx, ]
          
          # Vectorized total value
          v_vals <- u_vals + beta * (s[t] * EV_vec + (1 - s[t]) * bequest_values)
          
          # Find optimal choice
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
  
  # WORKING PERIOD BACKWARD INDUCTION
  V_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Cpolicy_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Apolicy_work <- array(0, dim = c(Na, Ny, (Ret - 1)))
  Workpolicy <- array(0, dim = c(Na, Ny, (Ret - 1)))
  
  # Period before retirement (special case with uniform medical transition)
  t <- Ret - 1
  for (y_idx in 1:Ny) {
    y_today <- y_states[y_idx]
    tax <- tax_rates[y_idx]
    
    for (i in 1:Na) {
      a_today <- agrid[i]
      
      # Option 1: Don't work
      c_no_work <-  a_today + unem_b - agrid/R
      valid_no_work <- c_no_work > 0
      
      v_no_work <- rep(-1e10, Na)
      if (sum(valid_no_work) > 0) {
        u_no_work <- u_vec(c_no_work[valid_no_work], gamma)
        EV_no_work <- V_retired[valid_no_work, , 1] %*% c(1, 0, 0)
        v_no_work[valid_no_work] <- u_no_work + beta * EV_no_work
      }
      
      # Option 2: Work
      c_work <- a_today + (1 - tax) * y_today - agrid/R
      valid_work <- c_work > 0
      
      v_work <- rep(-1e10, Na)
      if (sum(valid_work) > 0) {
        u_work <- u_vec(c_work[valid_work], gamma)
        EV_work <- V_retired[valid_work, , 1] %*% c(1, 0, 0)
        v_work[valid_work] <- u_work - diswork + beta * EV_work
      }
      
      # Choose best option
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
  
  # Earlier working periods
  for (t in (Ret - 2):1) {
    for (y_idx in 1:Ny) {
      y_today <- y_states[y_idx]
      tax <- tax_rates[y_idx]
      
      for (i in 1:Na) {
        a_today <- agrid[i]
        
        # Option 1: Don't work (vectorized)
        c_no_work <- a_today + unem_b - agrid/R
        valid_no_work <- c_no_work > 0
        
        v_no_work <- rep(-1e10, Na)
        if (sum(valid_no_work) > 0) {
          u_no_work <- u_vec(c_no_work[valid_no_work], gamma)
          EV_no_work <- V_work[valid_no_work, , (t + 1)] %*% Pi[y_idx, ]
          v_no_work[valid_no_work] <- u_no_work + beta * EV_no_work
        }
        
        # Option 2: Work (vectorized)
        c_work <- a_today + (1 - tax) * y_today - agrid/R
        valid_work <- c_work > 0
        
        v_work <- rep(-1e10, Na)
        if (sum(valid_work) > 0) {
          u_work <- u_vec(c_work[valid_work], gamma)
          EV_work <- V_work[valid_work, , (t + 1)] %*% Pi[y_idx, ]
          v_work[valid_work] <- u_work - diswork + beta * EV_work
        }
        
        # Choose best option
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
  
  # SIMULATION (same as before - already fairly efficient)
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
        c_sim[t] <- a_sim[t] + (1 - tax) * y_sim[t] - a_sim[(t + 1)]/R
      } else {
        y_sim[t] <- unem_b
        c_sim[t] <- a_sim[t] + y_sim[t] - a_sim[(t + 1)]/R
      }
      
      y_idx <- sample(1:Ny, size = 1, prob = Pi[y_idx, ])
    }
    
    for (t in Ret:T) {
      if (t == Ret) {
        me_idx <- sample(1:Nme, size = 1, prob = c(1/3, 1/3, 1/3))
      }
      
      idx_des <- which.min(abs(agrid - a_sim[t]))
      a_sim[(t + 1)] <- Apolicy_retired[idx_des, me_idx, (t - (Ret - 1))]
      
      y_sim[t] <- pension
      work_sim[t] <- 0
      me_sim[t] <- me_states[me_idx]
      c_sim[t] <- a_sim[t] + y_sim[t] - a_sim[(t + 1)]/R - me_sim[t] * (1 - tau_me)
      
      me_idx <- sample(1:Nme, size = 1, prob = Pi_me[me_idx, ])
    }
    
    a_sim_all[sim, ] <- a_sim
    c_sim_all[sim, ] <- c_sim
    y_sim_all[sim, ] <- y_sim
    me_sim_all[sim, ] <- me_sim
    work_sim_all[sim, ] <- work_sim
  }
  
  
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
  #       tax <- tax_rates[y_idx]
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
  # 
  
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

# BENCHMARK COMPARISON
cat("Testing speed improvements...\n")
cat("Running original version...\n")
system.time({
  res_old <- vfi_lc(amin=0,phi=2,pension=3,s=rep(1,d),y_states=c(1,2,3),me_states=c(0,0,0),unem_b = 0 ,diswork =  0)
})

cat("\nRunning optimized version...\n")
system.time({
  res_new <- vfi_lc_fast(amin=0,phi=2,pension=3,s=rep(1,d),y_states=c(1,2,3),me_states=c(0,0,0),unem_b = 0 ,diswork =  0)
})

cat("\nVerifying results match...\n")
cat("Max difference in work policy:", max(abs(res_old$Cpolicy_retired - res_new$Cpolicy_retired)), "\n")
cat("Max difference in consumption:", max(abs(res_old$c_sim_all - res_new$c_sim_all)), "\n")


####### Tauchen ########



rhocoef<-0.977
varinerr<-0.0141
results = Rtauchen(10, sqrt(varinerr), rhocoef,2)
process<-Tgrid(10, sqrt(varinerr), rhocoef,2)
y_states<-exp(process)
Pi<-results

beta = 0.96
R =1.02 
amin = 0
amax = 36
Na = 201
agrid = seq(from = amin, to = amax, length=Na)
T = 80
gamma = 2 
Ret = 45
pension=0
me_states = c(0.2,0.5,0.8)
Ny = length(y_states)
Nme = length(me_states)
d = (T-Ret+1)
s=rep(1,d)

nsim=1000
a0=0
tau=0
diswork=0
unem_b=0
phi=0
gammab=1.5
b_bar=0
tau_me=0

Pi=results
Pi_me=matrix(c(
  0.8, 0.18, 0.02,
  0.4, 0.4, 0.2,
  0.20,   0.30, 0.50), nrow = 3, byrow = TRUE)

if (tau==2){
  progressive_tax<- function(y) {
    if (y <= 1) {
      tax <- 0.05 * y
    } else if (y <= 2) {
      tax <-0.2* y 
    } else {
      tax <- 0.3*y
    }
    return(tax)
  }
}

if (tau==0){
  progressive_tax<- function(y) {
    if (y <= 1) {
      tax <- 0 * y
    } else if (y <= 2) {
      tax <-0*y 
    } else {
      tax <- 0*y
    }
    return(tax)
  }
}

if (tau==1){
  progressive_tax<- function(y) {
    if (y <= 1) {
      tax <- 0.1*y
    } else if (y <= 2) {
      tax <-0.1*y 
    } else {
      tax <- 0.1*y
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
  phi*(x+1)^(1-gammab)/(1-gammab)
  
}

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
      vTemp<-0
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
          EV_next <- sum(c(1/3,1/3,1/3) * V_retired[j, , ((t + 1)-(Ret-1))])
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
          EV_next <- sum(c(1/3,1/3,1/3) * V_retired[j, , ((t + 1)-(Ret-1))])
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

set.seed(1)
for (sim in 1:n_sim) {
  a_sim <- numeric(T + 1)
  c_sim <- numeric(T)
  y_sim <- numeric(T)
  me_sim <- numeric(T)
  work_sim <- numeric(T)  # NEW: Track work decisions
  y_idx <- 2  # Start with medium income 
  me_idx <- 2 # Start with medium medical expenditures 
  
  a_sim[1] <- a0
  
  for (t in 1:(Ret-1)) {
    
    # Interpolate work decision
    idx_des <- which.min(abs(agrid - a_sim[t]))
    work_sim[t] <- Workpolicy[idx_des, y_idx, t]
    
    # Interpolate consumption policy
    f <- approxfun(agrid, Cpolicy_work[, y_idx, t], rule = 1)
    c_sim[t] <- f(a_sim[t])
    
    # Income depends on work decision
    if (work_sim[t] == 1) {
      # Working: receive labor income (taxed)
      y_sim[t] <- y_states[y_idx]
      tax <- progressive_tax(y_sim[t])
      a_sim[(t + 1)] <- round(R * a_sim[t] + (1 - tax) * y_sim[t] - c_sim[t], digits = 10)
    } else {
      # Not working: receive unemployment benefits (not taxed)
      y_sim[t] <- unem_b
      a_sim[(t + 1)] <- round(R * a_sim[t] + y_sim[t] - c_sim[t], digits = 10)
    }
    
    y_idx <- sample(1:Ny, size = 1, prob = Pi[y_idx, ])
    #   # Draw next period's income state
    #   if (t < (Ret-1)) {  # Only when t = 1, 2, ..., 43
    #     y_idx <- sample(1:Ny, size = 1, prob = Pi[y_idx, ])
    #   }
  }
  
  for (t in Ret:T) {
    
    if (t == Ret) {
      me_idx <- sample(1:Nme, size = 1, prob = c(1/3,1/3,1/3))
    }
    
    # if (t == Ret) {
    #   # Draw initial ME state based on last income state
    #   me_idx <- sample(1:Nme, size = 1, prob = Pi[y_idx, ])
    # }
    
    f <- approxfun(agrid, Cpolicy_retired[, me_idx, (t-(Ret-1))], rule = 1)
    me_sim[t] <- me_states[me_idx]
    c_sim[t] <- f(a_sim[t])
    y_sim[t] <- pension
    work_sim[t] <- 0  # Retired, so not working
    
    a_sim[(t + 1)] <- round(R * a_sim[t] + y_sim[t] - c_sim[t] - me_sim[t]*(1-tau_me), digits = 10)
    me_idx <- sample(1:Nme, size = 1, prob = Pi_me[me_idx, ])
  }
  
  a_sim_all[sim, ] <- a_sim
  c_sim_all[sim, ] <- c_sim
  y_sim_all[sim, ] <- y_sim
  me_sim_all[sim, ] <- me_sim
  work_sim_all[sim, ] <- work_sim  # NEW: Store work decisions
}



ages<-(1+19):(T+(19))
ages_asset<-(1+19):(T+(19+1))
avg_c <- colMeans(c_sim_all)
avg_y <- colMeans(y_sim_all)
avg_a <- colMeans(a_sim_all)
avg_me <- colMeans(me_sim_all)
avg_work <- colMeans(work_sim_all)
plot(ages,avg_c, type = "l", lwd = 2, col = "darkblue",
     xlab = "Age", ylab = "Average Level",
     main = "Life-Cycle Profiles (Average)", ylim = c(min(avg_c, avg_y, avg_a,avg_me), max(avg_c, avg_y, avg_a,avg_me)))
lines(ages,avg_y, lwd = 2, col = "darkgreen")
lines(ages,avg_me, lwd = 2, col = "darkorange")
lines(ages_asset,avg_a, lwd = 2, col = "darkred")
abline(v = 64, lty = 2, col = "gray50")
legend("topleft", legend = c("Labor Income", "Medical Expenditures","Asset Holdings","Consumption"),
       col = c("darkgreen", "darkorange", "darkred","darkblue"), lwd = 2, cex = 0.8,bty = "n")


