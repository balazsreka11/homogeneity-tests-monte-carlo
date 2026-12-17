setwd("C:/Users/Asus/Downloads")

library(dplyr)
library(tidyr)
library(ggplot2)
library(showtext)
library(readxl)
library(skedastic)
library(tibble)
library(lmtest)
library(sandwich)
library(car)
library(knitr)
library(writexl)

showtext_auto()

# Common theme for all plots --------------------------------------------------

custom_theme <- theme_minimal(base_size = 14) +
  theme(
    text = element_text(
      family = "serif"
    ),
    axis.title = element_text(
      size = 16
    ),
    axis.text = element_text(
      size = 14
    ),
    legend.title = element_text(
      size = 14
    ),
    legend.text = element_text(
      size = 18
    ),
    strip.text = element_text(
      size = 14
    ),
    plot.title = element_text(
      size = 16,
      hjust = 0.5
    )
  )



# Global power functions --------------------------------------------------------------

# Load the simulation results summary
simulation_results_summary <- read.csv(
  "simulation_results_summary.csv"
)

# Keep only pairs with different distributions
df_diff <- simulation_results_summary %>%
  filter(Distribution1 != Distribution2)

# Calculate power at the 5% and 1% significance levels
# The summary file already contains the rejection rates,
# so we average them across the different distribution pairs.
power_df <- df_diff %>%
  group_by(Test, SampleSize) %>%
  summarise(
    `Power (5%)` = mean(Decision5Rate, na.rm = TRUE),
    `Power (1%)` = mean(Decision1Rate, na.rm = TRUE),
    .groups = "drop"
  )

# Convert to long format
power_df <- power_df %>%
  pivot_longer(
    cols = c(`Power (5%)`, `Power (1%)`),
    names_to = "Significance Level",
    values_to = "Power"
  )


# Global power function at the 5% level

p5 <- power_df %>%
  filter(`Significance Level` == "Power (5%)") %>%
  ggplot(
    aes(
      x = SampleSize,
      y = Power,
      color = Test,
      group = Test
    )
  ) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.5) +
  labs(
    x = "Sample size (n)",
    y = "Power (5%)",
    color = "Test"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  custom_theme +
  theme(
    legend.position = "right"
  )

print(p5)

# Global power function at the 1% level 
p1 <- power_df %>%
  filter(`Significance Level` == "Power (1%)") %>%
  ggplot(
    aes(
      x = SampleSize,
      y = Power,
      color = Test,
      group = Test
    )
  ) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.5) +
  labs(
    x = "Sample size (n)",
    y = "Power (1%)",
    color = "Test"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  custom_theme +
  theme(
    legend.position = "right"
  )

print(p1)

# Power tables -----------------------------------------------------------------

sizes <- c(10, 50, 100, 250, 1000)

table_5 <- power_df %>%
  filter(`Significance Level` == "Power (5%)", SampleSize %in% sizes) %>%
  select(Test, SampleSize, Power) %>%
  mutate(Power = round(Power, 3)) %>%
  pivot_wider(names_from = SampleSize, values_from = Power)

table_1 <- power_df %>%
  filter(`Significance Level` == "Power (1%)", SampleSize %in% sizes) %>%
  select(Test, SampleSize, Power) %>%
  mutate(Power = round(Power, 3)) %>%
  pivot_wider(names_from = SampleSize, values_from = Power)

print(as.data.frame(table_5))
print(as.data.frame(table_1))

write_xlsx(
  list("5%" = table_5, "1%" = table_1),
  "power_tables.xlsx"
)

# Power functions within the same distribution types ----------------------------------------

# Select only pairs with different distributions and reshape the data
power_df2 <- simulation_results_summary %>%
  filter(Distribution1 != Distribution2) %>%
  select(
    Group1,
    Group2,
    Test,
    SampleSize,
    Decision5Rate,
    Decision1Rate
  ) %>%
  pivot_longer(
    cols = c(Decision5Rate, Decision1Rate),
    names_to = "Decision",
    values_to = "Power"
  ) %>%
  mutate(
    Alpha = ifelse(
      Decision == "Decision5Rate",
      0.05,
      0.01
    )
  )

# Keep only distribution pairs belonging to the same distribution group
power_within <- power_df2 %>%
  filter(Group1 == Group2) %>%
  transmute(
    Group = Group1,
    Test,
    SampleSize,
    Alpha,
    Power
  )

# Calculate average power by group, test, sample size and significance level
power_within <- power_within %>%
  group_by(Group, Test, SampleSize, Alpha) %>%
  summarise(
    Power = mean(Power, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Group, Test, Alpha, SampleSize)

# Define the desired order of the distribution groups
plot_power_by_group <- function(dat, alpha_value) {
  
  groups_order <- c(
    "(-infinity;+infinity) symmetric",
    "(-infinity;+infinity) asymmetric",
    "(0;+infinity)",
    "(0;1)",
    "Normal mixture"
  )
  
  dat %>%
    filter(Alpha == alpha_value) %>%
    mutate(
      Group = factor(
        Group,
        levels = groups_order
      )
    ) %>%
    ggplot(
      aes(
        x = SampleSize,
        y = Power,
        color = Test,
        group = Test
      )
    ) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.5) +
    facet_wrap(
      ~ Group,
      nrow = 2
    ) +
    coord_cartesian(
      ylim = c(0, 1)
    ) +
    labs(
      x = "Sample size (n)",
      y = expression("Power (" * 1 - beta * ")"),
      color = "Test"
    ) +
    custom_theme +
    theme(
      legend.position = "bottom"
    ) +
    guides(
      color = guide_legend(nrow = 2)
    )
}

# Create the 5% power plot
p5 <- plot_power_by_group(
  power_within,
  0.05
)

# Create the 1% power plot
p1 <- plot_power_by_group(
  power_within,
  0.01
)

# Display the plots
print(p5)
print(p1)


# Power functions between distribution groups ------------------------------------------------

# Define the order of the distribution groups
groups_order <- c(
  "(-infinity;+infinity) symmetric",
  "(-infinity;+infinity) asymmetric",
  "(0;+infinity)",
  "(0;1)",
  "Normal mixture"
)

# Create a standardized name for each pair of groups
pair_str <- function(a, b) {
  paste(sort(c(a, b)), collapse = "  vs  ")
}

# Create all possible pairs of distribution groups
all_pairs <- {
  ap <- character()
  
  for (i in seq_along(groups_order)) {
    for (j in (i + 1):length(groups_order)) {
      if (!is.na(j)) {
        ap <- c(
          ap,
          pair_str(groups_order[i], groups_order[j])
        )
      }
    }
  }
  
  ap
}

# Plot power functions between distribution groups
plot_between_groups <- function(alpha_value) {
  
  between <- power_df2 %>%
    filter(
      Alpha == alpha_value,
      Group1 != Group2
    ) %>%
    mutate(
      `Group pair` = mapply(
        pair_str,
        Group1,
        Group2
      )
    ) %>%
    group_by(
      `Group pair`,
      Test,
      SampleSize,
      Alpha
    ) %>%
    summarise(
      Power = mean(Power, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Keep only group pairs that are present in the data
  present_pairs <- all_pairs[
    all_pairs %in% unique(between$`Group pair`)
  ]
  
  if (length(present_pairs) == 0) {
    stop("No valid group pairs found.")
  }
  
  between <- between %>%
    mutate(
      `Group pair` = factor(
        `Group pair`,
        levels = present_pairs
      ),
      Test = factor(Test)
    ) %>%
    arrange(
      `Group pair`,
      Test,
      SampleSize
    )
  
  ggplot(
    between,
    aes(
      x = SampleSize,
      y = Power,
      color = Test,
      group = Test
    )
  ) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.5) +
    facet_wrap(
      ~ `Group pair`,
      nrow = 3,
      ncol = 4,
      scales = "fixed"
    ) +
    coord_cartesian(
      ylim = c(0, 1)
    ) +
    labs(
      x = "Sample size (n)",
      y = expression("Power (" * 1 - beta * ")"),
      color = "Test"
    ) +
    custom_theme +
    theme(
      legend.position = "bottom"
    ) +
    guides(
      color = guide_legend(nrow = 2)
    )
}

# Create the 5% power plot
p5 <- plot_between_groups(0.05)

# Create the 1% power plot
p1 <- plot_between_groups(0.01)

# Display the plots
print(p5)
print(p1)



# Density plots ------------------------------------------------------------

# Density function of the mean P-value for different statistical tests
plot_pmean_density <- function(dat, n, same = TRUE, adjust = 3, bw = NULL) {
  
  # Filter by sample size and H0/H1
  sub <- dat %>%
    dplyr::filter(
      SampleSize == n,
      (Distribution1 == Distribution2) == same
    ) %>%
    dplyr::filter(!is.na(MeanPValue))
  
  if (nrow(sub) < 2) {
    stop("Too few observations for density estimation with this filter.")
  }
  
  x <- sub$MeanPValue
  
  bw_use <- if (!is.null(bw)) {
    bw
  } else {
    b <- tryCatch(
      stats::bw.nrd0(x),
      error = function(e) NA_real_
    )
    
    if (!is.finite(b) || b <= 0) 0.05 else b
  }
  
  # Draw density curves by test
  ggplot(
    sub,
    aes(
      x = MeanPValue,
      color = Test
    )
  ) +
    geom_density(
      linewidth = 0.6,
      adjust = adjust,
      bw = bw_use,
      trim = TRUE
    ) +
    
    # Add reference lines for the 1% and 5% significance levels
    geom_vline(
      xintercept = c(0.01, 0.05),
      linetype = "dashed",
      color = c("red", "blue"),
      linewidth = 0.5
    ) +
    
    coord_cartesian(
      xlim = c(0, 1)
    ) +
    
    labs(
      x = "Mean P-value",
      y = "Density",
      color = "Test"
    ) +
    
    custom_theme +
    
    theme(
      legend.position = "bottom"
    ) +
    
    guides(
      color = guide_legend(nrow = 2)
    )
}


# H0: identical distributions
p_h0_mean <- plot_pmean_density(
  simulation_results_summary,
  1000,
  same = TRUE
)

# H1: different distributions
p_h1_mean <- plot_pmean_density(
  simulation_results_summary,
  100,
  same = FALSE
)

print(p_h0_mean)
print(p_h1_mean)

# Density function of the mean P-value between two distribution groups -------------------

plot_pmean_density_between_groups <- function(
    dat,
    group_a,
    group_b,
    n = 100,
    adjust = 3,
    bw = 0.02,
    xlim = c(0, 1)
) {
  
  # Check whether the specified groups exist
  groups_all <- union(
    dat$Group1,
    dat$Group2
  )
  
  if (!group_a %in% groups_all || !group_b %in% groups_all) {
    stop("The specified group(s) are not present in Group1 or Group2.")
  }
  
  # Filter by sample size, group pair and H1
  sub <- dat %>%
    dplyr::filter(
      SampleSize == n,
      !is.na(MeanPValue),
      (
        (Group1 == group_a & Group2 == group_b) |
          (Group1 == group_b & Group2 == group_a)
      ),
      Distribution1 != Distribution2
    )
  
  if (nrow(sub) == 0) {
    stop("No data found for the specified conditions.")
  }
  
  # Automatically detect all tests present in the data
  tests <- unique(sub$Test)
  
  # Draw density curves for all available tests
  ggplot(
    sub,
    aes(
      x = MeanPValue,
      color = Test
    )
  ) +
    geom_density(
      linewidth = 0.6,
      adjust = adjust,
      bw = bw,
      trim = TRUE
    ) +
    
    
    # Add reference lines for the 1% and 5% significance levels
    geom_vline(
      xintercept = c(0.01, 0.05),
      linetype = "dashed",
      color = c("#D62828", "#5FA8D3"),
      linewidth = 0.5
    ) +
    
    coord_cartesian(
      xlim = xlim
    ) +
    
    labs(
      x = "Mean P-value",
      y = "Density",
      color = "Test"
    ) +
    
    custom_theme +
    
    theme(
      legend.position = "bottom"
    ) +
    
    guides(
      color = guide_legend(
        nrow = 2
      )
    )
}


# Example: density plot for two specified distribution groups

p_between_groups <- plot_pmean_density_between_groups(
  simulation_results_summary,
  group_a = "(0;1)",
  group_b = "(0;1)",
  n = 600
)

print(p_between_groups)


# Check the available distribution groups and tests 
unique(simulation_results_summary$Group1)
unique(simulation_results_summary$Test)

# Heatmap ----------------------------------------------------------------------

# Heatmap of mean P-values by distribution pairs
plot_p_heatmap <- function(
    dat,
    n,
    test,
    column
) {
  
  if (!column %in% names(dat)) {
    stop(
      paste0(
        "Column not found in the data: ",
        column
      )
    )
  }
  
  # Filter by sample size and test
  sub <- dat %>%
    filter(
      SampleSize == n,
      Test == test,
      !is.na(.data[[column]])
    ) %>%
    select(
      Distribution1,
      Distribution2,
      value = all_of(column)
    )
  
  if (nrow(sub) == 0) {
    stop("No data found for the specified conditions.")
  }
  
  # Set a consistent order for the distributions
  lev <- sort(
    unique(
      c(
        sub$Distribution1,
        sub$Distribution2
      )
    )
  )
  
  sub <- sub %>%
    mutate(
      Distribution1 = factor(
        Distribution1,
        levels = lev
      ),
      Distribution2 = factor(
        Distribution2,
        levels = lev
      )
    )
  
  # Draw the heatmap
  ggplot(
    sub,
    aes(
      x = Distribution1,
      y = Distribution2,
      fill = value
    )
  ) +
    geom_tile(
      color = "grey80"
    ) +
    
    scale_fill_gradient(
      name = column,
      low = "white",
      high = "#D62828",
      limits = c(0, 1)
    ) +
    
    coord_fixed() +
    
    labs(
      x = "Distribution 1",
      y = "Distribution 2"
    ) +
    
    custom_theme +
    
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )
}

p_heatmap <- plot_p_heatmap(
  simulation_results_summary,
  n = 100,
  test = "Wasserstein",
  column = "MeanPValue"
)

print(p_heatmap)

unique(simulation_results_summary$Test)


# Distributions file----------------------------------------------------------------------

# distributions.xlsx
distributions <- read_excel("distributions.xlsx")

sample_sizes <- c(10, 50, 100, 150, 200, 250)

sim <- simulation_results_summary %>%
  filter(SampleSize %in% sample_sizes)

p_values <- sim %>%
  select(
    Distribution1,
    Distribution2,
    Test,
    SampleSize,
    MeanPValue
  ) %>%
  mutate(
    column_name = paste0(
      Test,
      "_p_n",
      SampleSize
    )
  ) %>%
  select(
    Distribution1,
    Distribution2,
    column_name,
    MeanPValue
  ) %>%
  pivot_wider(
    names_from = column_name,
    values_from = MeanPValue
  )

distributions_with_tests <- distributions %>%
  left_join(
    p_values,
    by = c("Distribution1", "Distribution2")
  )

cols_to_numeric <- c(
  "Skewness difference",
  "Kurtosis difference",
  "Mode difference"
)

# "none" -> 0, plus a 0/1 dummy (1 = undefined) for each column
for (col in cols_to_numeric) {
  x <- as.character(distributions_with_tests[[col]])
  dummy_name <- sub("difference", "undefined", col)
  distributions_with_tests[[dummy_name]] <- as.numeric(x %in% "none")
  x[x %in% "none"] <- "0"
  distributions_with_tests[[col]] <- as.numeric(x)
}

numeric_df <- distributions_with_tests[sapply(distributions_with_tests, is.numeric)]

# Person-Correlation Matrix ------------------------------------------------------------------

corr_matrix <- cor(
  numeric_df,
  use = "complete.obs",
  method = "pearson"
)

print(corr_matrix)


plot_corr_matrix <- function(df, n) {
  
  p_cols <- grep(
    paste0("_p_n", n, "$"),
    names(df),
    value = TRUE
  )
  
  corr_cols <- c(
    "Overlap",
    "Median difference",
    "Skewness difference",
    "Kurtosis difference",
    "Mode difference",
    p_cols
  )
  
  corr_cols <- corr_cols[corr_cols %in% names(df)]
  
  numeric_df <- df[corr_cols]
  
  corr_matrix <- cor(
    numeric_df,
    use = "complete.obs",
    method = "pearson"
  )
  
  melt_corr <- reshape2::melt(corr_matrix)
  
  ggplot(
    melt_corr,
    aes(Var1, Var2, fill = value)
  ) +
    geom_tile(color = "white") +
    scale_fill_gradient2(
      low = "#5FA8D3",
      high = "#D62828",
      mid = "white",
      midpoint = 0,
      limit = c(-1, 1),
      name = "Correlation"
    ) +
    geom_text(
      aes(label = round(value, 2)),
      size = 5
    ) +
    custom_theme +
    theme(
      axis.text.x = element_text(
        size = 16,
        angle = 45,
        vjust = 1,
        hjust = 1
      ),
      axis.text.y = element_text(
        size = 16
      ),
      legend.title = element_text(
        size = 17
      ),
      legend.text = element_text(
        size = 16
      ),
      plot.title = element_text(
        size = 20,
        hjust = 0.5
      )
    ) +
    labs(
      x = "",
      y = "",
      title = paste("Correlation Matrix - n =", n)
    )
}

plot_corr_matrix(distributions_with_tests, 100)



# Log-transformed data for the regression models ------------------------------

model_df <- distributions_with_tests

# Target variable: log of the mean p-values
# (values below 1e-10, including exact 0, are set to 1e-10 so the log is finite)
p_cols_all <- grep("_p_n[0-9]+$", names(model_df), value = TRUE)

model_df[p_cols_all] <- lapply(
  model_df[p_cols_all],
  function(p) log(pmax(p, 1e-10))
)

# Explanatory variables with extreme values: sign(x) * log(1 + |x|)
# (0 stays 0, so the "undefined" dummies still work; negative values are allowed)
log_cols <- c(
  "Median difference",
  "Skewness difference",
  "Kurtosis difference",
  "Mode difference"
)

model_df[log_cols] <- lapply(
  model_df[log_cols],
  function(x) sign(x) * log1p(abs(x))
)


# Linear regression models ------------------------------------------------------------

run_lm_models <- function(df, n) {
  
  # Select p-value columns corresponding to the given sample size
  p_cols <- grep(
    paste0("_p_n", n, "$"),
    names(df),
    value = TRUE
  )
  
  # Convert logical variables to factors
  df$`Same support` <- as.factor(df$`Same support`)
  df$`Same group` <- as.factor(df$`Same group`)
  
  # Variables used as predictors
  predictors <- paste(
    "`Overlap`",
    "`Median difference`",
    "`Same support`",
    "`Same group`",
    "`Skewness difference`",
    "`Kurtosis difference`",
    "`Mode difference`",
    "`Skewness undefined`",
    "`Mode undefined`",
    sep = " + "
  )
  
  # Fit a linear model for each test
  models <- lapply(
    p_cols,
    function(test_col) {
      
      formula <- as.formula(
        paste0(
          "`", test_col, "` ~ ",
          predictors
        )
      )
      
      lm(
        formula,
        data = df
      )
    }
  )
  
  # Name models according to the corresponding test
  names(models) <- p_cols
  
  # Print model summaries
  for (test_name in names(models)) {
    cat("\n\n========================================\n")
    cat("Test:", test_name, "\n")
    cat("========================================\n\n")
    print(summary(models[[test_name]]))
  }
  
  return(models)
}

models_n10  <- run_lm_models(model_df, 10)
models_n50  <- run_lm_models(model_df, 50)
models_n100  <- run_lm_models(model_df, 100)
models_n150 <- run_lm_models(model_df, 150)
models_n200 <- run_lm_models(model_df, 200)
models_n250 <- run_lm_models(model_df, 250)

# White test for heteroskedasticity ------------------------------------------------

white_h0_results <- list()

for (n in sample_sizes) {
  
  # Select p-value columns for the given sample size
  p_cols <- grep(
    paste0("_p_n", n, "$"),
    names(model_df),
    value = TRUE
  )
  
  # Convert logical variables to factors
  df_n <- model_df
  
  df_n$`Same support` <- as.factor(df_n$`Same support`)
  df_n$`Same group` <- as.factor(df_n$`Same group`)
  
  # Predictors
  predictors <- paste(
    "`Overlap`",
    "`Median difference`",
    "`Same support`",
    "`Same group`",
    "`Skewness difference`",
    "`Kurtosis difference`",
    "`Mode difference`",
    "`Skewness undefined`",
    "`Mode undefined`",
    sep = " + "
  )
  
  # Run White test for every test
  for (test_col in p_cols) {
    
    formula <- as.formula(
      paste0("`", test_col, "` ~ ", predictors)
    )
    
    model <- lm(
      formula,
      data = df_n
    )
    
    white_test <- white(
      model,
      interactions = FALSE
    )
    
    p_value <- white_test$p.value
    
    white_h0_results[[length(white_h0_results) + 1]] <- tibble(
      SampleSize = n,
      Test = test_col,
      White_p_value = p_value
    )
  }
}


# Combine all results
white_h0_results <- bind_rows(white_h0_results)


# Keep only cases where H0 is NOT rejected at the 5% level
white_h0_5pct <- white_h0_results %>%
  filter(White_p_value >= 0.05) %>%
  mutate(
    White_p_value = round(White_p_value, 4)
  )


# Print results
print(white_h0_5pct)

# Robust coefficient tests using HC3 standard errors -----------------------------------

robust_tests <- function(models) {
  
  results <- lapply(
    names(models),
    function(name) {
      
      model <- models[[name]]
      
      result <- tryCatch(
        {
          coeftest(
            model,
            vcov = vcovHC(
              model,
              type = "HC3"
            )
          )
        },
        error = function(e) {
          return(
            paste("Error:", e$message)
          )
        }
      )
      
      return(result)
    }
  )
  
  names(results) <- names(models)
  
  return(results)
}

robust_n10  <- robust_tests(models_n10)
robust_n50  <- robust_tests(models_n50)
robust_n100 <- robust_tests(models_n100)
robust_n150 <- robust_tests(models_n150)
robust_n200 <- robust_tests(models_n200)
robust_n250 <- robust_tests(models_n250)

# Create coefficient and robust p-value table -------------------------------

create_regression_table <- function(robust_results) {
  
  # Extract test names
  test_names <- sub(
    "_p_n[0-9]+$",
    "",
    names(robust_results)
  )
  
  # Define row labels
  variables <- c(
    "(Intercept)",
    "Overlap",
    "Median difference",
    "Same support",
    "Same group",
    "Skewness difference",
    "Kurtosis difference",
    "Mode difference",
    "Skewness undefined",
    "Mode undefined"
  )
  
  result <- data.frame(
    Variable = variables,
    stringsAsFactors = FALSE
  )
  
  # Extract coefficients and robust p-values
  for (i in seq_along(robust_results)) {
    
    robust_model <- robust_results[[i]]
    test_name <- test_names[i]
    row_names <- rownames(robust_model)
    
    get_row <- function(label) {
      
      if (label == "(Intercept)") {
        return("(Intercept)")
      }
      
      matches <- grep(
        label,
        row_names,
        fixed = TRUE,
        value = TRUE
      )
      
      if (length(matches) == 1) {
        return(matches)
      } else {
        return(NA_character_)
      }
    }
    
    coefficient_values <- sapply(
      variables,
      function(x) {
        row <- get_row(x)
        
        if (is.na(row)) {
          return(NA_real_)
        }
        
        robust_model[row, "Estimate"]
      }
    )
    
    p_values <- sapply(
      variables,
      function(x) {
        row <- get_row(x)
        
        if (is.na(row)) {
          return(NA_real_)
        }
        
        robust_model[row, "Pr(>|t|)"]
      }
    )
    
    result[[paste0(test_name, " coefficient")]] <-
      round(coefficient_values, 4)
    
    result[[paste0(test_name, " p-value")]] <-
      round(p_values, 4)
  }
  
  return(result)
}

table_n100 <- create_regression_table(robust_n100)

print(table_n100)


create_model_summary_table <- function(models) {
  
  # Extract test names
  test_names <- sub(
    "_p_n[0-9]+$",
    "",
    names(models)
  )
  
  result <- data.frame(
    Statistic = c(
      "R-squared",
      "Global F-test p-value",
      "White-test p-value"
    ),
    stringsAsFactors = FALSE
  )
  
  
  for (i in seq_along(models)) {
    
    model <- models[[i]]
    test_name <- test_names[i]
    
    # R-squared
    r2 <- summary(model)$r.squared
    
    # Global F-test p-value
    fstat <- summary(model)$fstatistic
    
    f_p_value <- pf(
      fstat[1],
      fstat[2],
      fstat[3],
      lower.tail = FALSE
    )
    
    # White test p-value
    white_p_value <- tryCatch(
      {
        skedastic::white(
          model,
          interactions = FALSE
        )$p.value
      },
      error = function(e) {
        NA_real_
      }
    )
    
    # Add values
    result[[test_name]] <- c(
      round(r2, 4),
      round(f_p_value, 4),
      round(white_p_value, 4)
    )
  }
  
  return(result)
}

summary_n100 <- create_model_summary_table(models_n100)

print(summary_n100)

# Typical-point prediction and SST / SSE / SSR decomposition -------------------

# Most frequent value of a variable
most_frequent <- function(x) {
  names(sort(table(x), decreasing = TRUE))[1]
}

# Pairs where skewness/kurtosis and mode are defined
defined_skew <- model_df$`Skewness undefined` == 0
defined_mode <- model_df$`Mode undefined` == 0

# Typical point: numeric variables at their median (differences: median of
# the defined pairs), dummy variables at their most frequent value
typical_point <- tibble(
  `Overlap` = median(model_df$`Overlap`, na.rm = TRUE),
  `Median difference` = median(model_df$`Median difference`, na.rm = TRUE),
  `Skewness difference` = median(model_df$`Skewness difference`[defined_skew], na.rm = TRUE),
  `Kurtosis difference` = median(model_df$`Kurtosis difference`[defined_skew], na.rm = TRUE),
  `Mode difference` = median(model_df$`Mode difference`[defined_mode], na.rm = TRUE),
  `Same support` = factor(
    most_frequent(model_df$`Same support`),
    levels = levels(as.factor(model_df$`Same support`))
  ),
  `Same group` = factor(
    most_frequent(model_df$`Same group`),
    levels = levels(as.factor(model_df$`Same group`))
  ),
  `Skewness undefined` = as.numeric(most_frequent(model_df$`Skewness undefined`)),
  `Mode undefined` = as.numeric(most_frequent(model_df$`Mode undefined`))
)

print(as.data.frame(typical_point))

# R-squared, SST, SSE, SSR and typical predicted p-value for every model
model_stats <- function(models, n) {
  
  bind_rows(
    lapply(
      names(models),
      function(name) {
        
        model <- models[[name]]
        
        y <- model.response(model.frame(model))
        
        sst <- sum((y - mean(y))^2)
        sse <- sum(residuals(model)^2)
        ssr <- sst - sse
        
        # Prediction is on the log scale, exp() converts it back to a p-value
        typical_log_p <- predict(model, newdata = typical_point)
        
        tibble(
          Test = sub("_p_n[0-9]+$", "", name),
          SampleSize = n,
          R2 = summary(model)$r.squared,
          SST = sst,
          SSE = sse,
          SSR = ssr,
          Typical_p = exp(typical_log_p)
        )
      }
    )
  )
}

stats_df <- bind_rows(
  model_stats(models_n10, 10),
  model_stats(models_n50, 50),
  model_stats(models_n100, 100),
  model_stats(models_n150, 150),
  model_stats(models_n200, 200),
  model_stats(models_n250, 250)
) %>%
  mutate(across(c(R2, SST, SSE, SSR, Typical_p), ~ signif(.x, 4)))

# Wide tables: rows = tests, columns = sample sizes
make_wide <- function(stat) {
  stats_df %>%
    select(Test, SampleSize, all_of(stat)) %>%
    pivot_wider(names_from = SampleSize, values_from = all_of(stat))
}

r2_table      <- make_wide("R2")
typical_table <- make_wide("Typical_p")
sst_table     <- make_wide("SST")
sse_table     <- make_wide("SSE")
ssr_table     <- make_wide("SSR")

print(as.data.frame(r2_table))
print(as.data.frame(typical_table))
print(as.data.frame(sst_table))
print(as.data.frame(sse_table))
print(as.data.frame(ssr_table))

write_xlsx(
  list(
    "R2" = r2_table,
    "Typical p" = typical_table,
    "SST" = sst_table,
    "SSE" = sse_table,
    "SSR" = ssr_table,
    "All" = stats_df
  ),
  "model_stats.xlsx"
)


# SHINYAPP

library(shiny)

all_tests <- sort(unique(simulation_results_summary$Test))
test_colors <- setNames(scales::hue_pal()(length(all_tests)), all_tests)

all_sizes <- sort(unique(simulation_results_summary$SampleSize))

heatmap_columns <- intersect(
  c("MeanPValue", "MinPValue", "MaxPValue", "Decision5Rate", "Decision1Rate"),
  names(simulation_results_summary)
)


# Regression models and HC3 coefficient tests from above, indexed by sample size
models_by_n <- list(
  "10" = models_n10, "50" = models_n50, "100" = models_n100,
  "150" = models_n150, "200" = models_n200, "250" = models_n250
)
robust_by_n <- list(
  "10" = robust_n10, "50" = robust_n50, "100" = robust_n100,
  "150" = robust_n150, "200" = robust_n200, "250" = robust_n250
)

# Keep the first column (Variable / Statistic) and the columns of the selected tests
keep_test_columns <- function(tab, tests) {
  test_of_col <- sub(" (coefficient|p-value)$", "", names(tab))
  tab[, names(tab) %in% c("Variable", "Statistic") | test_of_col %in% tests, drop = FALSE]
}

# Rejection rates for identical distribution pairs (H0), computed the same way
# as power_df above (which contains only the different pairs, H1)
power_df_h0 <- simulation_results_summary %>%
  filter(Distribution1 == Distribution2) %>%
  group_by(Test, SampleSize) %>%
  summarise(
    `Power (5%)` = mean(Decision5Rate, na.rm = TRUE),
    `Power (1%)` = mean(Decision1Rate, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(`Power (5%)`, `Power (1%)`),
    names_to = "Significance Level",
    values_to = "Power"
  )

# Global power function (same plot as p5 / p1 above, wrapped in a function)
plot_global_power <- function(dat, level, hypothesis = "H1") {
  p <- dat %>%
    filter(`Significance Level` == level) %>%
    ggplot(
      aes(
        x = SampleSize,
        y = Power,
        color = Test,
        group = Test
      )
    ) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 1.5) +
    labs(
      x = "Sample size (n)",
      y = level,
      color = "Test"
    ) +
    custom_theme +
    theme(
      legend.position = "right"
    )
  
  # Under H0 the curve is the empirical size: dashed line at the nominal level,
  # and the y-axis is zoomed in, otherwise the curves lie flat near zero
  if (hypothesis == "H0") {
    alpha <- ifelse(level == "Power (5%)", 0.05, 0.01)
    y_max <- max(3 * alpha, max(p$data$Power, na.rm = TRUE)) * 1.05
    p +
      geom_hline(yintercept = alpha, linetype = "dashed", color = "grey40") +
      coord_cartesian(ylim = c(0, y_max)) +
      labs(y = sub("Power", "Rejection rate under H0", level, fixed = TRUE))
  } else {
    p + coord_cartesian(ylim = c(0, 1))
  }
}

# Keep only the selected tests in an existing ggplot object
keep_tests <- function(p, tests) {
  p$data <- p$data[p$data$Test %in% tests, , drop = FALSE]
  p
}

# Show error messages of the plotting functions (e.g. "No data found") in the app
safe_plot <- function(expr) {
  tryCatch(
    expr,
    error = function(e) validate(need(FALSE, conditionMessage(e)))
  )
}

ui <- navbarPage(
  title = "Homogeneity tests - Monte Carlo results",
  id = "tab",
  
  header = fluidRow(
    column(
      12,
      wellPanel(
        fluidRow(
          column(
            9,
            checkboxGroupInput(
              "tests", "Tests",
              choices = all_tests,
              selected = all_tests,
              inline = TRUE
            )
          ),
          column(
            3,
            # ÚJ (regressziók): no plot to download on the Regression tab
            conditionalPanel(
              "input.tab != 'regression'",
              downloadButton("download_plot", "Download plot (PNG)")
            )
          )
        )
      )
    )
  ),
  
  tabPanel(
    "Global power",
    value = "global",
    fluidRow(
      column(4, radioButtons("global_level", "Significance level",
                             choices = c("Power (5%)", "Power (1%)"), inline = TRUE)),
      # ÚJ (H0/H1 választás)
      column(8, radioButtons("global_hyp", "Hypothesis",
                             choices = c("H1: different distributions" = "H1",
                                         "H0: identical distributions" = "H0"),
                             inline = TRUE))
    ),
    plotOutput("plot_global", height = "600px")
  ),
  
  tabPanel(
    "Power within groups",
    value = "within",
    radioButtons("within_alpha", "Significance level",
                 choices = c("5%" = 0.05, "1%" = 0.01), inline = TRUE),
    plotOutput("plot_within", height = "750px")
  ),
  
  tabPanel(
    "Power between groups",
    value = "between",
    radioButtons("between_alpha", "Significance level",
                 choices = c("5%" = 0.05, "1%" = 0.01), inline = TRUE),
    plotOutput("plot_between", height = "900px")
  ),
  
  tabPanel(
    "P-value density",
    value = "density",
    fluidRow(
      column(4, selectInput("dens_n", "Sample size (n)",
                            choices = all_sizes, selected = 100)),
      column(4, radioButtons("dens_same", "Hypothesis",
                             choices = c("H1: different distributions" = "FALSE",
                                         "H0: identical distributions" = "TRUE"))),
      column(4, sliderInput("dens_adjust", "Smoothing (adjust)",
                            min = 0.5, max = 5, value = 3, step = 0.5))
    ),
    plotOutput("plot_density", height = "600px")
  ),
  
  tabPanel(
    "Density between groups",
    value = "density_groups",
    fluidRow(
      column(3, selectInput("grp_a", "Group A",
                            choices = groups_order, selected = "(0;1)")),
      column(3, selectInput("grp_b", "Group B",
                            choices = groups_order, selected = "(0;1)")),
      column(3, selectInput("grp_n", "Sample size (n)",
                            choices = all_sizes, selected = 100)),
      column(3, sliderInput("grp_bw", "Bandwidth (bw)",
                            min = 0.005, max = 0.1, value = 0.02, step = 0.005))
    ),
    plotOutput("plot_density_groups", height = "600px")
  ),
  
  tabPanel(
    "Heatmap",
    value = "heatmap",
    fluidRow(
      column(4, selectInput("heat_test", "Test",
                            choices = all_tests, selected = all_tests[1])),
      column(4, selectInput("heat_n", "Sample size (n)",
                            choices = all_sizes, selected = 100)),
      column(4, selectInput("heat_column", "Value",
                            choices = heatmap_columns, selected = "MeanPValue"))
    ),
    plotOutput("plot_heatmap", height = "850px")
  ),
  
  tabPanel(
    "Correlation matrix",
    value = "corr",
    selectInput("corr_n", "Sample size (n)",
                choices = sample_sizes, selected = 100),
    plotOutput("plot_corr", height = "850px")
  ),
  
  tabPanel(
    "Regression",
    value = "regression",
    fluidRow(
      column(4, selectInput("reg_n", "Sample size (n)",
                            choices = names(models_by_n), selected = "100")),
      column(4, selectInput("reg_test", "Detailed output for test",
                            choices = all_tests))
    ),
    h4("Coefficients and HC3 robust p-values"),
    div(style = "overflow-x: auto;", tableOutput("reg_coef")),
    h4("Model fit: R-squared, global F-test, White test"),
    div(style = "overflow-x: auto;", tableOutput("reg_fit")),
    h4("Detailed output of the selected test"),
    verbatimTextOutput("reg_detail")
  )
)

server <- function(input, output, session) {
  
  plot_global_r <- reactive({
    validate(need(length(input$tests) > 0, "Select at least one test."))
    # ÚJ (H0/H1 választás): H0 -> identical pairs, H1 -> different pairs
    global_data <- if (input$global_hyp == "H0") power_df_h0 else power_df
    plot_global_power(
      global_data %>% filter(Test %in% input$tests),
      input$global_level,
      hypothesis = input$global_hyp
    ) +
      scale_color_manual(values = test_colors)
  })
  
  plot_within_r <- reactive({
    validate(need(length(input$tests) > 0, "Select at least one test."))
    plot_power_by_group(
      power_within %>% filter(Test %in% input$tests),
      as.numeric(input$within_alpha)
    ) +
      scale_color_manual(values = test_colors)
  })
  
  plot_between_r <- reactive({
    validate(need(length(input$tests) > 0, "Select at least one test."))
    keep_tests(
      plot_between_groups(as.numeric(input$between_alpha)),
      input$tests
    ) +
      scale_color_manual(values = test_colors)
  })
  
  plot_density_r <- reactive({
    validate(need(length(input$tests) > 0, "Select at least one test."))
    safe_plot(
      plot_pmean_density(
        simulation_results_summary %>% filter(Test %in% input$tests),
        as.numeric(input$dens_n),
        same = as.logical(input$dens_same),
        adjust = input$dens_adjust
      )
    ) +
      scale_color_manual(values = test_colors)
  })
  
  plot_density_groups_r <- reactive({
    validate(need(length(input$tests) > 0, "Select at least one test."))
    safe_plot(
      plot_pmean_density_between_groups(
        simulation_results_summary %>% filter(Test %in% input$tests),
        group_a = input$grp_a,
        group_b = input$grp_b,
        n = as.numeric(input$grp_n),
        bw = input$grp_bw
      )
    ) +
      scale_color_manual(values = test_colors)
  })
  
  plot_heatmap_r <- reactive({
    safe_plot(
      plot_p_heatmap(
        simulation_results_summary,
        n = as.numeric(input$heat_n),
        test = input$heat_test,
        column = input$heat_column
      )
    )
  })
  
  plot_corr_r <- reactive({
    safe_plot(
      plot_corr_matrix(
        distributions_with_tests,
        as.numeric(input$corr_n)
      )
    )
  })
  
  output$plot_global         <- renderPlot(plot_global_r())
  output$plot_within         <- renderPlot(plot_within_r())
  output$plot_between        <- renderPlot(plot_between_r())
  output$plot_density        <- renderPlot(plot_density_r())
  output$plot_density_groups <- renderPlot(plot_density_groups_r())
  output$plot_heatmap        <- renderPlot(plot_heatmap_r())
  output$plot_corr           <- renderPlot(plot_corr_r())
  
  output$reg_coef <- renderTable({
    validate(need(length(input$tests) > 0, "Select at least one test."))
    keep_test_columns(
      create_regression_table(robust_by_n[[input$reg_n]]),
      input$tests
    )
  }, digits = 4, na = "")
  
  output$reg_fit <- renderTable({
    validate(need(length(input$tests) > 0, "Select at least one test."))
    keep_test_columns(
      create_model_summary_table(models_by_n[[input$reg_n]]),
      input$tests
    )
  }, digits = 4, na = "")
  
  output$reg_detail <- renderPrint({
    name  <- paste0(input$reg_test, "_p_n", input$reg_n)
    model <- models_by_n[[input$reg_n]][[name]]
    validate(need(!is.null(model), "No model for this test and sample size."))
    print(summary(model))
    cat("\nHC3 robust coefficient tests:\n")
    print(robust_by_n[[input$reg_n]][[name]])
  })

  # Plot shown on the active tab, and its size for the PNG export (inches)
  current_plot <- reactive({
    switch(
      input$tab,
      global         = plot_global_r(),
      within         = plot_within_r(),
      between        = plot_between_r(),
      density        = plot_density_r(),
      density_groups = plot_density_groups_r(),
      heatmap        = plot_heatmap_r(),
      corr           = plot_corr_r()
    )
  })
  
  output$download_plot <- downloadHandler(
    filename = function() {
      paste0("plot_", input$tab, ".png")
    },
    content = function(file) {
      size <- switch(
        input$tab,
        between = c(14, 10),
        heatmap = c(12, 11),
        corr    = c(12, 11),
        c(11, 7)
      )
      # showtext needs the export resolution, otherwise the text is too small
      showtext_opts(dpi = 300)
      on.exit(showtext_opts(dpi = 96), add = TRUE)
      ggsave(
        file,
        plot = current_plot(),
        width = size[1],
        height = size[2],
        dpi = 300,
        bg = "white"
      )
    }
  )
}

runApp(shinyApp(ui = ui, server = server))
