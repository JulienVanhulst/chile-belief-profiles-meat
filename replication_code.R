# =============================================================================
# Title:        Replication code for "Beyond symbolic commitment? Environmental
#               belief profiles and the limits of sustainable consumption in Chile"
# Authors:      Julien Vanhulst & Alejandro Marambio Tapia
# Journal:      Ecological Economics (manuscript ECOLEC-D-26-00972)
# Version:      1.0.1 (30.11.2026)
# Contact:      [Corresponding author: Alejandro Marambio-Tapia: alejandro.marambio@uchile.cl]
#
# Description:  Latent class analysis (LCA) of environmental belief profiles and
#               multinomial logistic regression of a four-level meat commitment
#               gradient on latent class. The script reproduces the numerical
#               results of Tables 2, A1-A4, B1-B3, C1, D1 and E1, and Figures 1 and 2.
#
# Data:         Survey of 2,000 adults in Gran Santiago and Maule (CATI,
#               September-October 2021). The data are not publicly available
#               because of ethical restrictions on respondent confidentiality.
#
# Requirements: R 4.4.3. Packages: tidyverse, haven, here, poLCA (1.6.0.2),
#               nnet (7.3-20), broom, marginaleffects (0.32.0), scales;
#               car (used through car::Anova).
#
# Contents:     0 Setup | 1 Data | 2 SES index | 3 LCA input
#               4 LCA estimation (Table A1)
#               5 Class ordering and classification quality (Tables A2-A3)
#               6 Covariates of class membership (Table A4)
#               7 Assignment to classes | 8 Commitment gradient (Appendix C)
#               9 Regressions (Tables 2, B1, B2, B3) | 10 Figures
#               11 Descriptive statistics by latent class (Table D1)
#               12 Robustness (Table E1) | 13 Session info
# =============================================================================


# 0. Setup ---------------------------------------------------------------------
library(tidyverse)
library(haven)
library(here)
library(poLCA)
library(nnet)
library(broom)
library(marginaleffects)
library(scales)


# 1. Data ----------------------------------------------------------------------
datos <- read_sav(here("datos", "BBDD Consolidada Maule UCM Codificada 20220307.sav"))
stopifnot(nrow(datos) == 2000)


# 2. Socioeconomic status (SES) index ------------------------------------------
# Occupational prestige scores by occupational category (variables M9A, M9B)
prestige <- c(`1` = 25, `2` = 35, `3` = 37, `4` = 42, `5` = 40,
              `6` = 47, `7` = 58, `8` = 72, `9` = 78, `10` = 40)
prestige_score <- function(x) unname(prestige[as.character(as.numeric(x))])

datos <- datos %>%
  mutate(
    occupation  = pmax(prestige_score(M9A), prestige_score(M9B), na.rm = TRUE),
    education   = pmax(M61, M62, na.rm = TRUE),
    possessions = (as.numeric(scale(M13_1)) + as.numeric(scale(M13_2)) +
                     as.numeric(scale(M13_3)) + as.numeric(scale(M13_5)) +
                     as.numeric(scale(M13_6))) / 5,
    expenses    = (as.numeric(scale(M16_1)) + as.numeric(scale(M16_2)) +
                     as.numeric(scale(M16_3)) + as.numeric(scale(M16_4))) / 4,
    # Weights: education 40%, occupation 35%, possessions 20%, expenses 5%
    ses_index   = as.numeric(scale(education)) * 0.40 +
      as.numeric(scale(occupation)) * 0.35 +
      possessions * 0.20 + expenses * 0.05,
    # Strata at the 25th, 60th, 85th and 95th percentiles
    ses_f = cut(ses_index,
                breaks = quantile(ses_index, probs = c(0, .25, .60, .85, .95, 1), na.rm = TRUE),
                labels = c("Low", "Lower-middle", "Middle", "Upper-middle", "Upper"),
                include.lowest = TRUE, right = FALSE)
  )
table(datos$ses_f, useNA = "ifany")


# 3. LCA input: nine dichotomized belief items and covariates ------------------
items <- c("P7_2", "P7_4", "P7_5", "P4_2", "P4_4", "P7_1", "P7_3", "P4_1", "P4_3")
sapply(datos[items], function(x) range(as.numeric(x), na.rm = TRUE))   # check: codes within 1-4

# 1 = disagreement (responses 1-2), 2 = agreement (responses 3-4)
lca_data <- datos %>%
  dplyr::select(all_of(items)) %>%
  mutate(across(everything(), ~ ifelse(is.na(.), NA, ifelse(. >= 3, 2, 1))))

lca_data <- lca_data %>%
  mutate(
    sex = factor(datos$M2),
    age_f = case_when(
      datos$M5 >= 18 & datos$M5 <= 24 ~ 1,
      datos$M5 >= 25 & datos$M5 <= 34 ~ 2,
      datos$M5 >= 35 & datos$M5 <= 44 ~ 3,
      datos$M5 >= 45 & datos$M5 <= 54 ~ 4,
      datos$M5 >= 55 & datos$M5 <= 64 ~ 5,
      datos$M5 >= 65                  ~ 6,
      TRUE ~ NA_real_),
    age_f = factor(age_f, levels = 1:6,
                   labels = c("18-24", "25-34", "35-44", "45-54", "55-64", "65 or older")),
    ses_f = datos$ses_f,
    political = case_when(
      datos$M11 >= 1 & datos$M11 <= 4  ~ "Left",
      datos$M11 >= 5 & datos$M11 <= 6  ~ "Centre",
      datos$M11 >= 7 & datos$M11 <= 10 ~ "Right",
      datos$M11 == 11                  ~ "No position",
      TRUE ~ NA_character_),
    political = factor(political, levels = c("Left", "Centre", "Right", "No position")),
    residence = factor(datos$M12, levels = 1:3, labels = c("Urban", "Rural", "Mixed"))
  )
datos$age_f <- lca_data$age_f

formula_lca <- cbind(P7_2, P7_4, P7_5, P4_2, P4_4, P7_1, P7_3, P4_1, P4_3) ~
  sex + age_f + ses_f + political + residence
covariates <- c("sex", "age_f", "ses_f", "political", "residence")


# 4. LCA with covariates, 2 to 4 classes (Table A1) ----------------------------
set.seed(123)
models <- vector("list", 3)
for (k in 2:4) {
  cat("Fitting model with", k, "classes...\n")
  models[[k - 1]] <- poLCA(formula_lca, lca_data, nclass = k,
                           maxiter = 1000, nrep = 20, verbose = FALSE)
}


# Relative entropy: 1 + sum(p ln p) / (N ln K)
rel_entropy <- function(m) {
  p <- m$posterior
  1 + sum(ifelse(p > 0, p * log(p), 0)) / (nrow(p) * log(ncol(p)))
}

table_A1 <- data.frame(
  Classes     = 2:4,
  logLik      = sapply(models, function(m) m$llik),
  Parameters  = sapply(models, function(m) m$npar),
  AIC         = sapply(models, function(m) m$aic),
  BIC         = sapply(models, function(m) m$bic),
  RelEntropy  = round(sapply(models, rel_entropy), 3)
)
print(table_A1, digits = 7)
stopifnot(abs(models[[2]]$llik - (-8547.04)) < 0.01)      # 3-class log-likelihood

# Local maxima: number of random starts (out of 20) that reached the best solution
sapply(models, function(m) sum(abs(m$attempts - m$llik) < 0.01))   # 3 classes: 18
table(round(models[[2]]$attempts, 1))


# 5. Three-class solution: class ordering and classification quality ----------
# Classes are numbered in ascending order of agreement with P4_2
# ("technology will solve environmental problems")
m3  <- models[[2]]
ord <- order(m3$probs[["P4_2"]][, 2])
m3$P         <- m3$P[ord]
m3$probs     <- lapply(m3$probs, function(m) m[ord, , drop = FALSE])
m3$posterior <- m3$posterior[, ord]
m3$predclass <- match(m3$predclass, ord)
stopifnot(all(diff(m3$probs[["P4_2"]][, 2]) > 0))
round(m3$P, 3)                                   # estimated class shares: 0.580, 0.139, 0.282

# Table A2: probabilities of agreement by class (items in the order of Table 1)
items_t1 <- c("P4_1", "P4_3", "P7_3", "P4_4", "P7_5", "P7_2", "P7_4", "P4_2", "P7_1")
table_A2 <- t(sapply(m3$probs, function(m) m[, 2]))[items_t1, ]
colnames(table_A2) <- paste("Class", 1:3)
round(table_A2, 2)

# Table A3: classification quality (modal assignment)
modal <- apply(m3$posterior, 1, which.max)
table_A3 <- data.frame(
  Class        = paste("Class", 1:3),
  EstShare     = round(100 * m3$P, 1),
  ModalN       = as.vector(table(modal)),
  ModalShare   = round(100 * as.vector(prop.table(table(modal))), 1),
  AvePP        = round(sapply(1:3, function(k) mean(m3$posterior[modal == k, k])), 3)
)
table_A3
round(mean(apply(m3$posterior, 1, max)), 3)      # mean maximum posterior probability: 0.853
round(rel_entropy(m3), 3)                        # relative entropy: 0.656


# 6. Covariates of class membership (Table A4; reference = Class 1) -----------
# poLCA uses the first class as the reference category for the covariates:
# refit with start values ordered so that substantive Class 1 comes first.
start   <- poLCA.reorder(models[[2]]$probs.start, ord)   # substantive Class 1 first = reference
m3_ref1 <- poLCA(formula_lca, lca_data, nclass = 3, probs.start = start,
                 maxiter = 1000, verbose = FALSE)
stopifnot(abs(m3_ref1$llik - models[[2]]$llik) < 0.01)
stopifnot(all(abs(m3_ref1$P - c(0.580, 0.139, 0.282)) < 0.002))   # Class 1, 2, 3

b  <- m3_ref1$coeff
se <- m3_ref1$coeff.se
colnames(b) <- colnames(se) <- c("Class 2 vs Class 1", "Class 3 vs Class 1")
table_A4 <- data.frame(
  Variable   = rep(rownames(b), 2),
  Comparison = rep(colnames(b), each = nrow(b)),
  OR = round(exp(as.vector(b)), 3),
  LL = round(exp(as.vector(b) - 1.96 * as.vector(se)), 3),
  UL = round(exp(as.vector(b) + 1.96 * as.vector(se)), 3),
  p  = round(2 * (1 - pnorm(abs(as.vector(b / se)))), 3)
)
table_A4

stopifnot(table_A4$OR[table_A4$Variable == "age_f65 or older" &
                        table_A4$Comparison == "Class 3 vs Class 1"] > 1)


# 7. Assignment of respondents to classes (modal assignment) ------------------
valid <- which(complete.cases(lca_data[, c(items, covariates)]))
stopifnot(length(valid) == nrow(m3$posterior), length(valid) == 2000)

datos$class_num <- NA_integer_
datos$class_num[valid] <- modal
datos$class_f <- factor(datos$class_num, levels = 1:3, labels = paste("Class", 1:3))
table(datos$class_f, useNA = "ifany")            # 1,228 / 229 / 543


# 8. Meat commitment gradient (Appendix C) -------------------------------------
# A6A: 1 = would continue consuming meat, 2 = would consume less, 3 = would stop
# A6B1_1: would pay double the price (1 = yes, 2 = no); asked only if A6A = 1 or 2
gradient_labels <- c("1. Resistance", "2. Private adaptation",
                     "3. WTP commitment", "4. Radical abandonment")
datos <- datos %>%
  mutate(
    gradient = case_when(
      as.numeric(A6A) == 3                                        ~ 4,
      as.numeric(A6A) %in% c(1, 2) & as.numeric(A6B1_1) == 1      ~ 3,
      as.numeric(A6A) == 2                                        ~ 2,
      as.numeric(A6A) == 1                                        ~ 1,
      TRUE ~ NA_real_),
    gradient = factor(gradient, levels = 1:4, labels = gradient_labels)
  )
table(datos$A6A, datos$A6B1_1, useNA = "ifany")
table(datos$gradient, useNA = "ifany")           # 101 / 555 / 700 / 548 / NA 96
stopifnot(identical(as.integer(table(datos$gradient)), c(101L, 555L, 700L, 548L)))


# 9. Regression models ---------------------------------------------------------
dat_m <- datos %>%
  filter(!is.na(gradient), !is.na(class_f), !is.na(age_f), !is.na(ses_f)) %>%
  mutate(gradient = relevel(gradient, ref = "2. Private adaptation"),
         class_f  = relevel(class_f,  ref = "Class 1"),
         ses_f    = relevel(ses_f,    ref = "Low"))
stopifnot(nrow(dat_m) == 1904)

# Main model: gradient ~ latent class + age group + SES (Table 2, Table B1)
m_A <- multinom(gradient ~ class_f + age_f + ses_f, data = dat_m, trace = FALSE)
m_0 <- multinom(gradient ~ age_f + ses_f,           data = dat_m, trace = FALSE)

table_B1 <- tidy(m_A, exponentiate = TRUE, conf.int = TRUE)
print(table_B1, n = Inf)
table_2 <- table_B1 %>% filter(grepl("class_f", term))
print(table_2)
car::Anova(m_A, type = "III")                    # LR tests: class chi2(6) = 26.43

# Average adjusted predicted probabilities (Figure 2)
adj_pred <- avg_predictions(m_A, variables = "class_f")
adj_pred

# Bivariate association and crude odds ratios (Table B3)
tab_gc <- table(dat_m$class_f, dat_m$gradient)
tab_gc
round(100 * prop.table(tab_gc, 1), 1)
chisq.test(tab_gc)                               # chi2(6) = 50.31
min(chisq.test(tab_gc)$expected)                 # 11.78

m_crude <- multinom(gradient ~ class_f, data = dat_m, trace = FALSE)
table_B3 <- tidy(m_crude, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(grepl("class_f", term))
print(table_B3)

# Sensitivity: reverse specification, latent class as outcome (Table B2)
m_rev <- multinom(class_f ~ gradient + age_f + ses_f, data = dat_m, trace = FALSE)
table_B2 <- tidy(m_rev, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(grepl("gradient", term))
print(table_B2)


# 10. Figures ------------------------------------------------------------------
class_names <- c("Reformist Eco-Modernism", "Ambivalent Skepticism",
                 "Techno-Optimistic Modernization")

# Figure 1: conditional probabilities of agreement by class
labels_items <- c(
  "P4_1" = "P4_1 The environmental crisis is an urgent problem (Diagnosis)",
  "P4_3" = "P4_3 Human activities are the main cause of climate change (Diagnosis)",
  "P7_3" = "P7_3 Lifestyles of higher social classes are more responsible (Diagnosis)",
  "P4_4" = "P4_4 Progress means living like in developed countries (Dev. model)",
  "P7_5" = "P7_5 Environmental issues are concerns for rich countries (Dev. model)",
  "P7_2" = "P7_2 Social issues are more important than environmental ones (Dev. model)",
  "P7_4" = "P7_4 Economic growth is possible without damaging the environment (Dev. model)",
  "P4_2" = "P4_2 Problems can be solved with technology, no need to change habits (Action)",
  "P7_1" = "P7_1 Problems can be solved by changing our habits (Action)"
)
class_labels <- paste0("Class ", 1:3, ": ", class_names, " (", round(m3$P * 100, 0), "%)")

fig1_data <- do.call(rbind, lapply(items_t1, function(v) {
  do.call(rbind, lapply(1:3, function(j) {
    data.frame(item = v, state = j, category = c(0, 1),
               value = c(m3$probs[[v]][j, 1], m3$probs[[v]][j, 2]))
  }))
})) %>%
  mutate(class    = factor(class_labels[state], levels = class_labels),
         category = factor(ifelse(category == 0, "Disagreement", "Agreement"),
                           levels = c("Disagreement", "Agreement")),
         item_lab = factor(item, levels = rev(items_t1),
                           labels = unname(rev(labels_items[items_t1]))))

fig1 <- ggplot(fig1_data, aes(y = item_lab, x = value, fill = category)) +
  geom_hline(yintercept = c(2.5, 6.5), linewidth = 0.3, colour = "grey60") +
  geom_bar(stat = "identity", position = "stack", width = 0.6) +
  facet_grid(. ~ class, labeller = label_wrap_gen(width = 27)) +
  scale_fill_manual(values = c("Disagreement" = "#A8D8E8", "Agreement" = "#000000")) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", ".5", "1"),
                     expand = expansion(mult = c(0, 0.04))) +
  scale_y_discrete(labels = scales::label_wrap(46)) +
  labs(x = "Probability", y = NULL, fill = "Response") +
  theme_minimal(base_size = 10) +
  theme(axis.text.y = element_text(size = 7.5, lineheight = 0.95),
        axis.text.x = element_text(size = 8),
        axis.title.x = element_text(size = 9),
        strip.text = element_text(size = 7.5, face = "bold", lineheight = 0.95),
        legend.position = "top",
        legend.title = element_text(size = 9), legend.text = element_text(size = 9),
        legend.key.size = unit(0.45, "cm"),
        panel.grid.major = element_blank(),
        panel.spacing = unit(0.5, "lines"),
        plot.margin = margin(6, 10, 6, 6))
fig1

ggsave("Figure1_LCA_probabilities.png",  fig1, width = 180, height = 105, units = "mm", dpi = 300)
ggsave("Figure1_LCA_probabilities.pdf",  fig1, width = 180, height = 105, units = "mm", device = cairo_pdf)
ggsave("Figure1_LCA_probabilities.tiff", fig1, width = 180, height = 105, units = "mm", dpi = 600, compression = "lzw")

# Figure 2: adjusted probabilities of each commitment level, by latent class
pred_fig <- as.data.frame(adj_pred) %>%
  mutate(group = factor(group, levels = gradient_labels),
         class = factor(class_f, levels = paste("Class", 1:3),
                        labels = paste0("Class ", 1:3, ": ", class_names)))

palette_ok <- c("#E69F00", "#56B4E9", "#009E73")   # Okabe-Ito (colour-blind safe)

fig2 <- ggplot(pred_fig, aes(x = group, y = estimate, fill = class)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72,
           colour = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                position = position_dodge(width = 0.8), width = 0.18, linewidth = 0.35) +
  geom_text(aes(y = conf.high, label = scales::percent(estimate, accuracy = 1)),
            position = position_dodge(width = 0.8), vjust = -0.6, size = 2.7) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, 0.5), breaks = seq(0, 0.5, 0.1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_x_discrete(labels = scales::label_wrap(16)) +
  scale_fill_manual(values = palette_ok) +
  labs(x = NULL, y = "Adjusted probability", fill = NULL) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top", legend.justification = "left",
        legend.text = element_text(size = 8.5), legend.key.size = unit(0.4, "cm"),
        axis.text.x = element_text(size = 8.5, colour = "black"),
        axis.text.y = element_text(size = 8.5, colour = "black"),
        axis.title.y = element_text(size = 9),
        axis.line = element_line(linewidth = 0.4), axis.ticks = element_line(linewidth = 0.4),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25),
        plot.margin = margin(6, 10, 6, 6)) +
  guides(fill = guide_legend(nrow = 1))
fig2

ggsave("Figure2_adjusted_probabilities.png",  fig2, width = 180, height = 105, units = "mm", dpi = 300)
ggsave("Figure2_adjusted_probabilities.pdf",  fig2, width = 180, height = 105, units = "mm", device = cairo_pdf)
ggsave("Figure2_adjusted_probabilities.tiff", fig2, width = 180, height = 105, units = "mm", dpi = 600, compression = "lzw")


# 11. Descriptive statistics by latent class (Table D1) ------------------------
stopifnot(sum(datos$M2 == 2) == 1317)       # 2 = Woman

desc <- data.frame(
  Region    = factor(datos$M1, levels = 1:2, labels = c("Maule", "Gran Santiago")),
  Sex       = factor(datos$M2, levels = 1:2, labels = c("Man", "Woman")),
  Age       = datos$age_f,
  SES       = datos$ses_f,
  Political = lca_data$political,
  Residence = lca_data$residence,
  Class     = datos$class_f
)

rhu <- function(x, d = 1) floor(x * 10^d + 0.5 + 1e-9) / 10^d

describe_var <- function(x, cls) {
  t_all <- table(x)
  t_cls <- table(x, cls)
  out <- data.frame(Level = names(t_all),
                    Total = sprintf("%d (%.1f%%)", t_all, rhu(100 * prop.table(t_all))))
  for (k in colnames(t_cls))
    out[[k]] <- sprintf("%d (%.1f%%)", t_cls[, k], rhu(100 * t_cls[, k] / sum(t_cls[, k])))
  out
}

table_D1 <- do.call(rbind, lapply(setdiff(names(desc), "Class"), function(v) {
  cbind(Variable = v, describe_var(desc[[v]], desc$Class))
}))
table_D1
write.csv(table_D1, "Table_D1_descriptives.csv", row.names = FALSE)
table(desc$Class)                           # 1,228 / 229 / 543


# 12. Robustness: within-Maule post-stratification weights, region, sex (Table E1) ---
universe <- c(350396, 276509, 160141)                  # Maule strata, Census 2017
n_str    <- as.vector(table(as.numeric(datos$Estrato)))   # 697, 418, 136
w_str    <- (universe / sum(universe)) / (n_str / sum(n_str))
round(w_str, 3)                                        # 0.799, 1.051, 1.872

stopifnot(all(abs(round(w_str, 3) - c(0.799, 1.051, 1.872)) < 0.001))

dat_m$w_in <- ifelse(as.numeric(dat_m$M1) == 1, w_str[as.numeric(dat_m$Estrato)], 1)
dat_m$w_in <- dat_m$w_in / mean(dat_m$w_in)
dat_m$region <- factor(as.numeric(dat_m$M1), levels = 1:2,
                       labels = c("Maule", "Gran Santiago"))

m_w   <- multinom(gradient ~ class_f + age_f + ses_f, data = dat_m, weights = w_in, trace = FALSE)
m_reg <- multinom(gradient ~ class_f + age_f + ses_f + region, data = dat_m, trace = FALSE)
m_sex <- multinom(gradient ~ class_f + age_f + ses_f + factor(M2),
                  data = dat_m, trace = FALSE)

robust <- bind_rows(
  tidy(m_A,   exponentiate = TRUE, conf.int = TRUE) %>% mutate(model = "Main"),
  tidy(m_w,   exponentiate = TRUE, conf.int = TRUE) %>% mutate(model = "Weighted (within Maule)"),
  tidy(m_reg, exponentiate = TRUE, conf.int = TRUE) %>% mutate(model = "Region-adjusted"),
  tidy(m_sex, exponentiate = TRUE, conf.int = TRUE) %>% mutate(model = "Sex-adjusted")) %>%
  filter(grepl("class_f", term)) %>%
  dplyr::select(model, y.level, term, estimate, conf.low, conf.high, p.value)
print(robust, n = Inf)

stopifnot(m_A$convergence == 0, m_sex$convergence == 0,
          nrow(m_sex$fitted.values) == 1904)

r2 <- function(x) sprintf("%.2f", floor(x * 100 + 0.5) / 100)
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
E1 <- robust %>%
  mutate(cell = paste0(r2(estimate), stars(p.value), " [", r2(conf.low), ", ", r2(conf.high), "]"),
         p = signif(p.value, 3)) %>%
  dplyr::select(model, term, y.level, cell, p)
print(E1, n = Inf)
write.csv(E1, "Table_E1_robustness.csv", row.names = FALSE)


# 13. Session information -----------------------------------------------------
R.version.string
sapply(c("poLCA", "nnet", "marginaleffects"), function(p) as.character(packageVersion(p)))
sessionInfo()
