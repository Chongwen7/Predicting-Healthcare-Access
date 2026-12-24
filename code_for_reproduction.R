# Reproduce analysis in the final paper. The table number in the note below refers to the table number in the paper
# data: 2025 Ohio Medicaid Assessment Survey 
# Run from the folder containing raw_data_omas2025_puf.rds.

suppressPackageStartupMessages({
  library(survey)
  library(glmnet)
  library(ranger)
  library(xgboost)
  library(fastshap)
  library(ggplot2)
})
options(survey.lonely.psu = "adjust", contrasts = c("contr.treatment", "contr.poly"))
if (packageVersion("xgboost") != "1.7.11.1") {
  warning("The paper's XGBoost results were reproduced with version 1.7.11.1. See README.md.")
}
dir.create("results", showWarnings = FALSE)
save_table <- function(x, name) {
  write.csv(x, file.path("results", paste0(name, ".csv")), row.names = FALSE, na = "")
}
bind <- function(x) do.call(rbind, unname(x))

# 1. Outcome eligibility and prevalence before predictor exclusions (Table 2)
raw <- as.data.frame(readRDS("raw_data_omas2025_puf.rds"))
services <- c("dtl", "vs", "mtl", "oth")
need <- as.matrix(raw[paste0("nd_", services)])
care <- as.matrix(raw[paste0("um_", services)])
rx <- raw$um_prs
need[!need %in% 1:2] <- NA
care[!care %in% 1:2] <- NA
rx[!rx %in% 1:3] <- NA

missed <- rowSums(need == 1 & care == 2, na.rm = TRUE) > 0 | rx %in% 1
needed <- rowSums(need == 1, na.rm = TRUE) > 0 | rx %in% 1:2
known <- complete.cases(need, rx) & rowSums(need == 1 & is.na(care), na.rm = TRUE) == 0
specific <- function(j) ifelse(need[, j] == 1, as.integer(care[, j] == 2), NA_integer_)
outcomes <- list(Overall = ifelse(missed, 1L, ifelse(needed & known, 0L, NA_integer_)),
                 Dental = specific(1), Mental = specific(3))
prevalence <- bind(lapply(names(outcomes), function(outcome) {
  y <- outcomes[[outcome]]
  data.frame(outcome, respondents = sum(!is.na(y)), unmet = sum(y, na.rm = TRUE),
             unweighted_pct = 100 * mean(y, na.rm = TRUE),
             weighted_pct = 100 * weighted.mean(y, raw$wt_a, na.rm = TRUE))
}))
save_table(prevalence, "table_02_prevalence")

# 2. Recode the 21 predictors in the original model order. Factor levels
# exclude categorical nonresponses (98/99). Both values are valid for income.
binary <- function(x) factor(x, 1:2, c("Yes", "No"))
x <- with(raw, data.frame(
  fpl_pct = as.numeric(fpl_pct),
  edctn_rc = factor(edctn_rc, 1:6, c("No HS diploma", "HS diploma/GED", "Some college",
                                    "Associate degree", "Bachelor's degree", "Advanced degree")),
  employment3 = factor(ifelse(g71_imp == 1, 1, ifelse(g71_imp == 2, 1 + g76_imp, NA)),
                       1:3, c("Employed", "Not employed: seeking work", "Not employed: not seeking")),
  race_eth_5_a_imp = factor(race_eth_5_a_imp, 1:5,
    c("NH White", "NH Black", "Hispanic", "NH Asian", "NH Other/multiracial")),
  sex_a_imp = factor(sex_a_imp, 1:2, c("Male", "Female")),
  i_type_a_imp = factor(i_type_a_imp, c(1:4, 6, 8), c("Medicaid + Medicare", "Medicaid only",
    "Medicare only", "Job-based coverage", "Other coverage", "Uninsured")),
  py_trnsp = binary(py_trnsp),
  q1_new = factor(q1_new, 1:4, c("Not difficult", "A little difficult",
                                "Somewhat difficult", "Very difficult")),
  py_rnt = factor(py_rnt, 1:3, c("Had difficulty", "No difficulty", "No rent/mortgage")),
  food_qual = factor(food_qual, 1:4, c("Often", "Sometimes", "Rarely", "Never")),
  is_ucla3 = factor(is_ucla3, 1:3, c("Hardly ever", "Some of the time", "Often")),
  s9_type_imp = factor(s9_type_imp, 1:4,
    c("Rural Appalachian", "Metro", "Rural non-Appalachian", "Suburban")),
  age_a_cat_imp = factor(age_a_cat_imp, 1:7,
    c("19-24", "25-34", "35-44", "45-54", "55-64", "65-74", "75+")),
  d30_imp = factor(d30_imp, 1:5, c("Excellent", "Very good", "Good", "Fair", "Poor")),
  adult_dd_imp = binary(adult_dd_imp)
))
for (v in paste0("cdc_", 1:6, "_imp")) x[[v]] <- binary(raw[[v]])
vars <- names(x)
labels <- setNames(c(
  "Household income (% FPL)", "Educational attainment", "Employment status",
  "Race and ethnicity", "Sex", "Insurance type", "Transportation difficulty",
  "Financial hardship", "Rent or mortgage difficulty", "Food quality hardship",
  "Feeling isolated", "County type", "Age group (years)", "Self-rated health",
  "Developmental disability", "Difficulty hearing", "Difficulty seeing",
  "Difficulty walking or climbing stairs", "Difficulty dressing or bathing",
  "Difficulty concentrating, remembering, or making decisions", "Difficulty doing errands alone"
), vars)
model_formula <- reformulate(vars, "y")
encode <- function(z) model.matrix(~ ., z)[, -1, drop = FALSE]
eligible <- complete.cases(x, raw$stratum) & is.finite(x$fpl_pct) &
            is.finite(raw$wt_a) & raw$wt_a > 0

# 3. Outcome-stratified 80/20 split and shared ten training folds
make_sample <- function(outcome) {
  y <- outcomes[[outcome]]
  rows <- which(eligible & !is.na(y))
  d <- data.frame(x[rows, ], y = y[rows], wt_a = raw$wt_a[rows],
                  stratum = raw$stratum[rows], fpl_group = raw$fpl_cat_25[rows])
  set.seed(401)
  groups <- split(seq_len(nrow(d)), d$y)
  idx <- sort(unlist(lapply(groups, function(i) sample(i, floor(0.8 * length(i))))))
  train <- d[idx, ]
  set.seed(if (outcome == "Overall") 40102 else 40110)
  fold <- integer(nrow(train))
  for (i in split(seq_len(nrow(train)), train$y)) {
    fold[i] <- sample(rep(1:10, length.out = length(i)))
  }
  list(train = train, test = d[-idx, ], fold = fold)
}
design <- function(d) svydesign(ids = ~1, strata = ~stratum, weights = ~wt_a, data = d)

# 4. Overall sample diagnostics, Table 3 and Figure 2
describe_overall <- function(train) {
  have_y <- !is.na(outcomes$Overall)
  lost <- have_y & !eligible
  kept <- have_y & eligible
  age65 <- x$age_a_cat_imp %in% c("65-74", "75+")
  pct <- function(value, group) 100 * weighted.mean(value[group], raw$wt_a[group], na.rm = TRUE)
  cat(sprintf(paste0(
    "Overall: %d adults, %d known outcomes, %d excluded, %d complete cases.\n",
    "Missing transportation and food quality: %.2f%% and %.2f%%.\n",
    "Complete-case prevalence: %.2f%% unweighted, %.2f%% weighted.\n",
    "Among exclusions (weighted): age 65+ %.2f%%, Medicare only %.2f%%, 100 to <400%% FPL %.2f%%.\n",
    "Excluded among adults 65+ (weighted): %.2f%%.\n"),
    nrow(raw), sum(have_y), sum(lost), sum(kept),
    100 * mean(is.na(x$py_trnsp[have_y])), 100 * mean(is.na(x$food_qual[have_y])),
    100 * mean(outcomes$Overall[kept]), pct(outcomes$Overall, kept),
    pct(age65, lost), pct(x$i_type_a_imp == "Medicare only", lost),
    pct(x$fpl_pct >= 100 & x$fpl_pct < 400, lost), pct(lost, have_y & age65)))

  des <- design(train)
  q <- svyquantile(~fpl_pct, des, c(.25, .5, .75), ci = FALSE)[[1]]
  income <- data.frame(characteristic = labels[[1]], category = c("Mean (SD)", "Median [Q1, Q3]"),
    n = nrow(train), survey_weighted = c(
      sprintf("%.1f (%.1f)", coef(svymean(~fpl_pct, des)), sqrt(coef(svyvar(~fpl_pct, des)))),
      sprintf("%.1f [%.1f, %.1f]", q[2], q[1], q[3])))
  categories <- bind(lapply(vars[-1], function(v) {
    a <- train[[v]]
    share <- tapply(train$wt_a, a, sum) / sum(train$wt_a)
    data.frame(characteristic = labels[[v]], category = levels(a), n = as.integer(table(a)),
               survey_weighted = sprintf("%.1f%%", 100 * share))
  }))
  save_table(rbind(income, categories), "table_03_training_summary")

  ordered <- with(train, data.frame(
    Income = fpl_group, Education = as.integer(edctn_rc), Financial = as.integer(q1_new),
    Transport = as.integer(py_trnsp == "Yes"), Food = 5L - as.integer(food_qual),
    Isolation = as.integer(is_ucla3), Age = as.integer(age_a_cat_imp),
    Health = as.integer(d30_imp)))
  names(ordered) <- c("Income group", "Education", "Financial hardship", "Transport difficulty",
                      "Food quality hardship", "Feeling isolated", "Age group", "Poorer health")
  rho <- as.data.frame(as.table(cor(ordered, method = "spearman")))
  plot <- ggplot(rho, aes(Var1, Var2, fill = Freq)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.2f", Freq), color = abs(Freq) > .65), size = 3.4) +
    scale_color_manual(values = c("black", "white"), guide = "none") +
    scale_fill_gradient2("Spearman's rho", low = "#b04440", mid = "white",
                         high = "#255788", limits = c(-1, 1)) +
    coord_equal() + labs(x = NULL, y = NULL) + theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
  ggsave("results/figure_02_spearman.png", plot, width = 9, height = 7.5, dpi = 300, bg = "white")

  # Weighted, centered design matrix, grouped by original predictor.
  mm <- model.matrix(model_formula, train)
  term <- attr(mm, "assign")[-1]
  R <- cov.wt(mm[, -1], wt = train$wt_a, cor = TRUE)$cor
  logdet <- function(m) as.numeric(determinant(m, logarithm = TRUE)$modulus)
  full <- logdet(R)
  adjusted <- vapply(seq_along(vars), function(j) {
    take <- term == j
    g <- logdet(R[take, take, drop = FALSE]) + logdet(R[!take, !take, drop = FALSE]) - full
    exp(g / (2 * sum(take)))
  }, numeric(1))
  cat(sprintf("Adjusted GVIF range: %.2f to %.2f.\n", min(adjusted), max(adjusted)))
}

# 5. Survey-weighted scoring. 
areas <- function(y, p, w) {
  i <- order(p, decreasing = TRUE)
  last <- cumsum(rle(p[i])$lengths)
  tp <- cumsum((w * y)[i])[last]
  fp <- cumsum((w * (1 - y))[i])[last]
  recall <- c(0, tp / sum(w * y))
  trap <- function(a, b) sum(diff(a) * (head(b, -1) + tail(b, -1)) / 2)
  c(ROC_AUC = trap(c(0, fp / sum(w * (1 - y))), recall),
    PR_AUC = trap(recall, c(1, tp / (tp + fp))))
}
classify <- function(y, p, w, cutoff = .50) {
  pos <- p >= cutoff
  tp <- sum(w * y * pos)
  c(accuracy = weighted.mean(pos == y, w), sensitivity = tp / sum(w * y),
    precision = tp / sum(w[pos]), F1 = 2 * tp / sum(w * (pos + y)))
}
score <- function(d, p) {
  with(d, c(classify(y, p, wt_a), areas(y, p, wt_a), Brier = weighted.mean((p - y)^2, wt_a)))
}

# 6. Model fits. Survey weights enter the forest's bootstrap and XGBoost's loss.
logistic <- function(d) svyglm(model_formula, design(d), family = quasibinomial())
logit_prob <- function(fit, d) as.numeric(predict(fit, newdata = d, type = "response"))

elastic_net <- function(d, fold, overall) {
  m <- encode(d[vars])
  best <- -Inf
  for (alpha in c(0, .1, .25, .5, .75, .9, 1)) {
    cv <- cv.glmnet(m, d$y, weights = d$wt_a, family = "binomial", alpha = alpha,
                    foldid = fold, type.measure = "auc", nlambda = 100,
                    lambda.min.ratio = 1e-4, keep = overall)
    j <- match(cv$lambda.min, cv$lambda)
    if (cv$cvm[j] > best) {
      best <- cv$cvm[j]
      winner <- list(fit = cv$glmnet.fit, alpha = alpha, lambda = cv$lambda.min,
                     oof = if (overall) plogis(cv$fit.preval[, j]))
    }
  }
  winner
}

forest <- function(d, settings, trees = 500L, seed = 40121L) {
  ranger(x = d[vars], y = factor(d$y), probability = TRUE,
         case.weights = d$wt_a, replace = TRUE, respect.unordered.factors = "partition",
         mtry = settings$mtry, min.node.size = settings$min.node.size,
         sample.fraction = settings$sample.fraction, max.depth = settings$max.depth,
         num.trees = trees, oob.error = FALSE, num.threads = 2L, seed = seed)
}
rf_prob <- function(fit, d) predict(fit, data = d[vars], num.threads = 2L)$predictions[, "1"]
dmatrix <- function(d, valid = FALSE) {
  w <- d$wt_a
  xgb.DMatrix(encode(d[vars]), label = d$y, weight = if (valid) w else w / mean(w), nthread = 2L)
}
boost <- function(m, settings, seed, validation = NULL) {
  rounds <- settings$nrounds
  settings$nrounds <- NULL
  params <- c(list(objective = "binary:logistic", tree_method = "hist", eval_metric = "auc",
                   nthread = 2L), as.list(settings))
  if (!is.null(seed)) set.seed(seed)
  args <- list(params = params, data = m, nrounds = rounds, verbose = 0)
  if (!is.null(validation)) {
    key <- if ("evals" %in% names(formals(xgb.train))) "evals" else "watchlist"
    args[[key]] <- list(validation = validation)
  }
  do.call(xgb.train, args)
}
xgb_prob <- function(fit, d) as.numeric(predict(fit, xgb.DMatrix(encode(d[vars]), nthread = 2L)))

# 7. Tree grids and ten-fold tuning (Table 5)
# Preserve the initial overall XGBoost search and its continuous RNG stream.
# --retune also repeats the other tree searches instead of reusing their tuned parameters
retune <- "--retune" %in% commandArgs(trailingOnly = TRUE)
balanced <- function(values, anchors, seed) {
  set.seed(seed)
  repeat {
    extra <- lapply(values, function(v) sample(rep(sample(v), length.out = 22)))
    grid <- rbind(anchors, as.data.frame(extra))
    if (!anyDuplicated(grid)) return(grid)
  }
}
initial_grid <- function() {
  pool <- expand.grid(max_depth = c(2L, 4L), eta = c(.03, .1), min_child_weight = c(5, 20),
                      subsample = c(.7, 1), colsample_bytree = c(.7, 1), lambda = c(1, 10),
                      alpha = c(0, 1), nrounds = c(200L, 500L, 800L), KEEP.OUT.ATTRS = FALSE)
  set.seed(40130)
  pool[sample.int(nrow(pool), 12), ]
}
rf_grid <- function(outcome) {
  if (outcome != "Mental") {
    return(expand.grid(mtry = c(4, 7, 10), min.node.size = c(10, 40),
                       sample.fraction = c(.632, 1), max.depth = 0))
  }
  values <- list(mtry = c(1, 2, 4, 7, 10, 15, 21), min.node.size = c(5, 10, 20, 40, 80, 120),
                 sample.fraction = c(.5, .632, .8, 1), max.depth = c(4, 8, 14, 0))
  balanced(values, data.frame(mtry = 4, min.node.size = c(40, 80),
                              sample.fraction = .632, max.depth = 0), 40119)
}
mental_grid <- function() {
  values <- list(max_depth = 1:6, eta = c(.01, .03, .05, .10, .15),
    min_child_weight = c(1, 2, 5, 10, 20, 40), subsample = c(.60, .75, .90, 1),
    colsample_bytree = c(.50, .70, .85, 1), lambda = c(0, 1, 5, 10, 25),
    alpha = c(0, .25, 1, 3), gamma = c(0, .5, 1, 3))
  anchors <- data.frame(max_depth = c(2, 4), eta = c(.10, .03), min_child_weight = c(20, 2),
    subsample = 1, colsample_bytree = c(1, .7), lambda = c(1, 10), alpha = c(0, 1), gamma = 0)
  balanced(values, anchors, 40130)
}
refine_rf <- function(s) {
  grid <- expand.grid(mtry = s$mtry + c(-2, 0, 2), min.node.size = s$min.node.size * c(.5, 1),
                      sample.fraction = s$sample.fraction, max.depth = 0)
  unique(rbind(s, grid, transform(s, min.node.size = 2 * min.node.size),
    transform(s, sample.fraction = .8), transform(s, sample.fraction = 1),
    transform(s, max.depth = 8), transform(s, max.depth = 14),
    transform(s, min.node.size = min.node.size / 2, sample.fraction = .8, max.depth = 14)))
}
refine_xgb <- function(s) {
  s$nrounds <- NULL
  s$gamma <- 0
  core <- expand.grid(max_depth = 2:5, eta = sort(unique(c(.03, .05, .07, s$eta))))
  unique(rbind(s, cbind(core, s[rep(1, nrow(core)), -(1:2)]),
    transform(s, min_child_weight = 2), transform(s, min_child_weight = 10),
    transform(s, subsample = .85), transform(s, colsample_bytree = .85),
    transform(s, lambda = 1), transform(s, alpha = 0), transform(s, gamma = .5),
    transform(s, max_depth = 5, min_child_weight = 10, subsample = .85),
    transform(s, max_depth = 3, min_child_weight = 2, lambda = 1)))
}

tune_rf <- function(d, fold, grid, overall, refined = FALSE) {
  n <- if (overall && !refined) 500L else 250L
  seed <- if (overall) 40110L else 40120L
  auc <- vapply(seq_len(nrow(grid)), function(i) {
    mean(vapply(1:10, function(k) {
      val <- d[fold == k, ]
      fit <- forest(d[fold != k, ], grid[i, ], n, seed + k)
      areas(val$y, rf_prob(fit, val), val$wt_a)[1]
    }, numeric(1)))
  }, numeric(1))
  idx <- if (refined) order(-auc, -grid$min.node.size) else
    with(grid, order(-auc, -min.node.size, mtry, sample.fraction))
  grid[idx[1], ]
}
tune_xgb <- function(d, fold, grid, rounds = NULL, initial = FALSE) {
  parts <- lapply(1:10, function(k) list(train = dmatrix(d[fold != k, ]),
                                         val = dmatrix(d[fold == k, ], TRUE)))
  scores <- vector("list", nrow(grid))
  if (initial) oof <- matrix(NA_real_, nrow(d), nrow(grid))
  for (i in seq_len(nrow(grid))) {
    z <- grid[i, ]
    steps <- if (is.null(rounds)) z$nrounds else rounds
    z$nrounds <- max(steps)
    auc <- matrix(NA_real_, length(steps), 10)
    for (k in 1:10) {
      part <- parts[[k]]
      seed <- if (initial) NULL else 40140L + k
      if (is.null(rounds)) {
        fit <- boost(part$train, z, seed)
        v <- fold == k
        p <- predict(fit, part$val)
        auc[1, k] <- areas(d$y[v], p, d$wt_a[v])[1]
        if (initial) oof[v, i] <- p
      } else {
        fit <- boost(part$train, z, seed, part$val)
        log <- attr(fit, "evaluation_log")
        if (is.null(log)) log <- fit$evaluation_log
        auc[, k] <- log[["validation_auc"]][steps]
      }
    }
    scores[[i]] <- data.frame(i, steps, auc = rowMeans(auc))
  }
  scores <- bind(scores)
  j <- with(scores, order(-auc, grid$max_depth[i], steps, i)[1])
  winner <- transform(grid[scores$i[j], ], nrounds = scores$steps[j])
  if (initial) return(list(settings = winner, oof = oof[, scores$i[j]]))
  winner
}

fit_trees <- function(d, fold, outcome) {
  overall <- outcome == "Overall"
  r <- data.frame(mtry = 4, min.node.size = if (outcome == "Mental") 80 else 40,
                  sample.fraction = .632, max.depth = 0)
  if (retune) r <- tune_rf(d, fold, rf_grid(outcome), overall)
  # Dental and mental CV selected candidates 10 and 20 on their seeded grids.
  if (overall) {
    grid <- initial_grid()
    cv <- tune_xgb(d, fold, grid, initial = TRUE)
    z <- cv$settings
  } else if (outcome == "Dental") {
    grid <- initial_grid()
    z <- if (retune) tune_xgb(d, fold, grid) else grid[10, ]
  } else {
    grid <- mental_grid()
    z <- if (retune) tune_xgb(d, fold, grid, c(25, 50, 100, 200, 400, 600, 800, 1200)) else
      transform(grid[20, ], nrounds = 200L)
  }
  mat <- dmatrix(d)
  xgb <- boost(mat, z, if (overall) NULL else 40141L)
  rf <- forest(d, r)
  original <- list(rf = rf, xgb = xgb, r = r, z = z, oof = if (overall) cv$oof)
  if (!overall) return(list(initial = original, final = original))

  # Refined overall fits supplied Table 5 and the non-accuracy metrics of Table 6.
  r <- if (retune) tune_rf(d, fold, refine_rf(r), TRUE, TRUE) else transform(r, min.node.size = 80)
  z <- if (retune) tune_xgb(d, fold, refine_xgb(z), 1:800) else
    data.frame(max_depth = 4, eta = .03, min_child_weight = 2, subsample = 1,
               colsample_bytree = .7, lambda = 10, alpha = 1, gamma = 0, nrounds = 410L)
  list(initial = original, final = list(rf = forest(d, r), xgb = boost(mat, z, 40151L), r = r, z = z))
}

# 8. Probability-scale SHAP and the specific contrasts printed in Tables 8-10
paper_rows <- list(
  Overall = c("q1_new", "is_ucla3", "food_qual", "i_type_a_imp", "d30_imp", "py_rnt",
              "fpl_pct", "cdc_5_imp"),
  Dental = c("i_type_a_imp", "q1_new", "food_qual", "fpl_pct", "d30_imp", "py_rnt",
             "is_ucla3", "employment3"),
  Mental = c("i_type_a_imp", "food_qual", "q1_new", "is_ucla3", "employment3",
             "py_rnt", "edctn_rc", "fpl_pct")
)
shap_ranks <- function(train, test, rf, xgb, nsim) {
  set.seed(40160)
  bg <- train[sample.int(nrow(train), 200, replace = TRUE, prob = train$wt_a), vars]
  set.seed(40161)
  rows <- sort(sample.int(nrow(test), 250))
  z <- test[rows, vars]
  rownames(bg) <- rownames(z) <- NULL
  # Replace whole factors before dummy encoding. Rank across all 21 predictors.
  compute <- function(model, predict_fn) {
    wrapper <- function(object, newdata) predict_fn(object$fit, newdata)
    baseline <- mean(predict_fn(model, bg))
    set.seed(40162)
    s <- fastshap::explain(list(fit = model), X = bg, newdata = z, pred_wrapper = wrapper,
                           nsim = nsim, adjust = TRUE, baseline = baseline)
    importance <- apply(abs(s), 2, weighted.mean, w = test$wt_a[rows])
    rank(-importance, ties.method = "first")
  }
  data.frame(rf_rank = compute(rf, rf_prob), xgb_rank = compute(xgb, xgb_prob))
}

predictor_table <- function(outcome, fit, en, ranks) {
  # Each contrast is a single treatment coefficient, reversed when necessary.
  multiplier <- c(q1_new = 1, is_ucla3 = 1, food_qual = -1, i_type_a_imp = 1,
                  d30_imp = 1, py_rnt = -1, fpl_pct = 100, cdc_5_imp = -1,
                  employment3 = 1, edctn_rc = 1)
  tab <- coef(summary(fit))
  ci <- if (outcome == "Overall") {
    tab[, 1] + outer(tab[, 2], qnorm(c(.025, .975)))
  } else confint(fit)
  beta <- as.matrix(coef(en$fit, s = en$lambda))
  bind(lapply(paper_rows[[outcome]], function(v) {
    mult <- multiplier[[v]]
    lev <- levels(x[[v]])
    k <- if (v %in% c("py_rnt", "employment3")) 2 else length(lev)
    term <- if (v == "fpl_pct") v else paste0(v, lev[k])
    pair <- lev[c(k, 1)]
    comparison <- if (v == "fpl_pct") "+100 percentage points of FPL" else
      paste(if (mult < 0) rev(pair) else pair, collapse = " vs. ")
    limits <- sort(exp(mult * ci[term, ]))
    # Stars refer to the joint Wald test. The CI is for the comparison above.
    p <- as.numeric(regTermTest(fit, reformulate(v))$p)
    data.frame(predictor = labels[[v]], comparison,
               logistic_OR = exp(mult * tab[term, 1]), lower_95 = limits[1], upper_95 = limits[2],
               overall_p = p, stars = c("", "*", "**", "***")[1 + sum(p < c(.05, .01, .001))],
               elastic_net_OR = exp(mult * beta[term, 1]), ranks[v, ])
  }))
}

# 9. Overall cutoff selection on pooled out-of-fold probabilities (Table 7)
cutoff_table <- function(train, fold, en, initial, test, probs) {
  oof <- matrix(NA_real_, nrow(train), 4, dimnames = list(NULL, names(probs)))
  oof[, 2] <- en$oof
  oof[, 4] <- initial$oof
  for (k in 1:10) {
    v <- fold == k
    a <- train[!v, ]
    b <- train[v, ]
    oof[v, 1] <- logit_prob(logistic(a), b)
    oof[v, 3] <- rf_prob(forest(a, initial$r, seed = 40110L + k), b)
  }
  cutoffs <- seq(.25, .50, .05)
  bind(lapply(names(probs), function(model) {
    f1 <- vapply(cutoffs, function(cut) {
      classify(train$y, oof[, model], train$wt_a, cut)["F1"]
    }, numeric(1))
    best <- cutoffs[which.max(f1)]
    bind(lapply(unique(c(best, .5)), function(cutoff) {
      m <- classify(test$y, probs[[model]], test$wt_a, cutoff)
      data.frame(model, cutoff, F1 = m[["F1"]], accuracy = m[["accuracy"]])
    }))
  }))
}

# 10. Fit each outcome once and export the paper's tables
analyse <- function(outcome) {
  s <- make_sample(outcome)
  a <- s$train
  b <- s$test
  overall <- outcome == "Overall"
  message(outcome, " | ", nrow(a), " training, ", nrow(b), " test")
  if (overall) describe_overall(a)
  lr <- logistic(a)
  message("Tuning elastic net")
  en <- elastic_net(a, s$fold, overall)
  message(if (retune) "Repeating tree searches" else "Fitting tree models")
  trees <- fit_trees(a, s$fold, outcome)
  first <- trees$initial
  final <- trees$final
  r <- final$r
  z <- final$z
  settings <- data.frame(outcome, en_alpha = en$alpha, en_lambda = en$lambda,
    rf_mtry = r$mtry, rf_min_node = r$min.node.size, rf_fraction = r$sample.fraction,
    rf_cv_trees = 250L, rf_final_trees = 500L, xgb_depth = z$max_depth, xgb_eta = z$eta,
    xgb_min_child_weight = z$min_child_weight, xgb_subsample = z$subsample,
    xgb_colsample_bytree = z$colsample_bytree)

  probs <- list(Logistic = logit_prob(lr, b),
                Elastic_net = as.numeric(predict(en$fit, encode(b[vars]), s = en$lambda, type = "response")),
                Random_forest = rf_prob(first$rf, b), XGBoost = xgb_prob(first$xgb, b))
  metrics <- sapply(probs, function(p) score(b, p))
  tree_fit <- rep("Initial", nrow(metrics))
  if (overall) {
    baseline <- data.frame(metric = rownames(metrics)[-1], value = metrics[-1, "Logistic"])
    save_table(baseline, "table_04_overall_logistic")
    pos <- probs$Logistic >= .5
    shares <- with(b, c(TP = sum(wt_a * y * pos), FP = sum(wt_a * (1 - y) * pos),
                        FN = sum(wt_a * y * !pos)) / sum(wt_a))
    cat("Overall logistic test shares (TP, FP, FN):", round(100 * shares, 1), "%\n")
    # The printed accuracy row uses the initial fits. Keep the source visible.
    metrics[-1, "Random_forest"] <- score(b, rf_prob(final$rf, b))[-1]
    metrics[-1, "XGBoost"] <- score(b, xgb_prob(final$xgb, b))[-1]
    tree_fit[-1] <- "Refined"
    cat("Financial hardship ORs vs. not difficult (a little, somewhat):",
        round(exp(coef(lr)[c("q1_newA little difficult", "q1_newSomewhat difficult")]), 2), "\n")
    cat("Training shares (dual coverage, uninsured):",
        round(100 * prop.table(table(a$i_type_a_imp))[c(1, 6)], 1), "%\n")
    message("Selecting overall thresholds on training folds")
    save_table(cutoff_table(a, s$fold, en, first, b, probs), "table_07_overall_cutoffs")
  }
  majority <- max(weighted.mean(b$y, b$wt_a), weighted.mean(1 - b$y, b$wt_a))
  performance <- data.frame(outcome, metric = rownames(metrics), tree_fit,
                            majority_baseline = ifelse(rownames(metrics) == "accuracy", majority, NA),
                            metrics, row.names = NULL)

  message(outcome, " | computing probability SHAP")
  ranks <- shap_ranks(a, b, first$rf, first$xgb, if (overall) 128L else 64L)
  filename <- c(Overall = "table_08_overall", Dental = "table_09_dental", Mental = "table_10_mental")
  save_table(predictor_table(outcome, lr, en, ranks), filename[[outcome]])
  list(settings = settings, performance = performance)
}

results <- lapply(names(outcomes), analyse)
save_table(bind(lapply(results, "[[", "settings")), "table_05_hyperparameters")
save_table(bind(lapply(results, "[[", "performance")), "table_06_performance")
