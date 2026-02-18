# ==========================
# Shiny App — Metabolomics Aging Clock (Age-leak proof)
# - Transforms: Raw | Within-sample ranks | Autoscale (z-score per feature)
# - Separate tabs: Training vs Mapping
# - Robustly excludes Age (and Sex/BMI) from predictors + correlation-based guard
# - Volcano hardened + Feature Importance bar plot with color scale
# - ADDED: SVG/CSV export for overlap; ΔAge analysis (effect size + stats + ANCOVA)
# ==========================

# Lift upload size limit (example: 2 GB)
options(shiny.maxRequestSize = 2 * 1024^3)

suppressPackageStartupMessages({
  library(shiny); library(shinycssloaders)
  library(readr); library(dplyr); library(tidyr); library(purrr); library(stringr); library(tibble)
  library(glmnet)
  library(plotly); library(DT); library(ggplot2)
})

# -------- Helpers --------
sanitize_names <- function(df) { names(df) <- make.names(names(df), unique = TRUE); df }
norm_id  <- function(x) as.character(trimws(x))
safe_num <- function(x) suppressWarnings(as.numeric(x))
is_const <- function(v){ v <- suppressWarnings(as.numeric(v)); all(is.finite(v)) && sd(v) == 0 }
validate_need <- function(cond, msg) if (!isTRUE(cond)) stop(msg, call. = FALSE)

find_col <- function(df, prefer = NULL, candidates = character(), index_fallback = 1) {
  nms <- names(df); low <- tolower(nms)
  if (!is.null(prefer) && nzchar(prefer)) {
    cand <- c(make.names(prefer), prefer)
    pos <- which(low %in% tolower(cand))
    if (length(pos)) return(nms[pos[1]])
  }
  for (cand in candidates) {
    pos <- which(low %in% tolower(c(make.names(cand), cand)))
    if (length(pos)) return(nms[pos[1]])
  }
  if (!is.null(index_fallback) && index_fallback >= 1 && index_fallback <= ncol(df)) return(nms[index_fallback])
  nms[1]
}

# Within-sample rank transform ([0,1])
rank_transform <- function(df_features_no_id) {
  as.data.frame(t(apply(df_features_no_id, 1, function(row) {
    r <- rank(row, ties.method = "average", na.last = "keep")
    rng <- range(r, na.rm = TRUE)
    if (!is.finite(rng[1]) || rng[2] == rng[1]) return(rep(0.5, length(r)))
    (r - rng[1]) / (rng[2] - rng[1])
  })))
}

# Autoscale (z-score per FEATURE/COLUMN): (x - mean) / sd ; sd0 -> 1
autoscale_cols <- function(X, means = NULL, sds = NULL) {
  if (is.null(means) || is.null(sds)) {
    means <- vapply(X, function(v) mean(v, na.rm = TRUE), numeric(1))
    sds   <- vapply(X, function(v) sd(v,   na.rm = TRUE), numeric(1))
    sds[!is.finite(sds) | sds == 0] <- 1
  }
  Z <- as.data.frame(mapply(function(v, m, s) (v - m)/s, X, means, sds, SIMPLIFY = FALSE))
  list(Z = Z, means = means, sds = sds)
}

# ---------- Cliff's Delta ----------
cliffs_delta <- function(x, y){
  # returns delta and magnitude label
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  nx <- length(x); ny <- length(y); if (nx == 0 || ny == 0) return(list(delta = NA_real_, magnitude = NA_character_))
  # pairwise comparisons
  # faster approximation via ranks
  U <- wilcox.test(x, y, exact = FALSE)$statistic
  delta <- (2*as.numeric(U)/(nx*ny)) - 1
  mag <- cut(abs(delta),
             breaks = c(-Inf, 0.147, 0.33, 0.474, Inf),
             labels = c("negligible","small","medium","large"))
  list(delta = unname(delta), magnitude = as.character(mag))
}

# -------- Training pipeline (AGE-LEAK PROOF) --------
fit_clock <- function(
    df,
    id_prefer, age_prefer, sex_prefer = NULL, bmi_prefer = NULL,
    feature_start_index = 21,
    missing_pct_max = 0.20,
    top_k_features = 500,
    transform = c("raw","ranks","autoscale"),
    rseed = 42
){
  transform <- match.arg(transform)
  
  # Resolve columns
  id_col  <- find_col(df, prefer = id_prefer,
                      candidates = c("Subject","Subject.ID","SubjectID","ID","Sample","Sample.ID"), index_fallback = 1)
  age_col <- find_col(df, prefer = age_prefer,
                      candidates = c("Age","Chronological.Age","ChronologicalAge","age"), index_fallback = 13)
  sex_col <- if (!is.null(sex_prefer) && nzchar(sex_prefer))
    find_col(df, prefer = sex_prefer, candidates = c("Sex","Gender","sex","gender"), index_fallback = NULL) else NULL
  bmi_col <- if (!is.null(bmi_prefer) && nzchar(bmi_prefer))
    find_col(df, prefer = bmi_prefer, candidates = c("BMI","Bmi","bmi","Body.Mass.Index"), index_fallback = NULL) else NULL
  
  # Parse meta
  df <- df %>% mutate(
    ID = norm_id(.data[[id_col]]),
    Age_num = safe_num(gsub("[^0-9.]", "", .data[[age_col]]))
  )
  if (!is.null(sex_col) && sex_col %in% names(df)) {
    df <- df %>% mutate(Sex_num = dplyr::case_when(.data[[sex_col]] == "F" ~ 1,
                                                   .data[[sex_col]] == "M" ~ 0,
                                                   TRUE ~ NA_real_))
  }
  if (!is.null(bmi_col) && bmi_col %in% names(df)) {
    df <- df %>% mutate(BMI_num = safe_num(.data[[bmi_col]]))
  }
  
  agecov <- df %>%
    select(ID, Age = Age_num, Sex = any_of("Sex_num"), BMI = any_of("BMI_num")) %>%
    filter(!is.na(ID), is.finite(Age)) %>% distinct(ID, .keep_all = TRUE)
  validate_need(nrow(agecov) > 0, "No usable rows with finite Age in training data.")
  
  # ---- Feature block (with hard Age/Sex/BMI exclusions + correlation guard) ----
  validate_need(ncol(df) >= feature_start_index, "Feature start index is beyond the number of columns.")
  feature_cols <- names(df)[feature_start_index:ncol(df)]
  
  # Robust name checks
  normalize_name <- function(nm) gsub("[^a-z]", "", tolower(nm))
  is_age_by_name <- function(nm) {
    s <- normalize_name(nm)
    s %in% c("age","chronologicalage","ageyears","ageyear","ageyr","ageinyears","chronage") ||
      grepl("(^|[._])age($|[._])", nm, ignore.case = TRUE)
  }
  is_meta_by_name <- function(nm) {
    s <- normalize_name(nm)
    s %in% c("sex","gender","bmi","bodymassindex")
  }
  
  feature_cols <- feature_cols[!(vapply(feature_cols, is_age_by_name,  logical(1)) |
                                   vapply(feature_cols, is_meta_by_name, logical(1)))]
  
  feat_tbl <- df %>%
    select(ID, all_of(feature_cols)) %>%
    mutate(ID = norm_id(ID))
  
  # Missingness filter
  keep_features <- feat_tbl %>%
    select(-ID) %>% summarise(across(everything(), ~ mean(is.na(.)))) %>%
    pivot_longer(everything(), names_to = "Feature", values_to = "miss_frac") %>%
    filter(miss_frac < missing_pct_max) %>% pull(Feature)
  
  validate_need(length(keep_features) > 0,
                "All features exceed missingness threshold (after removing Age/Sex/BMI).")
  
  feat_tbl <- feat_tbl %>% select(ID, all_of(keep_features))
  
  # Median imputation
  feat_imputed <- feat_tbl %>%
    mutate(across(-ID, ~ ifelse(is.na(.), median(., na.rm = TRUE), .)))
  
  # Transform
  X_raw <- feat_imputed %>% select(-ID)
  train_means <- NULL; train_sds <- NULL
  X_use <- switch(transform,
                  raw       = as.data.frame(X_raw),
                  ranks     = rank_transform(X_raw),
                  autoscale = { out <- autoscale_cols(X_raw); train_means <<- out$means; train_sds <<- out$sds; out$Z })
  X_use <- X_use %>% mutate(ID = feat_imputed$ID)
  
  # EXTRA anti-leak: drop columns that still look like Age OR correlate ~1 with Age
  age_vec <- agecov$Age[match(X_use$ID, agecov$ID)]
  
  # 1) by name
  drop_by_name <- setdiff(names(X_use), "ID")[vapply(setdiff(names(X_use), "ID"), is_age_by_name, logical(1))]
  if (length(drop_by_name)) {
    X_use <- X_use %>% select(-all_of(drop_by_name))
    message("Removed Age-like predictors by name: ", paste(drop_by_name, collapse = ", "))
  }
  
  # 2) by correlation / identity
  num_cols <- setdiff(names(X_use), "ID")
  if (length(num_cols)) {
    corvals <- vapply(num_cols, function(nm){
      x <- safe_num(X_use[[nm]])
      ok <- is.finite(x) & is.finite(age_vec)
      if (sum(ok) < 3) return(NA_real_)
      suppressWarnings(cor(x[ok], age_vec[ok], method = "pearson"))
    }, numeric(1))
    
    drop_by_cor <- names(corvals)[is.finite(corvals) & abs(corvals) >= 0.999]
    
    equal_cols <- names(which(vapply(num_cols, function(nm){
      x <- safe_num(X_use[[nm]])
      ok <- is.finite(x) & is.finite(age_vec)
      if (sum(ok) == 0) return(FALSE)
      isTRUE(all.equal(x[ok], age_vec[ok], tolerance = 1e-8))
    }, logical(1))))
    
    to_drop <- unique(c(drop_by_cor, equal_cols))
    if (length(to_drop)) {
      X_use <- X_use %>% select(-all_of(to_drop))
      message("Removed predictors perfectly correlated/identical to Age: ", paste(to_drop, collapse = ", "))
    }
  }
  validate_need(ncol(X_use) > 1, "After removing Age-like columns, no predictors remain. Check feature_start_index.")
  
  # ----------------- Feature selection by |Spearman(Age)| -----------------
  age_vec <- agecov$Age[match(X_use$ID, agecov$ID)]
  spearman_abs <- X_use %>% select(-ID) %>%
    purrr::map_dbl(~ suppressWarnings(cor(.x, age_vec, method = "spearman"))) %>% abs()
  spearman_abs[!is.finite(spearman_abs)] <- 0
  top_features <- names(sort(spearman_abs, decreasing = TRUE))[1:min(top_k_features, length(spearman_abs))]
  validate_need(length(top_features) > 0, "No features survived Spearman selection.")
  
  # ----------------- Modeling frame -----------------
  model_df <- X_use %>% select(ID, all_of(top_features)) %>%
    inner_join(agecov, by = "ID") %>% filter(is.finite(Age))
  features_present <- intersect(top_features, names(model_df))
  const_feats <- names(which(vapply(model_df[features_present], is_const, logical(1))))
  if (length(const_feats)) features_present <- setdiff(features_present, const_feats)
  validate_need(length(features_present) > 0, "All selected features became constant.")
  
  X_mat <- as.matrix(model_df %>% select(all_of(features_present)) %>% mutate(across(everything(), safe_num)))
  y     <- model_df$Age
  keep  <- is.finite(y) & rowSums(!is.finite(X_mat)) == 0
  X_mat <- X_mat[keep,,drop=FALSE]; y <- y[keep]; model_df <- model_df[keep,,drop=FALSE]
  validate_need(length(y) > 0, "No usable rows after removing NA/Inf in predictors/response.")
  
  # Elastic Net
  set.seed(rseed)
  alphas <- seq(0.1, 1, by = 0.1)
  cv_list <- lapply(alphas, function(a){
    cv <- cv.glmnet(X_mat, y, alpha = a, nfolds = 10, standardize = TRUE)
    list(alpha = a, cv = cv)
  })
  maes <- sapply(cv_list, function(z) mean(abs(predict(z$cv, newx = X_mat, s = "lambda.min") - y)))
  best <- cv_list[[which.min(maes)]]; cv_model <- best$cv; best_alpha <- best$alpha
  
  pred <- as.vector(predict(cv_model, newx = X_mat, s = "lambda.min"))
  mae  <- mean(abs(pred - y)); r <- suppressWarnings(cor(pred, y)); r2 <- r^2
  
  # Predictions (+ residuals)
  delta_tbl <- model_df %>%
    transmute(
      ID, Age,
      Sex = if ("Sex" %in% names(model_df)) Sex else NA_real_,
      BMI = if ("BMI" %in% names(model_df)) BMI else NA_real_,
      Predicted_Age = pred,
      Delta_Age = Predicted_Age - Age
    )
  lm_age <- lm(Predicted_Age ~ Age, data = delta_tbl)
  delta_tbl <- delta_tbl %>% mutate(Residual_AgeAccel = resid(lm_age))
  
  # Importance
  coefs <- coef(cv_model, s = "lambda.min")
  importance <- as.data.frame(as.matrix(coefs))
  importance$Feature <- rownames(importance); colnames(importance)[1] <- "Coefficient"
  importance <- importance %>% filter(Feature != "(Intercept)", Coefficient != 0) %>%
    arrange(desc(abs(Coefficient)))
  
  list(
    model = cv_model,
    best_alpha = best_alpha,
    features_used = features_present,
    transform = transform,
    training_stats = list(mae = mae, r = r, r2 = r2),
    delta_tbl = delta_tbl,
    importance = importance,
    train_medians = feat_imputed %>% select(all_of(features_present)) %>% summarise(across(everything(), median, na.rm=TRUE)),
    feature_order = features_present,
    autoscale_means = train_means,
    autoscale_sds   = train_sds
  )
}

# -------- Predict on new dataset (uses SAME transform as training) --------
predict_new <- function(new_df, fit, id_prefer, age_prefer = NULL, sex_prefer = NULL, bmi_prefer = NULL, feature_start_index = 21) {
  new_df <- sanitize_names(new_df)
  
  id_col  <- find_col(new_df, prefer = id_prefer,
                      candidates = c("Subject","Subject.ID","SubjectID","ID","Sample","Sample.ID"), index_fallback = 1)
  age_col <- if (!is.null(age_prefer) && nzchar(age_prefer))
    find_col(new_df, prefer = age_prefer, candidates = c("Age","Chronological.Age","ChronologicalAge","age"), index_fallback = NULL) else NULL
  sex_col <- if (!is.null(sex_prefer) && nzchar(sex_prefer))
    find_col(new_df, prefer = sex_prefer, candidates = c("Sex","Gender","sex","gender"), index_fallback = NULL) else NULL
  bmi_col <- if (!is.null(bmi_prefer) && nzchar(bmi_prefer))
    find_col(new_df, prefer = bmi_prefer, candidates = c("BMI","Bmi","bmi","Body.Mass.Index"), index_fallback = NULL) else NULL
  
  new_df <- new_df %>% mutate(ID = norm_id(.data[[id_col]]))
  if (!is.null(age_col)) new_df$Age_num <- safe_num(gsub("[^0-9.]", "", new_df[[age_col]]))
  if (!is.null(sex_col)) new_df$Sex_num <- dplyr::case_when(new_df[[sex_col]]=="F"~1, new_df[[sex_col]]=="M"~0, TRUE~NA_real_)
  if (!is.null(bmi_col)) new_df$BMI_num <- safe_num(new_df[[bmi_col]])
  
  validate_need(ncol(new_df) >= feature_start_index, "Feature start index is beyond the number of columns in the new dataset.")
  
  feature_cols <- names(new_df)[feature_start_index:ncol(new_df)]
  feat_tbl <- new_df %>% select(ID, all_of(feature_cols))
  
  # Align to training features
  common <- intersect(fit$feature_order, names(feat_tbl))
  X_new <- feat_tbl %>% select(ID, all_of(common))
  missing_feats <- setdiff(fit$feature_order, names(X_new))
  if (length(missing_feats)) X_new[missing_feats] <- NA_real_
  X_new <- X_new %>% select(ID, all_of(fit$feature_order))
  
  # Impute training medians; then apply SAME transform used in training
  med <- fit$train_medians[1, fit$feature_order, drop=TRUE]
  for (nm in fit$feature_order) X_new[[nm]][is.na(X_new[[nm]])] <- med[[nm]]
  
  X_in <- switch(fit$transform,
                 raw       = as.matrix(X_new %>% select(-ID)),
                 ranks     = as.matrix(rank_transform(X_new %>% select(-ID))),
                 autoscale = {
                   out <- autoscale_cols(X_new %>% select(-ID),
                                         means = fit$autoscale_means,
                                         sds   = fit$autoscale_sds)
                   as.matrix(out$Z)
                 })
  
  pred <- as.vector(predict(fit$model, newx = X_in, s = "lambda.min"))
  
  lm_fit <- lm(Predicted_Age ~ Age, data = fit$delta_tbl)
  Age_new <- if ("Age_num" %in% names(new_df)) new_df$Age_num else NA_real_
  resid_proj <- ifelse(is.finite(Age_new), pred - (coef(lm_fit)[1] + coef(lm_fit)[2]*Age_new), NA_real_)
  
  tibble(
    ID = X_new$ID,
    Age = Age_new,
    Sex = if ("Sex_num" %in% names(new_df)) new_df$Sex_num else NA_real_,
    BMI = if ("BMI_num" %in% names(new_df)) new_df$BMI_num else NA_real_,
    Predicted_Age = pred,
    Delta_Age = Predicted_Age - Age,
    Residual_AgeAccel = resid_proj
  )
}

# -------- UI --------
ui <- fluidPage(
  titlePanel("Metabolomics Aging Clock — Train on 13K & Map New Dataset"),
  sidebarLayout(
    sidebarPanel(
      h4("Training"),
      fileInput("train_file", "Upload training CSV", accept = ".csv", buttonLabel = "Browse...",
                placeholder = "13K.csv"),
      textInput("train_id",  "ID column",  value = "Subject"),
      textInput("train_age", "Age column", value = "Age"),
      textInput("train_sex", "Sex column (optional)", value = "Sex"),
      textInput("train_bmi", "BMI column (optional)", value = "BMI"),
      numericInput("feat_start", "Feature start column index (1-based)", value = 21, min = 2, step = 1),
      sliderInput("missing_thr", "Max missing fraction per feature", min=0, max=0.9, value=0.20, step=0.01),
      numericInput("topk", "Top-K features by |Spearman(Age)|", value = 500, min = 50, step = 50),
      radioButtons("transform", "Transform",
                   choices = c("Raw"="raw",
                               "Within-sample ranks (batch-robust)"="ranks",
                               "Autoscale (z-score per feature, MetaboAnalyst-style)"="autoscale"),
                   selected = "ranks"),
      actionButton("fit_btn", "Train Clock", class = "btn-primary"),
      hr(),
      h4("Map a Test CSV against Training"),
      fileInput("new_file", "Upload test CSV", accept = ".csv", buttonLabel = "Browse..."),
      textInput("new_id",  "Test data ID column",  value = "Subject"),
      textInput("new_age", "Test data Age column (optional)", value = "Age"),
      textInput("new_sex", "Test data Sex column (optional)", value = "Sex"),
      textInput("new_bmi", "Test data BMI column (optional)", value = "BMI"),
      textInput("test_label", "Label for this test cohort", value = "Test"),
      actionButton("apply_btn", "Apply Clock to Test", class = "btn-success"),
      hr(),
      strong("Exports for Overlap Plot"),
      downloadButton("dl_overlap_svg", "Download Overlap as SVG"),
      downloadButton("dl_overlap_csv", "Download Overlap points (CSV)"),
      hr(),
      strong("Exports for ΔAge Tab"),
      downloadButton("dl_delta_csv", "Download ΔAge table (CSV)"),
      downloadButton("dl_stats_csv", "Download stats (CSV)")
    ),
    mainPanel(
      tabsetPanel(id = "tabs",
                  tabPanel("Overview",
                           verbatimTextOutput("metrics") %>% withSpinner(),
                           tags$hr(),
                           p("Train an elastic-net aging clock on your training file."),
                           p("Choose Raw, Within-sample ranks, or Autoscale (feature-wise z-scores)."),
                           p("Upload a test dataset to map onto the training population plot."),
                           tags$small(em("All test data are normalized with the SAME transform/parameters learned on training."))),
                  tabPanel("Train: Predicted vs Age",
                           plotlyOutput("plot_pred_age_train", height = 600) %>% withSpinner()),
                  tabPanel("Map Test on Training",
                           plotlyOutput("plot_pred_age_map", height = 620) %>% withSpinner()),
                  tabPanel("Test vs Train: Acceleration",
                           fluidRow(
                             column(7, plotlyOutput("delta_violin", height = 460) %>% withSpinner()),
                             column(5,
                                    h4("ΔAge summary & effect sizes"),
                                    verbatimTextOutput("delta_stats"),
                                    DTOutput("ancova_table") %>% withSpinner()
                             )
                           ),
                           tags$hr(),
                           plotlyOutput("ancova_scatter", height = 520) %>% withSpinner()
                  ),
                  tabPanel("Feature Importance",
                           fluidRow(
                             column(4, numericInput("imp_topn", "Top N to plot", value = 30, min = 5, step = 5)),
                             column(4, selectInput("imp_palette", "Palette", choices = c("RdBu","Viridis"), selected = "RdBu"))
                           ),
                           plotlyOutput("plot_importance", height = 600) %>% withSpinner(),
                           DTOutput("tbl_importance") %>% withSpinner()),
                  tabPanel("Volcano (Top vs Bottom Residuals)",
                           plotlyOutput("plot_volcano", height = 600) %>% withSpinner(),
                           DTOutput("tbl_volcano_sig") %>% withSpinner()),
                  tabPanel("Modifiers: Sex & BMI",
                           plotlyOutput("plot_sex_resid", height = 500) %>% withSpinner(),
                           plotlyOutput("plot_sex_delta", height = 500) %>% withSpinner(),
                           plotlyOutput("plot_bmi_resid", height = 500) %>% withSpinner()),
                  tabPanel("Screen Non-Clock Vars",
                           p("Screening BMI, Oxidative, Osmotic, Storage (if present) against Residual Age Acceleration (BH FDR)."),
                           DTOutput("tbl_screen") %>% withSpinner(),
                           uiOutput("screen_plots") %>% withSpinner())
      )
    )
  )
)

# -------- Server --------
server <- function(input, output, session){
  # --- Train ---
  train_df <- reactive({
    req(input$fit_btn)
    infile <- if (!is.null(input$train_file)) input$train_file$datapath else NULL
    isolate({
      if (!is.null(infile)) sanitize_names(readr::read_csv(infile, show_col_types = FALSE))
      else sanitize_names(readr::read_csv("13K.csv", show_col_types = FALSE))
    })
  })
  
  fit <- eventReactive(input$fit_btn, {
    df <- train_df()
    fit_clock(
      df = df,
      id_prefer  = input$train_id,
      age_prefer = input$train_age,
      sex_prefer = if (nzchar(input$train_sex)) input$train_sex else NULL,
      bmi_prefer = if (nzchar(input$train_bmi)) input$train_bmi else NULL,
      feature_start_index = input$feat_start,
      missing_pct_max = input$missing_thr,
      top_k_features = input$topk,
      transform = input$transform
    )
  })
  
  output$metrics <- renderPrint({
    f <- fit(); req(f)
    cat("Transform:", f$transform, "\n")
    cat("Features used:", length(f$features_used), "\n")
    cat("Best alpha:", round(f$best_alpha, 2), "\n")
    cat("Training MAE:", round(f$training_stats$mae, 2), "\n")
    cat("r:", round(f$training_stats$r, 3), " | R^2:", round(f$training_stats$r2, 3), "\n")
  })
  
  train_delta <- reactive({ f <- fit(); req(f); f$delta_tbl })
  
  # --- Apply to Test ---
  test_label <- reactive({ if (nzchar(input$test_label)) input$test_label else "Test" })
  
  test_pred <- eventReactive(input$apply_btn, {
    req(fit(), input$new_file)
    new_df <- sanitize_names(readr::read_csv(input$new_file$datapath, show_col_types = FALSE))
    out <- predict_new(
      new_df = new_df,
      fit = fit(),
      id_prefer  = input$new_id,
      age_prefer = if (nzchar(input$new_age)) input$new_age else NULL,
      sex_prefer = if (nzchar(input$new_sex)) input$new_sex else NULL,
      bmi_prefer = if (nzchar(input$new_bmi)) input$new_bmi else NULL,
      feature_start_index = input$feat_start
    )
    out$Cohort <- test_label()
    out
  })
  
  # --- Importance table/plot (unchanged) ---
  output$tbl_importance <- renderDT({
    f <- fit(); req(f)
    datatable(f$importance, options = list(pageLength = 20, scrollX = TRUE))
  })
  output$plot_importance <- renderPlotly({
    f <- fit(); req(f)
    imp <- f$importance
    validate(need(nrow(imp) > 0, "No non-zero coefficients to plot."))
    topn <- max(1, min(nrow(imp), as.integer(input$imp_topn)))
    dd <- imp %>% slice_head(n = topn) %>% arrange(Coefficient)
    colorscale <- if (identical(input$imp_palette, "Viridis")) "Viridis" else "RdBu"
    plot_ly(
      data = dd,
      x = ~Coefficient,
      y = ~reorder(Feature, Coefficient),
      type = "bar", orientation = "h",
      marker = list(color = dd$Coefficient, colorscale = colorscale, showscale = TRUE),
      hovertemplate = "<b>%{y}</b><br>Coefficient: %{x:.4f}<extra></extra>"
    ) %>% layout(title = paste0("Feature Importance (Top ", topn, ")"),
                 xaxis = list(title = "Elastic Net Coefficient"), yaxis = list(title = ""))
  })
  
  # -------- PLOTS: Predicted vs Age (training) --------
  output$plot_pred_age_train <- renderPlotly({
    d <- train_delta(); req(d)
    # bound for view; keep points beyond range
    p <- ggplot(d, aes(Age, Predicted_Age, color = Residual_AgeAccel)) +
      geom_point(size = 1.8, alpha = 0.8) +
      scale_color_distiller(palette = "RdBu") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#b30000") +
      coord_equal() +
      coord_cartesian(xlim = c(0,100), ylim = c(0,100), expand = FALSE) +
      theme_minimal(base_size = 13) +
      labs(title = sprintf("Predicted vs Chronological Age (r = %.3f, R² = %.3f)", fit()$training_stats$r, fit()$training_stats$r2),
           x = "Chronological Age", y = "Predicted Age", color = "Residual")
    ggplotly(p, tooltip = c("x","y","colour"))
  })
  
  # -------- Overlap: Map Test on Training --------
  overlap_df <- reactive({
    req(train_delta())
    dtrain <- train_delta() %>% mutate(Source = "Train", Cohort = "Train")
    dtest  <- test_pred()
    if (is.null(dtest)) return(dtrain)
    dtest  <- dtest %>% mutate(Source = "Test")
    bind_rows(dtrain, dtest)
  })
  
  output$plot_pred_age_map <- renderPlotly({
    d <- overlap_df(); req(d)
    # background = training grey; foreground = test color
    p <- ggplot() +
      geom_point(data = d %>% filter(Source == "Train"),
                 aes(Age, Predicted_Age),
                 color = scales::alpha("grey40", 0.30), size = 1.2, shape = 16) +
      geom_point(data = d %>% filter(Source == "Test"),
                 aes(Age, Predicted_Age),
                 color = "#0b7285", fill = "#0b7285", shape = 21, size = 2.6, alpha = 0.95, stroke = 0) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#b30000") +
      coord_equal() +
      coord_cartesian(xlim = c(0,100), ylim = c(0,100), expand = FALSE) +
      theme_minimal(base_size = 13) +
      labs(title = paste0("Mapping: ", unique(d$Cohort[d$Source=="Test"]), " on Training"),
           x = "Chronological Age", y = "Predicted Age")
    ggplotly(p, tooltip = c("x","y"))
  })
  
  # -------- ΔAge comparison + stats --------
  delta_table <- reactive({
    req(overlap_df())
    d <- overlap_df()
    d %>% transmute(ID, Source, Cohort, Age, Predicted_Age, Delta_Age = Predicted_Age - Age)
  })
  
  output$delta_violin <- renderPlotly({
    dd <- delta_table(); req(dd)
    plot <- ggplot(dd, aes(Source, Delta_Age, fill = Source)) +
      geom_violin(alpha = 0.6, width = 0.9, color = NA, trim = TRUE) +
      geom_boxplot(width = 0.18, outlier.shape = NA, color = "black") +
      scale_fill_manual(values = c(Train = "#5c7cfa", Test = "#fa5252")) +
      theme_minimal(base_size = 13) +
      labs(title = "ΔAge (Predicted − Chronological): Train vs Test",
           x = "", y = "ΔAge (years)") +
      theme(legend.position = "none")
    ggplotly(plot, tooltip = c("x","y","fill"))
  })
  
  output$delta_stats <- renderPrint({
    dd <- delta_table(); req(dd)
    tr <- dd$Delta_Age[dd$Source=="Train"]
    te <- dd$Delta_Age[dd$Source=="Test"]
    cat("Counts: Train =", sum(is.finite(tr)), " Test =", sum(is.finite(te)), "\n\n")
    cat("T-test (Welch):\n"); print(try(t.test(tr, te), silent = TRUE)); cat("\n")
    cat("Wilcoxon (Mann–Whitney):\n"); print(try(wilcox.test(tr, te), silent = TRUE)); cat("\n")
    cd <- cliffs_delta(tr, te)
    cat(sprintf("Cliff's delta: %.3f  (%s)\n", cd$delta, cd$magnitude))
    cat("\nMeans (±SD):  Train =", sprintf("%.2f ± %.2f", mean(tr, na.rm=TRUE), sd(tr, na.rm=TRUE)),
        " | Test =", sprintf("%.2f ± %.2f", mean(te, na.rm=TRUE), sd(te, na.rm=TRUE)), "\n")
  })
  
  # ANCOVA: Predicted ~ Age * Group (Train vs Test)
  ancova_df <- reactive({
    d <- overlap_df(); req(d)
    d %>% mutate(Group = factor(Source, levels = c("Train","Test")))
  })
  
  output$ancova_table <- renderDT({
    d <- ancova_df(); req(d)
    fit_lm <- try(lm(Predicted_Age ~ Age * Group, data = d), silent = TRUE)
    if (inherits(fit_lm, "try-error")) return(datatable(tibble(note="ANCOVA failed")))
    sm <- summary(fit_lm)$coefficients %>% as.data.frame() %>% tibble::rownames_to_column("Term")
    # compact slope/intercept by group
    # Predicted = (b0 + bG*I[Test]) + (b1 + bInt*I[Test]) * Age
    b <- coef(fit_lm)
    int_train <- b["(Intercept)"]; slope_train <- b["Age"]
    int_test  <- int_train + ifelse("GroupTest" %in% names(b), b["GroupTest"], 0)
    slope_test<- slope_train + ifelse("Age:GroupTest" %in% names(b), b["Age:GroupTest"], 0)
    compact <- tibble(
      Group = c("Train","Test"),
      Intercept = c(int_train, int_test),
      Slope = c(slope_train, slope_test)
    )
    datatable(compact, options = list(dom = 't', pageLength = 5), rownames = FALSE)
  })
  
  output$ancova_scatter <- renderPlotly({
    d <- ancova_df(); req(d)
    # fit lines by group
    fit_lm <- try(lm(Predicted_Age ~ Age * Group, data = d), silent = TRUE)
    rngx <- c(0,100)
    new_train <- data.frame(Age = rngx, Group = factor("Train", levels = c("Train","Test")))
    new_test  <- data.frame(Age = rngx, Group = factor("Test",  levels = c("Train","Test")))
    y_train <- if (inherits(fit_lm,"try-error")) rngx else predict(fit_lm, new_train)
    y_test  <- if (inherits(fit_lm,"try-error")) rngx else predict(fit_lm, new_test)
    
    p <- ggplot(d, aes(Age, Predicted_Age, color = Group)) +
      geom_point(alpha = 0.7, size = 1.8) +
      geom_line(data = data.frame(Age=rngx, Predicted_Age=y_train, Group="Train"),
                linewidth = 1) +
      geom_line(data = data.frame(Age=rngx, Predicted_Age=y_test, Group="Test"),
                linewidth = 1) +
      scale_color_manual(values = c(Train="#5c7cfa", Test="#fa5252")) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#b30000") +
      coord_equal() + coord_cartesian(xlim=c(0,100), ylim=c(0,100), expand = FALSE) +
      theme_minimal(base_size = 13) +
      labs(title = "ANCOVA: Predicted ~ Age × Group", x = "Chronological Age", y = "Predicted Age", color = "")
    ggplotly(p, tooltip = c("x","y","colour"))
  })
  
  # -------- Volcano (extra defensive) [unchanged logic] --------
  volcano_react <- reactive({
    f <- fit(); req(f)
    df <- train_df()
    validate(need(input$feat_start <= ncol(df), "Feature start index exceeds number of columns."))
    validate(need(length(f$features_used) > 0, "Model has no selected features to test."))
    feature_cols <- names(df)[input$feat_start:ncol(df)]
    id_resolved  <- find_col(df, prefer = input$train_id,
                             candidates = c("Subject","Subject.ID","SubjectID","ID","Sample","Sample.ID"),
                             index_fallback = 1)
    feat_tbl <- df %>% mutate(ID = norm_id(.data[[id_resolved]])) %>% select(ID, all_of(feature_cols))
    common_feats <- intersect(f$features_used, names(feat_tbl))
    validate(need(length(common_feats) > 1, "Volcano requires at least 2 features present in the training file."))
    feat_tbl <- feat_tbl %>% select(ID, all_of(common_feats))
    med <- f$train_medians[1, common_feats, drop = TRUE]
    for (nm in common_feats) { na_idx <- is.na(feat_tbl[[nm]]); if (any(na_idx)) feat_tbl[[nm]][na_idx] <- med[[nm]] }
    X_use <- switch(f$transform,
                    raw       = feat_tbl %>% select(-ID),
                    ranks     = rank_transform(feat_tbl %>% select(-ID)),
                    autoscale = autoscale_cols(feat_tbl %>% select(-ID),
                                               means = f$autoscale_means,
                                               sds   = f$autoscale_sds)$Z)
    dat <- X_use %>% mutate(ID = feat_tbl$ID) %>%
      inner_join(train_delta() %>% select(ID, Residual_AgeAccel), by = "ID") %>%
      arrange(desc(Residual_AgeAccel))
    n <- nrow(dat); validate(need(n >= 40, "Not enough samples for volcano (need ≥ 40)."))
    group_size <- min(1000, max(50, floor(0.10 * n))); validate(need(group_size*2 <= n, "Groups too small for volcano."))
    top_idx <- 1:group_size; bot_idx <- (n - group_size + 1):n
    feats   <- setdiff(names(dat), c("ID","Residual_AgeAccel")); validate(need(length(feats) > 1, "No features available for volcano."))
    out <- lapply(feats, function(v){
      xv <- safe_num(dat[[v]]); xt <- xv[top_idx]; xb <- xv[bot_idx]
      if (sum(is.finite(xt)) < 2 || sum(is.finite(xb)) < 2) c(log2FC = NA_real_, pval = NA_real_) else {
        fc <- mean(xt, na.rm = TRUE) - mean(xb, na.rm = TRUE)
        p  <- tryCatch(t.test(xt, xb, var.equal = FALSE)$p.value, error = function(e) NA_real_)
        c(log2FC = as.numeric(fc), pval = as.numeric(p))
      }
    })
    res <- as.data.frame(do.call(rbind, out)); res$Feature <- feats
    res$log2FC <- as.numeric(res$log2FC); res$pval <- as.numeric(res$pval)
    validate(need(any(is.finite(res$log2FC) | is.finite(res$pval)), "Volcano statistics are all NA."))
    res <- res %>% mutate(
      pval = ifelse(is.finite(pval), pval, NA_real_),
      padj = p.adjust(replace_na(pval, 1), method = "BH"),
      neglog10padj = -log10(pmax(padj, .Machine$double.eps)),
      Significant = if_else(is.finite(neglog10padj) & abs(coalesce(log2FC, 0)) >= 0.25 & padj < 0.05, "Yes", "No")
    ) %>% select(Feature, log2FC, pval, padj, neglog10padj, Significant)
    res
  })
  
  output$plot_volcano <- renderPlotly({
    volcano <- volcano_react(); req(volcano, nrow(volcano) > 0)
    plot_ly(
      volcano, x = ~log2FC, y = ~neglog10padj, type = "scatter", mode = "markers",
      color = ~Significant, colors = c("No"="lightgrey","Yes"="firebrick"),
      text = ~paste0("Feature: ", Feature,
                     ifelse(is.finite(log2FC), paste0("<br>Δmean: ", round(log2FC,3)), ""),
                     ifelse(is.finite(padj), paste0("<br>FDR: ", signif(padj,3)), "")),
      hoverinfo = "text"
    ) %>% layout(title = "Volcano: Top vs Bottom by Residual Age Acceleration",
                 xaxis = list(title = "Difference of means (top residuals - bottom)"),
                 yaxis = list(title = "-log10(FDR)"))
  })
  output$tbl_volcano_sig <- renderDT({
    volcano <- volcano_react(); req(volcano)
    sig <- volcano %>% filter(Significant == "Yes" & is.finite(padj)) %>% arrange(padj, desc(abs(log2FC)))
    datatable(sig, options = list(pageLength = 15, scrollX = TRUE))
  })
  
  # ΔAge by Sex (training)
  output$sex_present_note <- renderUI({
    dtrain <- train_delta(); req(dtrain)
    if (all(is.na(dtrain$Sex))) tags$em("Sex not available in training data.")
  })
  output$plot_delta_sex <- renderPlotly({
    dtrain <- train_delta(); req(dtrain); req(!all(is.na(dtrain$Sex)))
    plot_ly(dtrain, y = ~Delta_Age,
            color = ~factor(Sex, labels = c("M","F")),
            type="box", boxpoints="all", jitter=0.3,
            text = ~paste("ID:", ID, "<br>ΔAge:", round(Delta_Age,2))) %>%
      layout(title = "ΔAge by Sex (training)", yaxis = list(title="ΔAge"))
  })
  
  # Sex & BMI modifiers (training)
  output$plot_sex_resid <- renderPlotly({
    d <- train_delta(); req(d); req(!all(is.na(d$Sex)))
    df_sex <- d %>% mutate(Sex_lbl = factor(ifelse(Sex==1,"F","M"), levels=c("M","F"))) %>%
      filter(!is.na(Sex_lbl), is.finite(Residual_AgeAccel), is.finite(Delta_Age))
    t_res <- try(suppressWarnings(t.test(Residual_AgeAccel ~ Sex_lbl, data = df_sex)), silent = TRUE)
    w_res <- try(suppressWarnings(wilcox.test(Residual_AgeAccel ~ Sex_lbl, data = df_sex)), silent = TRUE)
    p_t <- if (inherits(t_res,"try-error")) NA_real_ else t_res$p.value
    p_w <- if (inherits(w_res,"try-error")) NA_real_ else w_res$p.value
    plot_ly(df_sex, x = ~Sex_lbl, y = ~Residual_AgeAccel,
            type="box", boxpoints="all", jitter=0.35,
            text=~paste0("ID: ", ID, "<br>Residual: ", signif(Residual_AgeAccel,4))) %>%
      layout(title = paste0("Residual by Sex: t p=", signif(p_t,3), ", Wilcoxon p=", signif(p_w,3)),
             xaxis=list(title="Sex"), yaxis=list(title="Residual Age Acceleration"))
  })
  output$plot_sex_delta <- renderPlotly({
    d <- train_delta(); req(d); req(!all(is.na(d$Sex)))
    df_sex <- d %>% mutate(Sex_lbl = factor(ifelse(Sex==1,"F","M"), levels=c("M","F"))) %>%
      filter(!is.na(Sex_lbl), is.finite(Residual_AgeAccel), is.finite(Delta_Age))
    t_del <- try(suppressWarnings(t.test(Delta_Age ~ Sex_lbl, data = df_sex)), silent = TRUE)
    w_del <- try(suppressWarnings(wilcox.test(Delta_Age ~ Sex_lbl, data = df_sex)), silent = TRUE)
    p_t <- if (inherits(t_del,"try-error")) NA_real_ else t_del$p.value
    p_w <- if (inherits(wilcox.test(Delta_Age ~ Sex_lbl, data = df_sex), "try-error")) NA_real_ else w_del$p.value
    plot_ly(df_sex, x = ~Sex_lbl, y = ~Delta_Age,
            type="box", boxpoints="all", jitter=0.35,
            text=~paste0("ID: ", ID, "<br>ΔAge: ", signif(Delta_Age,4))) %>%
      layout(title = paste0("ΔAge by Sex: t p=", signif(p_t,3), ", Wilcoxon p=", signif(p_w,3)),
             xaxis=list(title="Sex"), yaxis=list(title="ΔAge (Predicted - Chronological)"))
  })
  output$plot_bmi_resid <- renderPlotly({
    d <- train_delta(); req(d); req("BMI" %in% names(d), any(is.finite(d$BMI)))
    assoc_df <- d %>% filter(is.finite(BMI), is.finite(Residual_AgeAccel))
    fitlm <- lm(Residual_AgeAccel ~ BMI, data = assoc_df)
    xr <- range(assoc_df$BMI, na.rm = TRUE); xseq <- seq(xr[1], xr[2], length.out = 100)
    yhat <- predict(fitlm, newdata = data.frame(BMI = xseq))
    s <- suppressWarnings(cor.test(assoc_df$BMI, assoc_df$Residual_AgeAccel, method = "spearman"))
    rho <- unname(s$estimate); pval <- s$p.value
    plot_ly(assoc_df, x = ~BMI, y = ~Residual_AgeAccel, type="scatter", mode="markers",
            text=~paste0("ID: ", ID, "<br>BMI: ", signif(BMI,4),
                         "<br>Residual: ", signif(Residual_AgeAccel,4))) %>%
      add_lines(data = data.frame(x=xseq,y=yhat), x=~x, y=~y,
                inherit=FALSE, showlegend=FALSE) %>%
      layout(title = paste0("Residual vs BMI (Spearman ρ=", round(rho,3), ", p=", signif(pval,3), ")"),
             xaxis=list(title="BMI"), yaxis=list(title="Residual Age Acceleration"))
  })
  
  # -------- Screen Non-Clock Vars (unchanged) --------
  screen_df <- reactive({
    f <- fit(); req(f); df <- train_df()
    cand <- c("BMI","Oxidative","Osmotic","Storage")
    cand_exist <- intersect(cand, names(df))
    if (!length(cand_exist)) return(NULL)
    id_resolved <- find_col(df, prefer = input$train_id,
                            candidates = c("Subject","Subject.ID","SubjectID","ID","Sample","Sample.ID"),
                            index_fallback = 1)
    assoc_df <- train_delta() %>%
      select(ID, Age, Sex, BMI, Predicted_Age, Delta_Age, Residual_AgeAccel) %>%
      left_join(df %>% mutate(ID = norm_id(.data[[id_resolved]])) %>%
                  select(ID, any_of(cand_exist)), by = "ID") %>%
      mutate(across(any_of(cand_exist), safe_num))
    present_ok <- cand_exist[vapply(cand_exist, function(v) sum(is.finite(assoc_df[[v]])) >= 3, logical(1))]
    if (!length(present_ok)) return(NULL)
    safe_spearman <- function(x, y){
      ok <- is.finite(x) & is.finite(y)
      if (sum(ok) < 3) return(c(rho = NA_real_, p = NA_real_))
      out <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
      c(rho = unname(out$estimate), p = out$p.value)
    }
    rows <- lapply(present_ok, function(v){
      sp <- safe_spearman(assoc_df[[v]], assoc_df$Residual_AgeAccel)
      plm <- try(lm(Residual_AgeAccel ~ assoc_df[[v]]), silent = TRUE)
      p_lm <- if (inherits(plm,"try-error")) NA_real_ else summary(plm)$coefficients[2,4]
      tibble(variable = v, spearman_rho = sp["rho"], spearman_p = sp["p"], lm_p = p_lm)
    })
    res <- bind_rows(rows) %>%
      mutate(fdr_spear = p.adjust(as.numeric(spearman_p), method = "BH"),
             fdr_lm    = p.adjust(as.numeric(lm_p),       method = "BH"))
    list(stats = res, data = assoc_df)
  })
  output$tbl_screen <- renderDT({
    s <- screen_df()
    if (is.null(s)) return(datatable(tibble(note="No candidate vars available.")))
    datatable(s$stats, options = list(pageLength = 15, scrollX = TRUE))
  })
  output$screen_plots <- renderUI({
    s <- screen_df(); if (is.null(s)) return(NULL)
    stats <- s$stats; dat <- s$data
    sig <- stats %>% filter((!is.na(fdr_spear) & fdr_spear < 0.05) | (!is.na(fdr_lm) & fdr_lm < 0.05)) %>% pull(variable)
    if (!length(sig)) return(tags$em("No significant associations after BH correction."))
    mkid <- function(v) paste0("plt_screen_", make.names(v))
    lapply(sig, function(v){
      out_id <- mkid(v)
      output[[out_id]] <- renderPlotly({
        ok <- is.finite(dat[[v]]) & is.finite(dat$Residual_AgeAccel); req(sum(ok) >= 3)
        fit_lm <- lm(Residual_AgeAccel ~ get(v), data = dat[ok,])
        xr <- range(dat[[v]][ok], na.rm = TRUE); xseq <- seq(xr[1], xr[2], length.out = 100)
        yhat <- predict(fit_lm, newdata = setNames(data.frame(xseq), v))
        s2 <- suppressWarnings(cor.test(dat[[v]][ok], dat$Residual_AgeAccel[ok], method = "spearman"))
        rho <- unname(s2$estimate); pval <- s2$p.value
        plot_ly(dat[ok,], x = ~get(v), y = ~Residual_AgeAccel, type="scatter", mode="markers",
                text=~paste0("ID: ", ID, "<br>", v, ": ", signif(get(v),4),
                             "<br>Residual: ", signif(Residual_AgeAccel,4))) %>%
          add_lines(data = data.frame(x=xseq,y=yhat), x=~x, y=~y, inherit=FALSE, showlegend=FALSE) %>%
          layout(title = paste0("Residual vs ", v, " (Spearman ρ=", round(rho,3), ", p=", signif(pval,3), ")"),
                 xaxis=list(title=v), yaxis=list(title="Residual Age Acceleration"))
      })
      tagList(h4(v), plotlyOutput(out_id, height = 480) %>% withSpinner())
    }) |> do.call(what = tagList)
  })
  
  # -------- Downloads --------
  # Overlap SVG (Train grey cloud + Test points)
  output$dl_overlap_svg <- downloadHandler(
    filename = function() paste0("Overlap_", test_label(), "_vs_Training.svg"),
    content = function(file){
      d <- overlap_df(); req(d)
      p <- ggplot() +
        geom_point(data = d %>% filter(Source=="Train"),
                   aes(Age, Predicted_Age),
                   color = scales::alpha("grey40", 0.30), size = 1.2, shape = 16) +
        geom_point(data = d %>% filter(Source=="Test"),
                   aes(Age, Predicted_Age),
                   color = "#0b7285", fill = "#0b7285", shape = 21, size = 2.6, alpha = 0.95, stroke = 0) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#b30000", linewidth = 0.8) +
        coord_equal() + coord_cartesian(xlim = c(0,100), ylim = c(0,100), expand = FALSE) +
        theme_minimal(base_size = 13) +
        labs(title = paste0("Mapping: ", test_label(), " on Training"),
             x = "Chronological Age", y = "Predicted Age")
      ggsave(file, p, width = 12, height = 5.2, device = "svg")
    }
  )
  
  # Overlap CSV (points)
  output$dl_overlap_csv <- downloadHandler(
    filename = function() paste0("Overlap_Points_", test_label(), "_vs_Training.csv"),
    content = function(file){
      d <- overlap_df(); req(d)
      write_csv(d %>% select(ID, Source, Cohort, Age, Predicted_Age, Delta_Age = Predicted_Age - Age), file)
    }
  )
  
  # ΔAge full table
  output$dl_delta_csv <- downloadHandler(
    filename = function() paste0("DeltaAge_Table_", test_label(), "_vs_Training.csv"),
    content = function(file){
      write_csv(delta_table(), file)
    }
  )
  
  # Stats CSV
  output$dl_stats_csv <- downloadHandler(
    filename = function() paste0("DeltaAge_Stats_", test_label(), "_vs_Training.csv"),
    content = function(file){
      dd <- delta_table(); req(dd)
      tr <- dd$Delta_Age[dd$Source=="Train"]; te <- dd$Delta_Age[dd$Source=="Test"]
      t_out <- try(tidy_t <- broom::tidy(t.test(tr, te)), silent = TRUE)
      w_out <- try(tidy_w <- broom::tidy(wilcox.test(tr, te)), silent = TRUE)
      cd <- cliffs_delta(tr, te)
      out <- tibble(
        metric = c("t_p","t_stat","t_df","wilcox_p","cliffs_delta","cliffs_mag",
                   "mean_train","sd_train","n_train","mean_test","sd_test","n_test"),
        value  = c(if (exists("tidy_t")) tidy_t$p.value else NA,
                   if (exists("tidy_t")) tidy_t$statistic else NA,
                   if (exists("tidy_t")) tidy_t$parameter else NA,
                   if (exists("tidy_w")) tidy_w$p.value else NA,
                   cd$delta, cd$magnitude,
                   mean(tr, na.rm=TRUE), sd(tr, na.rm=TRUE), sum(is.finite(tr)),
                   mean(te, na.rm=TRUE), sd(te, na.rm=TRUE), sum(is.finite(te)))
      )
      readr::write_csv(out, file)
    }
  )
}

shinyApp(ui, server)
