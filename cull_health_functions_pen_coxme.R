plot_num_culls <- function(meta_tbl){
  dat <- meta_tbl
  plt <- data_frame(trt = c("Frontier", "Control"),
                    total = c(dat[dat$factor == "treatmentFrontier", ]$`total-fro`, dat[dat$factor == "treatmentFrontier", ]$`total-con`),
                    cull = c(dat[dat$factor == "treatmentFrontier", ]$`n-fro`, dat[dat$factor == "treatmentFrontier", ]$`n-con`))

  bar.count <- ggplot(plt) +
    geom_bar(aes(x = trt, y = total), stat = "identity", fill = "#152238")+
    geom_bar(aes(x = trt, y = cull, fill = trt), stat = "identity", fill = c("#f768a1", "#969696"))+
    theme_classic()+
    labs(x = "Treatment",
         y = "Total #\nof Cows")+
    theme(plot.margin = unit(c(1,12,1,1), "cm"),
          axis.title = element_text(face = "bold", size = 9),
          axis.text.x = element_text(face = "bold", size = 7))
  return(bar.count)
}

baseline_info <- function(milk_df){
  summarise_cols <- c("my", "ecm", "fat_perc", "prot_perc")
  cols <- names(milk_df)
  sum.c <- intersect(summarise_cols, cols)
  
  bl_vals <- milk_df %>%
    mutate(treatment = ifelse(treatment == "Galaxis", "Frontier", treatment)) %>%
    filter(treatment == "Control") %>%
    group_by(date) %>%
    summarise(across(sum.c, ~mean(., na.rm = T))) %>%
    ungroup() %>%
    summarise(across(sum.c, ~mean(., na.rm = T), .names = '{col}_mean'),
              across(sum.c, ~sd(., na.rm = T), .names = '{col}_sd'))
  
  demo_bl <- milk_df %>%
    mutate(treatment = ifelse(treatment == "Galaxis", "Frontier", treatment)) %>%
    group_by(treatment) %>%
    filter(day_trial == min(day_trial), !is.na(treatment)) %>%
    ungroup() %>% group_by(treatment) %>%
    summarise(across(c("dim", "lact"), ~mean(., na.rm = T), .names = '{col}_mean'),
              across(c("dim", "lact"), ~sd(., na.rm = T), .names = '{col}_sd'))
  
  bl_tbl <- data.frame(matrix(ncol = length(sum.c), nrow = 1))
  names(bl_tbl) <- sum.c
  
  for(i in sum.c){
    tmp <- bl_vals[,grep(i, names(bl_vals))]
    bl_tbl[nrow(bl_tbl), i] <- paste(round(as.double(tmp[1,grep("_mean", names(tmp))]),2), "+/-", round(as.double(tmp[1,grep("_sd", names(tmp))]),2))
  }
  
  bl_tbl <- bl_tbl %>% 
    mutate(fro_dim = round(demo_bl %>% filter(treatment == "Frontier") %>% pull(dim_mean)),
           con_dim = round(demo_bl %>% filter(treatment == "Control") %>% pull(dim_mean)),
           fro_lact = round(demo_bl %>% filter(treatment == "Frontier") %>% pull(lact_mean), 2),
           con_lact = round(demo_bl %>% filter(treatment == "Control") %>% pull(lact_mean), 2))
  
  return(bl_tbl)
}

cull_baseline <- function(processed.df){
  cr.df <- processed.df %>%
    filter(Event %in% c("SOLD", "DIED"), treatment == "Control") %>%
    group_by(month = lubridate::floor_date(date, 'month')) %>%
    summarise(num_culls = n()) %>%
    right_join(processed.df %>%
                 group_by(month = lubridate::floor_date(date, 'month')) %>%
                 distinct(date) %>%
                 summarise(days = n()) %>%
                 filter(days >= 28), by = "month")%>%
    left_join(processed.df %>%
                filter(treatment == "Control") %>%
                group_by(month = lubridate::floor_date(date, 'month')) %>%
                distinct(cowid, month) %>%
                summarise(total_cows = n()), by = "month") %>%
    mutate(cull_rate = (num_culls/total_cows)*100) %>%
    ungroup() 
  
  return.df <- tibble(cull_rate = paste0(round(mean(cr.df$cull_rate, na.rm = T), 2), " +/- ", round(sd(cr.df$cull_rate, na.rm = T), 2)))
  return(return.df)
}

meta_analysis_info <- function(model, df, post_trial = FALSE) {
  
  # ---------- helper: build empty tibble ----------
  make_HR_table <- function(include_trial_weeks = TRUE) {
    base_cols <- tibble::tibble(
      factor          = character(),
      coefficient     = numeric(),  # log(HR)
      reduction       = numeric(),  # exp(coef) - 1
      `p-val`         = numeric(),
      `n-fro`         = numeric(),
      `total-fro`     = numeric(),
      fro_rate        = numeric(),
      `n-con`         = numeric(),
      `total-con`     = numeric(),
      con_rate        = numeric(),
      actual_reduction = numeric(),
      se              = numeric(),  # SE of log(HR)
      mean            = numeric(),  # HR = exp(coef)
      lower           = numeric(),  # lower CI for HR
      upper           = numeric()   # upper CI for HR
    )
    
    if (include_trial_weeks) {
      base_cols$trial_weeks <- numeric()
      # Reorder trial_weeks before se/mean/lower/upper if you care
      base_cols <- base_cols[, c(
        "factor", "coefficient", "reduction", "p-val",
        "n-fro", "total-fro", "fro_rate",
        "n-con", "total-con", "con_rate",
        "actual_reduction", "trial_weeks",
        "se", "mean", "lower", "upper"
      )]
    }
    
    base_cols
  }
  
  # ---------- extract coefficient matrix generically ----------
  sum_obj <- summary(model)
  
  if (!is.null(sum_obj$coefficients)) {
    coef_mat <- sum_obj$coefficients
  } else if (!is.null(sum_obj$coef)) {
    coef_mat <- sum_obj$coef
  } else {
    stop("Could not find coefficient matrix in summary(model). ",
         "Model classes: ", paste(class(model), collapse = ", "))
  }
  
  # standardize column selection: beta (log(HR)), se, p
  cn <- colnames(coef_mat)
  
  coef_col <- which(cn %in% c("coef", "Estimate", "estimate"))
  if (length(coef_col) != 1L) {
    stop("Unable to uniquely identify coefficient column in coef_mat.")
  }
  
  se_col <- which(cn %in% c("se(coef)", "Std. Error", "se", "Std.Error"))
  if (length(se_col) != 1L) {
    stop("Unable to uniquely identify SE column in coef_mat.")
  }
  
  p_col <- which(cn %in% c("Pr(>|z|)", "p", "p-value", "p.value"))
  if (length(p_col) != 1L) {
    stop("Unable to uniquely identify p-value column in coef_mat.")
  }
  
  # ---------- counts used for all rows ----------
  n_fro <- df %>%
    dplyr::filter(treatment == "Frontier", evnt == TRUE) %>%
    dplyr::ungroup() %>%
    dplyr::tally() %>%
    dplyr::pull(n)
  
  t_fro <- df %>%
    dplyr::filter(treatment == "Frontier") %>%
    dplyr::ungroup() %>%
    dplyr::tally() %>%
    dplyr::pull(n)
  
  n_con <- df %>%
    dplyr::filter(treatment == "Control", evnt == TRUE) %>%
    dplyr::ungroup() %>%
    dplyr::tally() %>%
    dplyr::pull(n)
  
  t_con <- df %>%
    dplyr::filter(treatment == "Control") %>%
    dplyr::ungroup() %>%
    dplyr::tally() %>%
    dplyr::pull(n)
  
  fro_rate <- if (!is.na(n_fro) && !is.na(t_fro) && t_fro > 0) {
    round((n_fro / t_fro) * 100, 2)
  } else NA_real_
  
  con_rate <- if (!is.na(n_con) && !is.na(t_con) && t_con > 0) {
    round((n_con / t_con) * 100, 2)
  } else NA_real_
  
  actual_reduction <- if (!is.na(fro_rate) && !is.na(con_rate) && con_rate != 0) {
    round(((fro_rate - con_rate) / con_rate) * 100, 2)
  } else NA_real_
  
  # ---------- base table ----------
  HR.table <- make_HR_table(include_trial_weeks = !post_trial)
  
  # trial duration in weeks (only used in non-post_trial)
  trial_weeks_val <- ceiling(max(unique(df$day_cow), na.rm = TRUE) / 7)
  
  # ---------- fill rows ----------
  for (f in seq_len(nrow(coef_mat))) {
    beta <- coef_mat[f, coef_col]           # log(HR)
    se   <- coef_mat[f, se_col]
    p    <- coef_mat[f, p_col]
    HR   <- exp(beta)
    
    lower <- exp(beta - 1.96 * se)
    upper <- exp(beta + 1.96 * se)
    
    new_row <- tibble::tibble(
      factor          = rownames(coef_mat)[f],
      coefficient     = round(beta, 4),
      reduction       = round(HR - 1, 4),
      `p-val`         = round(p, 4),
      `n-fro`         = n_fro,
      `total-fro`     = t_fro,
      fro_rate        = fro_rate,
      `n-con`         = n_con,
      `total-con`     = t_con,
      con_rate        = con_rate,
      actual_reduction = actual_reduction,
      se              = round(se, 4),
      mean            = round(HR, 4),
      lower           = round(lower, 4),
      upper           = round(upper, 4)
    )
    
    if (!post_trial) {
      new_row$trial_weeks <- trial_weeks_val
      # reorder to match column order
      new_row <- new_row[, names(HR.table)]
    }
    
    HR.table <- dplyr::bind_rows(HR.table, new_row)
  }
  
  return(HR.table)
}


culled_demo <- function(data){
  if("post_cow" %in% names(data)){
    return.df <- data %>%
      filter(evnt == T) %>%
      group_by(treatment) %>%
      summarize(lact = paste0(round(mean(lact, na.rm = T), 2), " +/- ", round(sd(lact, na.rm = T), 2)),
                dim = paste0(round(mean(dim, na.rm = T)), " +/- ", round(sd(dim, na.rm = T)), "    (", round(median(dim, na.rm = T)), ")"),
                post_cow = paste0(round(mean(post_cow, na.rm = T)), " +/- ", round(sd(post_cow, na.rm = T))))
  }else{
    return.df <- data %>%
      filter(evnt == T) %>%
      group_by(treatment) %>%
      summarize(lact = paste0(round(mean(lact, na.rm = T), 2), " +/- ", round(sd(lact, na.rm = T), 2)),
                dim = paste0(round(mean(dim, na.rm = T)), " +/- ", round(sd(dim, na.rm = T)), "    (", round(median(dim, na.rm = T)), ")"),
                day_cow = paste0(round(mean(day_cow, na.rm = T)), " +/- ", round(sd(day_cow, na.rm = T))))
  }
  
  return(return.df)
}

surv_stats <- function(plots, tbl, event){
  
  # BUILD PLOT AND GET DATA ABOUT WHERE THE '+' ARE # 
  build <- ggplot_build(plots)$data[[4]]
  
  # GET LAST TIME FOR CONTROL #
  control_perc = build %>%
    filter(colour == "gray") %>%
    summarise(mean = mean(y, na.rm = T)) %>%
    pull(mean) 
  
  # GET LAST TIME FOR TREATMENT #
  gal_perc = build %>%
    filter(colour == "hotpink") %>%
    summarise(mean = mean(y, na.rm = T)) %>%
    pull(mean) 
  
  # GET DIFF
  diff = gal_perc - control_perc
  
  # GET % REDUCTION #
  prev_red = ((1 - gal_perc) - (1 - control_perc))/(1 - control_perc)
  
  # FILL IN TABLE #
  tbl[nrow(tbl) + 1, "event"] = event
  tbl[nrow(tbl), "Fro_prev"] = 1 - round(gal_perc, 4)
  tbl[nrow(tbl), "Con_prev"] = 1 - round(control_perc, 4)
  tbl[nrow(tbl), "surv_diff"] = round(diff, 4)
  tbl[nrow(tbl), "prevalence_reduction"] = round(prev_red, 4)
  
  # RETURN TABLE #
  return(tbl)
}

coef_table <- function(model, table, QC_df, event) {
  # GET NUMBER OF COWS THAT ARE IN EACH TRT GROUP ----
  total_fro <- QC_df %>%
    dplyr::filter(treatment == "Frontier") %>%
    dplyr::ungroup() %>%
    dplyr::tally() %>%
    dplyr::pull(n)
  
  total_con <- QC_df %>%
    dplyr::filter(treatment == "Control") %>%
    dplyr::ungroup() %>%
    dplyr::tally() %>%
    dplyr::pull(n)
  
  # GET SUMMARY STATS ----
  sum_obj <- summary(model)
  
  # Extract coefficient matrix in a way that works for both coxph and coxme
  if (!is.null(sum_obj$coefficients)) {
    coef_mat <- sum_obj$coefficients
  } else if (!is.null(sum_obj$coef)) {
    coef_mat <- sum_obj$coef
  } else {
    stop("Could not find coefficient matrix in summary(model). ",
         "Model classes: ", paste(class(model), collapse = ", "))
  }
  
  # Standardize column selection: estimate + p-value
  cn <- colnames(coef_mat)
  
  coef_col <- which(cn %in% c("coef", "Estimate", "estimate"))
  if (length(coef_col) != 1L) {
    stop("Unable to uniquely identify coefficient column in coef_mat.")
  }
  
  p_col <- which(cn %in% c("Pr(>|z|)", "p", "p-value", "p.value"))
  if (length(p_col) != 1L) {
    stop("Unable to uniquely identify p-value column in coef_mat.")
  }
  
  # Helper to build "beta (p)" strings safely
  get_term <- function(term_name) {
    if (!term_name %in% rownames(coef_mat)) {
      return(NA_character_)
    }
    beta <- round(coef_mat[term_name, coef_col], 3)
    pval <- round(coef_mat[term_name, p_col],   5)
    paste0(beta, " (", pval, ")")
  }
  
  # FILL IN TABLE ----
  table[nrow(table) + 1, "event"] <- event
  
  # Frontier counts
  if (nrow(QC_df[(QC_df$evnt == TRUE & QC_df$treatment == "Frontier"), ]) > 0) {
    table[nrow(table), "num_Frontier"] <-
      QC_df %>%
      dplyr::group_by(treatment) %>%
      dplyr::filter(evnt == TRUE) %>%
      dplyr::tally() %>%
      dplyr::filter(treatment == "Frontier") %>%
      dplyr::pull(n)
  } else {
    table[nrow(table), "num_Frontier"] <- 0
  }
  
  table[nrow(table), "perc_Fro"] <-
    round((table[nrow(table), ]$num_Frontier / total_fro) * 100, 2)
  
  # Control counts
  if (nrow(QC_df[(QC_df$evnt == TRUE & QC_df$treatment == "Control"), ]) > 0) {
    table[nrow(table), "num_Control"] <-
      QC_df %>%
      dplyr::group_by(treatment) %>%
      dplyr::filter(evnt == TRUE) %>%
      dplyr::tally() %>%
      dplyr::filter(treatment == "Control") %>%
      dplyr::pull(n)
  } else {
    table[nrow(table), "num_Control"] <- 0
  }
  
  table[nrow(table), "perc_Con"] <-
    round((table[nrow(table), ]$num_Control / total_con) * 100, 2)
  
  # Treatment main effect (assumes term is named "treatmentFrontier")
  if ("treatment_Frontier" %in% names(table)) {
    table[nrow(table), "treatment_Frontier"] <- get_term("treatmentFrontier")
  }
  
  # Lactation effect (if present)
  if ("lact" %in% names(table)) {
    if (length(unique(QC_df$lact)) > 1) {
      table[nrow(table), "lact"] <- get_term("lact")
    } else {
      table[nrow(table), "lact"] <- paste(unique(QC_df$lact))
    }
  }
  
  # DIM effect
  if ("dim" %in% names(table)) {
    table[nrow(table), "dim"] <- get_term("dim")
  }
  
  # Day_cow effect
  if ("day_cow" %in% names(table)) {
    table[nrow(table), "day_cow"] <- get_term("day_cow")
  }
  
  # Post_cow effect
  if ("post_cow" %in% names(table)) {
    table[nrow(table), "post_cow"] <- get_term("post_cow")
  }
  
  # Treatment × time interaction
  if ("trt*time" %in% names(table)) {
    if ("treatmentFrontier:day_cow" %in% rownames(coef_mat)) {
      table[nrow(table), "trt*time"] <- get_term("treatmentFrontier:day_cow")
    } else if ("treatmentFrontier:post_cow" %in% rownames(coef_mat)) {
      table[nrow(table), "trt*time"] <- get_term("treatmentFrontier:post_cow")
    }
  }
  
  return(table)
}


plot_survival <- function(model,
                          processed_df,
                          xlims,
                          ylims,
                          event,
                          time_variable,
                          method = "culling") {
  # model: coxme object (used only to extract HR + p)
  # processed_df: one row per cow, with columns:
  #   treatment, evnt (0/1 or TRUE/FALSE), and the time_variable (e.g. dim or day_cow)
  
  # ---- 1) Extract treatment effect from coxme summary ----
  sum <- summary(model)
  
  beta_trt <- NA_real_
  p_trt    <- NA_real_
  
  if ("treatmentFrontier" %in% rownames(sum$coefficients)) {
    beta_trt <- sum$coefficients["treatmentFrontier", "coef"]
    p_trt    <- sum$coefficients["treatmentFrontier", "p"]
  }
  
  # ---- 2) Build a KM object directly from processed_df ----
  # Create a helper data frame with generic 'time' and 'status' columns
  km_df <- processed_df %>%
    dplyr::mutate(
      time   = .data[[time_variable]],
      status = as.integer(evnt)  # 1 = event, 0 = censored
    )
  
  km_fit <- survival::survfit(
    survival::Surv(time, status) ~ treatment,
    data = km_df
  )
  
  # ---- 3) x-axis label ----
  xvar <- dplyr::case_when(
    time_variable == "dim"       ~ "Days in Milk",
    time_variable == "day_trial" ~ "Days in Trial",
    time_variable == "post_cow"  ~ "Days out of Trial",
    TRUE                         ~ "Days on Product"
  )
  
  # ---- 4) Build plot ----
  if (method == "culling") {
    gg <- survminer::ggsurvplot(
      km_fit,
      data           = km_df,
      risk.table.col = "strata",
      conf.int       = TRUE,
      palette        = c("gray", "hotpink"),
      ggtheme        = ggplot2::theme_bw(),
      pval           = FALSE,
      ylim           = ylims,
      xlim           = xlims,
      legend.labs    = c("Control", "Frontier")
    )$plot
    
    # Annotate with HR + p-value if we have them
    if (!is.na(beta_trt) && !is.na(p_trt)) {
      HR_trt <- exp(beta_trt)
      
      x_annot <- if (length(xlims) == 2) xlims[1] + 0.25 * diff(xlims) else 25
      y_annot <- if (length(ylims) == 2) ylims[1] + 0.25 * diff(ylims) else 0.75
      
      gg <- gg +
        ggplot2::annotate(
          "text",
          label = paste0(
            "HR (Frontier vs Control): ",
            sprintf("%.2f", HR_trt),
            "\n p = ",
            signif(p_trt, 3)
          ),
          x = x_annot,
          y = y_annot,
          size = 5
        )
    }
    
    gg <- gg +
      ggplot2::theme(
        axis.text  = ggplot2::element_text(size = 12),
        axis.title = ggplot2::element_text(size = 15, face = "bold")
      ) +
      ggplot2::labs(
        x    = xvar,
        fill = "Treatment",
        col  = "Treatment"
      ) +
      ggplot2::ggtitle(toupper(event))
    
  } else {
    # cumulative event version
    gg <- survminer::ggsurvplot(
      km_fit,
      data           = km_df,
      risk.table.col = "strata",
      conf.int       = TRUE,
      palette        = c("gray", "hotpink"),
      ggtheme        = ggplot2::theme_bw(),
      pval           = FALSE,
      fun            = "event",
      ylim           = ylims,
      xlim           = xlims,
      legend.labs    = c("Control", "Frontier")
    )$plot
    
    gg <- gg +
      ggplot2::theme(
        axis.text  = ggplot2::element_text(size = 12),
        axis.title = ggplot2::element_text(size = 15, face = "bold")
      ) +
      ggplot2::labs(
        x    = xvar,
        y    = "Cumulative Hazard",
        fill = "Treatment",
        col  = "Treatment"
      ) +
      ggplot2::ggtitle(event)
  }
  
  return(gg)
}

clean_data <- function(milk_df, event_df, analysis.type, MIN_WEEKS_COW, OUT_TRIAL_CUTOFF = NA, type_cull = "all", dim.cutoff){
  if(analysis.type == "cull"){
    # CHECK IF DATE COL IS CHARACTER AND IF SO CONVERT IT TO DATE #
    if(class(milk_df$date) == "character"){
      milk_df <- milk_df %>%
        mutate(date = as.Date(date, "%m/%d/%y"))
    }
    
    # GET START AND END DATES #
    END_TRIAL <- max(milk_df$date)
    START_TRIAL <- min(milk_df$date)
    
    # REFORMAT EVENT DF #
    if(!"CAR" %in% names(event_df)){
      event_df <- event_df %>% mutate(CAR = NA)
    }
    if(class(event_df$Date) == "Date"){
      event_format <- event_df %>%
        mutate(early_cull = ifelse(DIM <= 60 & Event %in% c("SOLD", "DIED"), TRUE, FALSE)) %>%
        rename(cowid = ID,
               date = Date) %>%
        select(cowid, date, Event, Remark, CAR, early_cull, DIM) %>%
        filter(date >= START_TRIAL, date <= END_TRIAL)
    }else{
      event_format <- event_df %>%
        mutate(Date = as.Date(Date, "%m/%d/%y"),
               early_cull = ifelse(DIM <= 60 & Event %in% c("SOLD", "DIED"), TRUE, FALSE)) %>%
        rename(cowid = ID,
               date = Date) %>%
        select(cowid, date, Event, Remark, CAR, early_cull, DIM) %>%
        filter(date >= START_TRIAL, date <= END_TRIAL)
    }
    
    if(type_cull == "voluntary"){
      event_format <- event_format %>%
        filter(Remark %in% c("CAR2", "CAR3", "DCAR2", "DCAR3"))
      EVENTS = c("SOLD")
    }else if(type_cull == "involuntary"){
      event_format <- event_format %>%
        filter(!Remark %in% c("CAR2", "CAR3", "DCAR2", "DCAR3"))
      EVENTS = c("SOLD", "DIED")
    }else{
      event_format <- event_format
      EVENTS = c("SOLD", "DIED")
    }
    
    # GET COWID THAT PASS THE MIN WEEK REQUIREMENT #
    COWS_X_WEEKS <- milk_df %>%
      filter(week_cow >= MIN_WEEKS_COW) %>%
      pull(cowid) %>%
      unique()
    
    dat.merg <- event_format %>% 
      filter(Event %in% c("SOLD", "DIED")) %>%
      full_join(milk_df, by = c("cowid", "date")) %>%
      mutate(treatment = ifelse(treatment == "Galaxis", "Frontier", treatment),
             min_time = ifelse(cowid %in% COWS_X_WEEKS, TRUE, FALSE),
             dim_cutoff = ifelse(dim_cv <= dim.cutoff, TRUE, FALSE),
             remove = ifelse(DIM != dim, TRUE, FALSE),
             remove = ifelse(is.na(remove), FALSE, remove)
      ) %>%
      filter(remove != TRUE)
    
    #CULLED_COWS <- dat.merg %>% filter(Event %in% c("DIED", "SOLD")) %>% pull(cowid)
    TRIAL_COWS <- milk_df %>% pull(cowid) %>% unique()
    
    # FILL IN MISSING RECORDS FROM CULLING HAPPENING IN NON-TRIAL PENS # 
    Culled.df <- dat.merg %>% 
      group_by(cowid) %>% 
      filter(cowid %in% TRIAL_COWS, is.na(Event) | Event %in% c("SOLD", "DIED")) %>% 
      arrange(date) %>%
      mutate(diff = as.numeric(date - lag(date)),
             out_pen = ifelse(diff <= OUT_TRIAL_CUTOFF, TRUE, FALSE)) %>%
      fill(day_cow, treatment, lact, day_trial, min_time, dim_cutoff, out_pen, farm, early_cull, dim_cv, Remark, CAR, pen, .direction = "down") %>%
      mutate(dim = ifelse(is.na(dim), DIM, dim),
             early_cull = ifelse(DIM < dim, FALSE, early_cull)
      ) %>%
      filter(Event %in% c("DIED", "SOLD")) %>%
      select(cowid, date, day_cow, day_trial, treatment, Event, dim, lact, dim_cv, farm, min_time, dim_cutoff, out_pen, Remark, CAR, early_cull, pen)
    
    # MERGE DATA # 
    dat.m <- milk_df %>%
      filter(day_trial >= 0) %>%
      mutate(Event = NA, Remark = NA, CAR = NA) %>%
      select(cowid, date, day_cow, day_trial, treatment, Event, dim, lact, dim_cv, farm, Remark, CAR, pen) %>%
      group_by(cowid) %>%
      fill(Event) %>% 
      ungroup() %>%
      mutate(treatment = ifelse(treatment == "Galaxis", "Frontier", treatment),
             min_time = ifelse(cowid %in% COWS_X_WEEKS, TRUE, FALSE),
             dim_cutoff = ifelse(dim_cv <= dim.cutoff, TRUE, FALSE),
             out_pen = FALSE, early_cull = FALSE)
    
    #Re-bind in culled cows
    dat <- rbind(dat.m, Culled.df)
    return(dat)
  }
  
  if(analysis.type == "survival"){
    # CHECK IF THE DATE COL IS CHARACTER AND CONVERT IT #
    if(class(milk_df$date) == "character"){
      milk_df <- milk_df %>%
        mutate(date = as.Date(date, "%m/%d/%y"))
    }
    
    START_TRIAL = min(milk_df$date)
    
    # REFORMAT HEALTH #
    if(class(event_df$Date) == "Date"){
      f.health <- event_df %>%
        rename(cowid = ID,
               date = Date) %>%
        select(cowid, date, Event) %>%
        filter(date >= START_TRIAL)
    }else{
      f.health <- event_df %>%
        mutate(Date = as.Date(Date, "%m/%d/%y")) %>%
        rename(cowid = ID,
               date = Date) %>%
        select(cowid, date, Event) %>%
        filter(date >= START_TRIAL)
    }
    
    # MERGE MILK AND HEALTH #
    f.merge <- milk_df %>% full_join(f.health, by = c("cowid", "date")) %>% 
      filter(day_cow >= 0) %>%
      group_by(cowid) %>%
      fill(Event) %>% 
      ungroup() %>%
      #filter(!is.na(Event)) %>%
      mutate(treatment = ifelse(treatment == "Galaxis", "Frontier", treatment))
    
    # GET COWID THAT PASS THE MIN WEEK REQUIREMENT #
    COWS_X_WEEKS <- milk_df %>%
      filter(week_cow >= MIN_WEEKS_COW) %>%
      pull(cowid) %>%
      unique()
    
    # ADD CHECKS FOR DIM_CV AND WEEK_COW #
    dat.merg <- f.merge %>%
      mutate(Event = ifelse(Event == "PNUMON", "PNEU", Event),
             min_time = ifelse(cowid %in% COWS_X_WEEKS & day_cow >= MIN_WEEKS_COW*7, TRUE, FALSE),
             dim_cutoff = ifelse(dim_cv <= dim.cutoff, TRUE, FALSE))
    
    return(dat.merg)
  }
}

write_to_excel <- function(fun.list, farm, week.min, type.cull, dim.cutoff, early_culls, post_trial = FALSE, post_fresh = FALSE){
  if(early_culls == T){
    early = "early_"
  }else{
    early = "allCows_"
  }
  
  if(post_fresh){
    fresh = "freshened_"
  }else{
    fresh = "sameLact_"
  }
  
  if(post_trial){
    path <- paste0("Analyses/", farm, "/", farm, "_postTrial_", fresh, early, week.min, "_weeksMinimum_", dim.cutoff, "_dimcvCutoff")
  }else{
    path <- paste0("Analyses/", farm, "/", farm, "_", early, type.cull, "_typeCull_", week.min, "_weeksMinimum_", dim.cutoff, "_dimcvCutoff")
  }
  
  wb <- createWorkbook()
  for(i in names(fun.list)){
    if(i == "Summary_tables"){
      for(t in 1:length(fun.list[[i]])){
        addWorksheet(wb, sheetName = names(fun.list[[i]][t]))
        writeData(wb, sheet = names(fun.list[[i]][t]), x = fun.list[[i]][[t]])
      }
    }else if(i == "Plots"){
      for(p in 1:length(fun.list[[i]])){
        plot_file <- paste0("Analyses/temp_", names(fun.list[[i]][p]), ".tiff")
        ggsave(filename = plot_file, plot = fun.list[[i]][[p]], width = 6, height = 4)
        
        addWorksheet(wb, sheetName = names(fun.list[[i]][p]))
        insertImage(wb, sheet = names(fun.list[[i]][p]), file = plot_file, width = 6, height = 4, units = "in", startRow = 1, startCol = 1, dpi = 400)
      }
    }else if("ggplot" %in% class(fun.list[[i]])){
      plot_file <- paste0("Analyses/temp_", names(fun.list[i]), ".tiff")
      ggsave(filename = plot_file, plot = fun.list[[i]], width = 7, height = 6)
      
      addWorksheet(wb, sheetName = names(fun.list[i]))
      insertImage(wb, sheet = names(fun.list[i]), file = plot_file, width = 6, height = 4, units = "in", startRow = 1, startCol = 1, dpi = 400)
    }else{
      addWorksheet(wb, sheetName = i)
      writeData(wb, sheet = i, x = fun.list[[i]])
    }
  }
  
  saveWorkbook(wb = wb, file = paste0(path, ".xlsx"), overwrite = T)
}


# ---- HELPERS --------------------------------------------------------------

# Collapse multiple event flags to first-event only (so Cox sees one failure per cow)
flag_first_event <- function(df, evt_col = "evt", cow_col = "cowid", time_col = "day_cow"){
  df %>%
    arrange(.data[[cow_col]], .data[[time_col]]) %>%
    group_by(.data[[cow_col]]) %>%
    mutate(
      evt_cum = cumsum(.data[[evt_col]] %in% TRUE),
      # keep only the first event; later rows after event become 0 and then we drop them
      event = (.data[[evt_col]] %in% TRUE) & (evt_cum == 1)
    ) %>%
    # drop rows after the first event occurred
    filter(evt_cum <= 1) %>%
    ungroup() %>%
    select(-evt_cum)
}

# Build counting-process start/stop with daily (or weekly) intervals
# Expects one row per cow-day  
make_counting_process <- function(df,
                                  cow_col   = "cowid",
                                  time_col  = "day_cow",
                                  farm_col  = "farm",
                                  pen_col   = "pen",
                                  treat_col = "treatment") {
  
  out <- df %>%
    dplyr::arrange(.data[[cow_col]], .data[[time_col]]) %>%
    dplyr::group_by(.data[[cow_col]]) %>%
    dplyr::summarise(
      start      = 0,
      stop       = max(.data[[time_col]], na.rm = TRUE),    # time-to-event or censor
      event      = as.integer(any(event == 1, na.rm = TRUE)),  # did event ever occur?
      treatment  = dplyr::first(.data[[treat_col]]),
      farm       = dplyr::first(.data[[farm_col]]),
      pen        = dplyr::first(.data[[pen_col]]),
      lact       = dplyr::first(lact),
      lact_group = dplyr::first(lact_group),
      dim0       = dplyr::first(dim),       # baseline DIM
      day_trial  = dplyr::first(day_trial)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      pen_period = interaction(pen, farm, drop = TRUE, lex.order = TRUE)
    )
  
  return(out)
}



cull_analysis <- function(milk_df, 
                          event_df, 
                          trial_meta = NULL,
                          dim.cutoff = 400, 
                          MIN_WEEKS_COW = 0, 
                          OUT_TRIAL_CUTOFF = 200, 
                          ylim = c(), 
                          xlim = c(), 
                          time_var = "day_cow", 
                          type_cull = "all", 
                          early_cull = FALSE,
                          print_excel = FALSE, 
                          check_events = c("SOLD", "DIED"),
                          remove_pretrial_DNB = FALSE, save_processed_df = FALSE,
                          debug = FALSE){
  
  if(!type_cull %in% c("voluntary", "involuntary", "all")){
    stop("Invalid cull type!")
  }
  return.list <- list()
  
  if(early_cull == TRUE){
    xlim = c(0,60)
  }
  
  dat <- clean_data(milk_df = milk_df, 
                    event_df = event_df, 
                    analysis.type = "cull",
                    MIN_WEEKS_COW = MIN_WEEKS_COW, 
                    OUT_TRIAL_CUTOFF = OUT_TRIAL_CUTOFF, 
                    type_cull = type_cull, 
                    dim.cutoff = dim.cutoff)
  
  baseline <- baseline_info(milk_df = milk_df)
  baseline.cull <- cull_baseline(processed.df = dat)
  bl.bind <- cbind(baseline, baseline.cull)
  
  if(early_cull == TRUE){
    time_var <- "dim"
  }
  
  # Create df for Counts and p-vals
  if(time_var == "dim"){
    coef.df <- tibble(event = character(),
                      num_Frontier = numeric(),
                      num_Control = numeric(),
                      treatment_Frontier = character(),
                      day_cow = character(),
                      `trt*time` = character())
  }else if(time_var == "day_trial"){
    coef.df <- tibble(event = character(),
                      num_Frontier = numeric(),
                      num_Control = numeric(),
                      treatment_Frontier = character(),
                      dim = character(),
                      `trt*time` = character())
  }else{
    coef.df <- tibble(event = character(),
                      num_Frontier = numeric(),
                      num_Control = numeric(),
                      treatment_Frontier = character(),
                      dim = character())
  }
  
  # Create df for surv probability
  surv.df <- tibble(event = character(),
                    Fro_prev = numeric(),
                    Con_prev = numeric(),
                    surv_diff = numeric(),
                    prevalence_reduction = numeric())
  
  index <- 0
  summaries <- list()
  sum.names <- c()
  plots <- list()
  plot.names <- c()
  
  if(length(check_events) > 1){
    loop_events = c("SOLD", "DIED", "CULLED")
  }else{
    loop_events = "CULLED"
  }
  
  for(ev in loop_events){
    if(ev == "DIED" & type_cull == "voluntary"){
      next
    }
    if(ev == "CULLED"){
      if(type_cull == "voluntary"){
        event = "SOLD"
      }else{
        event = c("SOLD", "DIED")
      }
    }else{
      event = ev
    }
    
    index <- index + 1
    # CREATE LOGICAL COL FOR SELECT EVENT # 
    if(early_cull == TRUE){
      dat <- dat %>%
        mutate(evt = ifelse(Event %in% event & !is.na(Event), TRUE, FALSE)) %>%
        filter(dim <= 60)
    }else{
      dat <- dat %>%
        mutate(evt = ifelse(Event %in% event & !is.na(Event), TRUE, FALSE))
    }
    
    # FLAG COWS THAT WERE DNB BEFORE THE TRIAL STARTED #
    START_TRIAL = min(milk_df$start_cow, na.rm = T)
    TRIAL_COWS = unique(milk_df$cowid)
    if(remove_pretrial_DNB == T){
      DNB_cows <- event_df %>%
        mutate(Date = as.Date(Date, "%m/%d/%y")) %>%
        rename(cowid = ID,
               date = Date) %>%
        select(cowid, date, Event, Remark, DIM, LACT) %>%
        filter(Event %in% c("DNB", "SOLD", "DIED"), cowid %in% TRIAL_COWS) %>%
        group_by(cowid, LACT) %>%
        mutate(pre_DNB = any(Event == "DNB" & date < START_TRIAL),
               post_cull = any(Event %in% c("SOLD", "DIED") & date >= START_TRIAL),
               remove_DNB = pre_DNB & post_cull) %>% 
        filter(remove_DNB == TRUE, Event %in% c("SOLD", "DIED"))
      
      dat <- dat %>%
        mutate(evt = ifelse(cowid %in% DNB_cows$cowid, FALSE, evt))
    }
    
    # LOOK AT COWS WITH THE SELECT EVENT AND TAKE THE FIRST TIME THAT EVENT HAPPENS IN #
    with_event <- dat %>% 
      filter(evt == T) %>%
      group_by(cowid) %>%
      filter(row_number() == 1) 
    
    cows.event <- unique(with_event$cowid)
    
    # LOOK AT COWS WITHOUT THAT EVENT AND LOOK AT THE LAST DAY_COW VALUE # 
    without_event <- dat %>% 
      filter(evt == F, !cowid %in% cows.event) %>%
      group_by(cowid) %>% 
      arrange(desc(day_cow)) %>%
      filter(row_number() == 1)
    
    # RE-BIND DFS INTO ONE #
    if(early_cull == TRUE){
      all_cows <- rbind(with_event, without_event) %>%
        filter(!is.na(treatment), (min_time ==T & dim_cutoff == T)) %>%
        mutate(evnt = ifelse(evt==T & early_cull == T & out_pen == T, TRUE, FALSE),
               lact.f = as.factor(lact),
               lact_group = case_when(lact == 1 ~ "1",
                                      lact == 2 ~ "2",
                                      lact >= 3 ~ "3+")) 
    }else{
      all_cows <- rbind(with_event, without_event) %>%
        filter(!is.na(treatment), (min_time ==T & dim_cutoff == T)) %>%
        mutate(evnt = ifelse(evt==T & out_pen == T, TRUE, FALSE),
               lact.f = as.factor(lact),
               lact_group = case_when(lact == 1 ~ "1",
                                      lact == 2 ~ "2",
                                      lact >= 3 ~ "3+"))
    }
    
    if(ev == "CULLED"){
      cull.demo <- culled_demo(data = all_cows)
    }
    raw_counts_plot <- plot_raw_counts(cleaned_data = all_cows, time_col = time_var)
    
    # ---- NEW: CoxME with one row per cow ----
    
    # first, assign trial pen that cow is in most OFTEN
    trial_key <- unique(milk_df$farm)[1]
    
    trial_meta_row <- trial_meta %>%
      filter(trial_site == trial_key)
    
    if (nrow(trial_meta_row) != 1) {
      stop("Could not uniquely match trial_meta row for trial_key: ", trial_key)
    }
    
    trial_pen_lookup <- bind_rows(
      tibble(
        farm = trial_key,
        pen = strsplit(as.character(trial_meta_row$control_pens), ",")[[1]],
        pen_arm = "Control"
      ),
      tibble(
        farm = trial_key,
        pen = strsplit(as.character(trial_meta_row$treatment_pens), ",")[[1]],
        pen_arm = "Frontier"
      )
    ) %>%
      mutate(
        pen = trimws(as.character(pen))
      )
    
    # now assign primary pen
    primary_pen <- dat %>%
      mutate(
        pen = trimws(as.character(pen)),
        treatment = case_when(
          treatment %in% c("Galaxis", "Frontier") ~ "Frontier",
          treatment == "Control" ~ "Control",
          TRUE ~ as.character(treatment)
        )
      ) %>%
      filter(
        day_cow >= 0,
        !is.na(cowid),
        !is.na(pen),
        !is.na(treatment)
      ) %>%
      inner_join(trial_pen_lookup, by = c("farm", "pen")) %>%
      filter(treatment == pen_arm) %>%
      count(cowid, farm, treatment, pen, name = "days_in_pen") %>%
      group_by(cowid) %>%
      slice_max(days_in_pen, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      select(cowid, primary_pen = pen, primary_pen_days = days_in_pen)
    
    all_cows <- all_cows %>%
      left_join(primary_pen, by = "cowid")
    
    
    # Starting from per-cow data (all_cows), build a simple start/stop dataset
    dat_model <- all_cows %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        start      = 0,
        stop       = day_cow,
        event      = as.integer(evnt),
        # make sure to have everything be relevant to Frontier (not control)
        treatment  = dplyr::case_when(
          treatment %in% c("Galaxis", "Frontier") ~ "Frontier",
          treatment == "Control" ~ "Control",
          TRUE ~ as.character(treatment)
        ),
        treatment  = factor(treatment, levels = c("Control", "Frontier")),
        
        lact_group = factor(lact_group),
        
        pen_period = interaction(primary_pen, farm, drop = TRUE, lex.order = TRUE)
      ) %>%
      dplyr::filter(
        !is.na(stop),
        stop > 0,
        !is.na(event),
        !is.na(treatment),
        !is.na(lact_group),
        !is.na(dim_cv),
        !is.na(pen_period)
      )
    
    if (isTRUE(debug)) {
      return(list(
        dat_model = dat_model
      ))
    }
    
    ag_model <- coxme::coxme(
      Surv(stop, event) ~ treatment + lact_group + dim_cv + (1 | pen_period),
      data = dat_model
    )
    
    summaries[[index]] <- summary(ag_model)
    sum.names[index] <- paste0("summary_", ev)
    
    
    coef.df <- coef_table(model = ag_model, table = coef.df, QC_df = all_cows, event = ev)
    
    # CREATE DF WITH AVG DEMOGRAPHICS TO PREDICT ON #
    plot <- plot_survival(model = ag_model, processed_df = all_cows, xlims = xlim, ylims = ylim, event = ev, time_variable = time_var)
    
    plots[[index]] <- plot
    plot.names[index] <- paste0("plot_", ev)
    
    # GET SURV STATS ON PLOT #
    surv.df <- surv_stats(plots = plot, tbl = surv.df, event = ev)
    
    if(ev == "CULLED"){
      meta.table <- meta_analysis_info(model = ag_model, df = dat_model)
      # PRINT REMARKS FOR EVENT #
      print(all_cows %>% 
              filter(evnt == T) %>% 
              group_by(CAR, Remark, treatment) %>% 
              tally()%>%
              pivot_wider(
                names_from = treatment,    # Create columns from the 'treatment' column
                values_from = n,           # Use the 'n' values for the columns
                values_fill = list(n = 0)  # Fill any missing values with 0 (if any)
              ))
      
      cull_remarks <- (all_cows %>% 
                         filter(evnt == T) %>% 
                         group_by(Remark, treatment) %>% 
                         tally() %>% 
                         mutate(Event = "Cull")%>%
                         pivot_wider(
                           names_from = treatment,    # Create columns from the 'treatment' column
                           values_from = n,           # Use the 'n' values for the columns
                           values_fill = list(n = 0)  # Fill any missing values with 0 (if any)
                         ))
    }
    
  }
  
  cull.counts <- plot_num_culls(meta_tbl = meta.table)
  
  names(summaries) <- sum.names
  names(plots) <- plot.names
  return.list <- list(summaries, plots, coef.df, surv.df, meta.table, bl.bind, cull.demo, cull.counts, cull_remarks, raw_counts_plot)
  names(return.list) <- c("Summary_tables", "Plots", "Coefficient_table", "Survival_stats", "Meta_analysis_table", "Baseline_Info", "Culled_demographics", "Culling_Counts", "Culling_Remarks", "Raw Counts Plot")
  
  if(print_excel == T){
    write_to_excel(fun.list = return.list, 
                   farm = unique(milk_df$farm), 
                   week.min = MIN_WEEKS_COW, 
                   type.cull = type_cull, 
                   dim.cutoff = dim.cutoff,
                   early_culls = early_cull)
  }
  
  if(save_processed_df == TRUE){
    #paste0("Analyses/", farm, "/", farm, "_", early, type.cull, "_typeCull_", week.min, "_weeksMinimum")
    write_csv(all_cows, paste0("Processed_files/", unique(milk_df$farm), "_cleaned_", MIN_WEEKS_COW, "weeksMinimum_", dim.cutoff, "dimCutoff.csv"))
  }
  
  return(return.list)
}

plot_raw_counts <- function(cleaned_data, time_col) {
  # Summarize events over time by treatment
  evnt.count <- cleaned_data %>%
    dplyr::group_by(treatment, .data[[time_col]]) %>%
    dplyr::filter(evnt == 1) %>%
    dplyr::summarise(num_events = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(treatment) %>%
    dplyr::mutate(cum_count = cumsum(num_events)) %>%
    dplyr::left_join(
      cleaned_data %>%
        dplyr::filter(!is.na(treatment)) %>%
        dplyr::group_by(treatment) %>%
        dplyr::distinct(cowid, .keep_all = TRUE) %>%
        dplyr::tally() %>%
        dplyr::rename(num_cow = n),
      by = "treatment"
    ) %>%
    dplyr::mutate(
      perc_evnt = 100 - ((cum_count / num_cow) * 100)
    )
  
  # Complete time grid for both treatments
  max_t <- max(cleaned_data[[time_col]], na.rm = TRUE)
  
  full.table <- tibble::tibble(
    !!time_col := rep(seq_len(max_t), 2),
    treatment  = rep(c("Control", "Frontier"), each = max_t)
  )
  
  expanded.df <- full.table %>%
    dplyr::left_join(evnt.count, by = c("treatment", time_col)) %>%
    dplyr::group_by(treatment) %>%
    tidyr::fill(dplyr::everything(), .direction = "down") %>%
    dplyr::mutate(
      cum_count = ifelse(is.na(cum_count), 0, cum_count),
      perc_evnt = ifelse(is.na(perc_evnt), 100, perc_evnt)
    )
  
  # Pivot to long format to get 2 panels in one ggplot
  long_df <- expanded.df %>%
    tidyr::pivot_longer(
      cols      = c(cum_count, perc_evnt),
      names_to  = "metric",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      metric = dplyr::recode(
        metric,
        cum_count = "Cumulative count",
        perc_evnt = "% without event"
      )
    )
  
  p.raw_counts <- ggplot2::ggplot(
    long_df,
    ggplot2::aes(x = .data[[time_col]], y = value, colour = treatment)
  ) +
    ggplot2::geom_path(linewidth = 1) +
    ggplot2::theme_bw() +
    ggplot2::scale_color_manual(
      values = c("Frontier" = "hotpink", "Control" = "gray")
    ) +
    ggplot2::facet_wrap(~ metric, scales = "free_y", ncol = 2) +
    ggplot2::labs(
      x      = "Days on Product",
      y      = NULL,
      colour = "Treatment"
    ) +
    ggplot2::theme(
      legend.position = "bottom"
    )
  
  return(p.raw_counts)
}
