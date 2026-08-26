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

meta_analysis_info <- function(model, df, post_trial = FALSE){
  if(post_trial){
    HR.table <- tibble("factor" = character(),
                       "coefficient" = numeric(),
                       "reduction" = numeric(),
                       "p-val" = numeric(),
                       "n-fro" = numeric(),
                       "total-fro" = numeric(),
                       "fro_rate" = numeric(),
                       "n-con" = numeric(),
                       "total-con" = numeric(),
                       "con_rate" = numeric(),
                       "actual_reduction" = numeric(),
                       "se" = numeric(),
                       "mean" = numeric(),
                       "lower" = numeric(),
                       "upper" = numeric())
    
    sum <- summary(model)
    
    for(f in 1:nrow(sum[["coefficients"]])){
      rows <- nrow(sum[["coefficients"]])
      
      n_fro <- df %>% filter(treatment == "Frontier", evnt == T) %>% ungroup() %>% tally() %>% pull(n)
      t_fro <- df %>% filter(treatment == "Frontier") %>% ungroup() %>% tally() %>% pull(n)
      n_con <- df %>% filter(treatment == "Control", evnt == T) %>% ungroup() %>% tally() %>% pull(n)
      t_con <- df %>% filter(treatment == "Control") %>% ungroup() %>% tally() %>% pull(n)
      
      HR.table[nrow(HR.table) + 1, "factor"] <- names(model[["coefficients"]])[f]
      HR.table[nrow(HR.table), "coefficient"] <- round(sum[["coefficients"]][f], 4)
      HR.table[nrow(HR.table), "reduction"] <- round(exp(sum[["coefficients"]][f]) - 1, 4)
      HR.table[nrow(HR.table), "p-val"] <- round(sum[["coefficients"]][f + (rows * 4)], 4)
      HR.table[nrow(HR.table), "n-fro"] <- n_fro
      HR.table[nrow(HR.table), "total-fro"] <- t_fro
      HR.table[nrow(HR.table), "fro_rate"] <- round((n_fro/t_fro)*100, 2)
      HR.table[nrow(HR.table), "n-con"]<- n_con
      HR.table[nrow(HR.table), "total-con"] <- t_con
      HR.table[nrow(HR.table), "con_rate"] <- round((n_con/t_con)*100, 2)
      HR.table[nrow(HR.table), "actual_reduction"] <- round(((round((n_fro/t_fro)*100, 2) - round((n_con/t_con)*100, 2))/round((n_con/t_con)*100, 2))*100,2)
      HR.table[nrow(HR.table), "se"] <- round(sum[["coefficients"]][f + (rows * 2)], 4)
      HR.table[nrow(HR.table), "mean"] <- round(sum[["coefficients"]][f + (rows * 1)],4) 
      HR.table[nrow(HR.table), "lower"] <- round((sum[["coefficients"]][f + (rows * 1)] - sum[["coefficients"]][f + (rows * 2)]),4) 
      HR.table[nrow(HR.table), "upper"] <- round((sum[["coefficients"]][f + (rows * 1)] + sum[["coefficients"]][f + (rows * 2)]),4)
    }
  }else{
    HR.table <- tibble("factor" = character(),
                       "coefficient" = numeric(),
                       "reduction" = numeric(),
                       "p-val" = numeric(),
                       "n-fro" = numeric(),
                       "total-fro" = numeric(),
                       "fro_rate" = numeric(),
                       "n-con" = numeric(),
                       "total-con" = numeric(),
                       "con_rate" = numeric(),
                       "actual_reduction" = numeric(),
                       "trial_weeks" = numeric(),
                       "se" = numeric(),
                       "mean" = numeric(),
                       "lower" = numeric(),
                       "upper" = numeric())
    
    sum <- summary(model)
    
    for(f in 1:nrow(sum[["coefficients"]])){
      rows <- nrow(sum[["coefficients"]])
      
      n_fro <- df %>% filter(treatment == "Frontier", evnt == T) %>% ungroup() %>% tally() %>% pull(n)
      t_fro <- df %>% filter(treatment == "Frontier") %>% ungroup() %>% tally() %>% pull(n)
      n_con <- df %>% filter(treatment == "Control", evnt == T) %>% ungroup() %>% tally() %>% pull(n)
      t_con <- df %>% filter(treatment == "Control") %>% ungroup() %>% tally() %>% pull(n)
      
      HR.table[nrow(HR.table) + 1, "factor"] <- names(model[["coefficients"]])[f]
      HR.table[nrow(HR.table), "coefficient"] <- round(sum[["coefficients"]][f], 4)
      HR.table[nrow(HR.table), "reduction"] <- round(exp(sum[["coefficients"]][f]) - 1, 4)
      HR.table[nrow(HR.table), "p-val"] <- round(sum[["coefficients"]][f + (rows * 4)], 4)
      HR.table[nrow(HR.table), "n-fro"] <- n_fro
      HR.table[nrow(HR.table), "total-fro"] <- t_fro
      HR.table[nrow(HR.table), "fro_rate"] <- round((n_fro/t_fro)*100, 2)
      HR.table[nrow(HR.table), "n-con"]<- n_con
      HR.table[nrow(HR.table), "total-con"] <- t_con
      HR.table[nrow(HR.table), "con_rate"] <- round((n_con/t_con)*100, 2)
      HR.table[nrow(HR.table), "actual_reduction"] <- round(((round((n_fro/t_fro)*100, 2) - round((n_con/t_con)*100, 2))/round((n_con/t_con)*100, 2))*100,2)
      HR.table[nrow(HR.table), "trial_weeks"] <- ceiling((df %>% pull(day_cow) %>% unique() %>% max())/7)
      HR.table[nrow(HR.table), "se"] <- round(sum[["coefficients"]][f + (rows * 2)], 4)
      HR.table[nrow(HR.table), "mean"] <- round(sum[["coefficients"]][f + (rows * 1)],4) 
      HR.table[nrow(HR.table), "lower"] <- round((sum[["coefficients"]][f + (rows * 1)] - sum[["coefficients"]][f + (rows * 2)]),4) 
      HR.table[nrow(HR.table), "upper"] <- round((sum[["coefficients"]][f + (rows * 1)] + sum[["coefficients"]][f + (rows * 2)]),4)
    }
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

coef_table <- function(model, table, QC_df, event){
  # GET NUMBER OF COWS THAT ARE IN EACH TRT GROUP # 
  total_fro <- QC_df %>% filter(treatment == "Frontier") %>% ungroup() %>% tally() %>% pull(n)
  total_con <- QC_df %>% filter(treatment == "Control") %>% ungroup() %>% tally() %>% pull(n)
  
  # GET SUMMARY STATS #
  sum <- summary(model)
  
  # FILL IN TABLE #
  table[nrow(table) + 1, "event"] = event
  if(nrow(QC_df[(QC_df$evnt == T & QC_df$treatment == "Frontier"), ]) > 0){
    table[nrow(table), "num_Frontier"] = QC_df %>% group_by(treatment) %>% filter(evnt == T) %>% tally() %>% filter(treatment == "Frontier") %>% pull(n)
  }else{
    table[nrow(table), "num_Frontier"] = 0
  }
  table[nrow(table) , "perc_Fro"] = round((table[nrow(table) ,]$num_Frontier / total_fro) * 100, 2)
  if(nrow(QC_df[(QC_df$evnt == T & QC_df$treatment == "Control"), ]) > 0){
    table[nrow(table), "num_Control"] = QC_df %>% group_by(treatment) %>% filter(evnt == T) %>% tally() %>% filter(treatment == "Control") %>% pull(n)
  }else{
    table[nrow(table), "num_Control"] = 0
  }
  table[nrow(table) , "perc_Con"] = round((table[nrow(table) ,]$num_Control / total_con) * 100, 2)
  table[nrow(table), "treatment_Frontier"] = paste0(round(sum[["coefficients"]]["treatmentFrontier" ,"coef"], 3), " (", round(sum[["coefficients"]]["treatmentFrontier" ,"Pr(>|z|)"],5), ")")
  if("lact" %in% names(table)){
    if(length(unique(QC_df$lact)) > 1){
      table[nrow(table), "lact"] = paste0(round(sum[["coefficients"]]["lact" ,"coef"],3) , " (", round(sum[["coefficients"]]["lact" ,"Pr(>|z|)"],5), ")")
    }else{
      table[nrow(table), "lact"] = paste(unique(QC_df$lact))
    }
  }
  if("dim" %in% names(table)){
    table[nrow(table), "dim"] = paste0(round(sum[["coefficients"]]["dim" ,"coef"],3) , " (", round(sum[["coefficients"]]["dim" ,"Pr(>|z|)"],5) , ")")
  }
  if("day_cow" %in% names(table)){
    table[nrow(table), "day_cow"] = paste0(round(sum[["coefficients"]]["day_cow" ,"coef"],3) , " (", round(sum[["coefficients"]]["day_cow" ,"Pr(>|z|)"],5) , ")")
  }
  if("post_cow" %in% names(table)){
    table[nrow(table), "post_cow"] = paste0(round(sum[["coefficients"]]["post_cow" ,"coef"],3) , " (", round(sum[["coefficients"]]["post_cow" ,"Pr(>|z|)"],5) , ")")
  }
  if("trt*time" %in% names(table)){
    if("treatmentFrontier:day_cow" %in% names(sum[["coefficients"]][,"coef"])){
      table[nrow(table), "trt*time"] = paste0(round(sum[["coefficients"]]["treatmentFrontier:day_cow" ,"coef"],3) , " (", round(sum[["coefficients"]]["treatmentFrontier:day_cow" ,"Pr(>|z|)"],5) , ")")
    }else if("treatmentFrontier:post_cow" %in% names(sum[["coefficients"]][,"coef"])){
      table[nrow(table), "trt*time"] = paste0(round(sum[["coefficients"]]["treatmentFrontier:post_cow" ,"coef"],3) , " (", round(sum[["coefficients"]]["treatmentFrontier:post_cow" ,"Pr(>|z|)"],5) , ")")
    }
  }
  
  return(table)
}

plot_survival <- function(model, processed_df, xlims, ylims, event, time_variable, method = "culling"){
  sum <- summary(model)
  
  if("post_cow" %in% names(processed_df)){
    all.treatment <- with(processed_df, data.frame(treatment = c("Control", "Frontier"),
                                                   lact = rep(mean(lact, na.rm = T), 2),
                                                   dim = rep(mean(dim, na.rm = T), 2),
                                                   post_cow = rep(mean(post_cow, na.rm = T), 2),
                                                   lact.f = rep(as.factor(2), 2),
                                                   lact_group = rep("3", 2)))
  }else{
    all.treatment <- with(processed_df, data.frame(treatment = c("Control", "Frontier"),
                                                   lact = rep(mean(lact, na.rm = T), 2),
                                                   dim = rep(mean(dim, na.rm = T), 2),
                                                   day_cow = rep(mean(day_cow, na.rm = T), 2),
                                                   lact.f = rep(as.factor(2), 2),
                                                   lact_group = rep("3", 2)))
  }
  
  if(time_variable == "dim"){
    xvar = "Days in Milk"
  }else if(time_variable == "day_trial"){
    xvar = "Days in Trial"
  }else if(time_variable == "post_cow"){
    xvar = "Days out of Trial"
  }else{
    xvar = "Days on Product"
  }
  
  if(method == "culling"){
    plot <- (ggsurvplot(survfit(model, newdata = all.treatment),
                        data = processed_df,
                        risk.table.col = "strata",
                        conf.int = T,
                        palette = c("gray", "hotpink"),
                        ggtheme = theme_bw(),
                        pval = F,
                        #fun = fit,
                        ylim = ylims,
                        xlim = xlims,
                        legend.labs = c("Control", "Frontier"))$plot  +
               annotate("text", label = paste("p-val: ", round(sum[["coefficients"]]["treatmentFrontier" ,"Pr(>|z|)"],5)), y = 0.75, x = 25, size = 5)+
               theme(axis.text = element_text(size = 12),
                     axis.title = element_text(size = 15, face = "bold"))+
               labs(x = xvar,
                    fill = "Treatment",
                    col = "Treatment")+
               ggtitle(toupper(event)))
  }else{
    plot <- ggsurvplot(survfit(model, newdata = all.treatment),
                       data = processed_df,
                       risk.table.col = "strata",
                       conf.int = T,
                       palette = c("gray", "hotpink"),
                       ggtheme = theme_bw(),
                       pval = F,
                       fun = "event",
                       ylim = ylims,
                       xlim = xlims,
                       legend.labs = c("Control", "Frontier"))$plot  +
      #annotate("text", label = paste("p-val: ", round(sum[["coefficients"]]["treatmentFrontier" ,"Pr(>|z|)"],5)), y = 0.75, x = 25, size = 5)+
      theme(axis.text = element_text(size = 12),
            axis.title = element_text(size = 15, face = "bold"))+
      labs(x = xvar,
           fill = "Treatment",
           col = "Treatment",
           y = "Cumulative Event Probability")+
      ggtitle(event)
  }
  
  return(plot)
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
      fill(day_cow, treatment, lact, day_trial, min_time, dim_cutoff, out_pen, farm, early_cull, dim_cv, Remark, CAR, .direction = "down") %>%
      mutate(dim = ifelse(is.na(dim), DIM, dim),
             early_cull = ifelse(DIM < dim, FALSE, early_cull)
      ) %>%
      filter(Event %in% c("DIED", "SOLD")) %>%
      select(cowid, date, day_cow, day_trial, treatment, Event, dim, lact, dim_cv, farm, min_time, dim_cutoff, out_pen, Remark, CAR, early_cull)
    
    # MERGE DATA # 
    dat.m <- milk_df %>%
      filter(day_trial >= 0) %>%
      mutate(Event = NA, Remark = NA, CAR = NA) %>%
      select(cowid, date, day_cow, day_trial, treatment, Event, dim, lact, dim_cv, farm, Remark, CAR) %>%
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

cull_analysis <- function(milk_df, 
                          event_df, 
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
                          remove_pretrial_DNB = FALSE, save_processed_df = FALSE){
  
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
                                      lact == 3 ~ "3",
                                      lact == 4 ~ "4",
                                      lact >= 5 ~ "5+")) 
    }else{
      all_cows <- rbind(with_event, without_event) %>%
        filter(!is.na(treatment), (min_time ==T & dim_cutoff == T)) %>%
        mutate(evnt = ifelse(evt==T & out_pen == T, TRUE, FALSE),
               lact.f = as.factor(lact),
               lact_group = case_when(lact == 1 ~ "1",
                                      lact == 2 ~ "2",
                                      lact == 3 ~ "3",
                                      lact == 4 ~ "4",
                                      lact >= 5 ~ "5+"))
    }
    
    if(ev == "CULLED"){
      cull.demo <- culled_demo(data = all_cows)
    }
    raw_counts_plot <- plot_raw_counts(cleaned_data = all_cows, time_col = time_var)
    
    # CHECK IF LACT NEEDS TO BE ADDED TO THE MODEL #
    if(time_var == "dim"){
      if(length(unique(all_cows$lact)) > 1){
        ag_model <- coxph(Surv(dim, evnt) ~ treatment*day_cow + lact_group, data = all_cows)
      }else{
        ag_model <- coxph(Surv(dim, evnt) ~ treatment*day_cow , data = all_cows)
      }
    }else if(time_var == "day_trial"){
      if(length(unique(all_cows$lact)) > 1){
        ag_model <- coxph(Surv(day_trial, evnt) ~ treatment*day_cow + lact_group + dim, data = all_cows)
      }else{
        ag_model <- coxph(Surv(day_trial, evnt) ~ treatment*day_cow + dim , data = all_cows)
      }
    }else{
      if(length(unique(all_cows$lact)) > 1){
        ag_model <- coxph(Surv(day_cow, evnt) ~ treatment + lact_group + dim, data = all_cows)
      }else{
        ag_model <- coxph(Surv(day_cow, evnt) ~ treatment + dim , data = all_cows)
      }
    }
    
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
      meta.table <- meta_analysis_info(model = ag_model, df = all_cows)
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