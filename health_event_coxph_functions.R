modify_QC_list <- function(path, farm, update){
  # Read in Dictionary
  QC_dfs <- readRDS("../../Data_files/R_Data/all_qc_files.rds")
  
  if(update == FALSE){
    df <- read_csv(path) %>%
      filter(lact > 0, week_cow > 0)
    
    QC_dfs[[length(QC_dfs) + 1]] <- df
    names(QC_dfs)[length(QC_dfs)] <- farm
  }
  if(update == TRUE){
    if(!farm %in% names(QC_dfs)){
      print("Farm name not in list")
      break
    }
    
    df <- read_csv(path) %>%
      filter(lact > 0, week_cow >  0)
    
    QC_dfs[[farm]] <- df
  }
  
  saveRDS(QC_dfs, file = "../../Data_files/R_Data/all_qc_files.rds")
}

modify_health_list <- function(path, farm, update){
  # Read in Dictionary
  health_dfs <- readRDS("../../Data_files/R_Data/all_health_files.rds")
  
  if(update == FALSE){
    df <- read_csv(path) 
    
    health_dfs[[length(health_dfs) + 1]] <- df
    names(health_dfs)[length(health_dfs)] <- farm
  }
  if(update == TRUE){
    if(!farm %in% names(health_dfs)){
      print("Farm name not in list")
      break
    }
    
    df <- read_csv(path)
    
    health_dfs[[farm]] <- df
  }
  
  saveRDS(health_dfs, file = "../../Data_files/R_Data/all_health_files.rds")
}

DHI_processing <- function(CULL_DF, cow_col = "CTL", dim_col = "LFTHDIM", remark_col = "LFTHRSN"){
  tmp <- CULL_DF
  
  tmp.c <- tmp %>%
    mutate(ID = as.numeric(gsub("\\..*", '', .data[[cow_col]])),
           Date = as.Date(LFTHDTE, "%m-%d-%y"),
           Event = ifelse(LFTHSTS == 8, "SOLD", "DIED")) %>%
    rename(DIM = .data[[dim_col]],
           Remark = .data[[remark_col]]) %>%
    filter(Event %in% c("SOLD", "DIED")) %>%
    select(ID, Date, Event, Remark, DIM)
  
  return(tmp.c)
}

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

group_survival <- function(merge_DF, group_events, name_group, print_count = F, surv_tbl, coef_tbl, time_var, xlim = c(), ylim = c(), early_culls){
  
  dat.merg <- merge_DF %>%
    mutate(evt = ifelse(Event %in% group_events & !is.na(Event), TRUE, FALSE))
  
  # LOOK AT COWS WITH THE SELECT EVENT AND TAKE THE FIRST TIME THAT EVENT HAPPENS IN #
  with_event <- dat.merg %>% 
    filter(evt == T) %>%
    group_by(cowid) %>%
    filter(row_number() == 1) 
  
  cows.event <- unique(with_event$cowid)
  
  # LOOK AT COWS WITHOUT THAT EVENT AND LOOK AT THE LAST DAY_COW VALUE # 
  without_event <- dat.merg %>% 
    filter(evt == F, !cowid %in% cows.event) %>%
    group_by(cowid) %>% 
    arrange(desc(day_cow)) %>%
    filter(row_number() == 1)
  
  # RE-BIND DFS INTO ONE #
  if(early_culls == T){
    all_cows <- rbind(with_event, without_event) %>%
      mutate(evnt = ifelse(evt == T & min_time == T & dim_cutoff == T & out_pen == T & early_cull == T, TRUE, FALSE),
             lact.f = as.factor(lact),
             lact_group = case_when(lact == 1 ~ "1",
                                    lact == 2 ~ "2",
                                    lact == 3 ~ "3",
                                    lact == 4 ~ "4",
                                    lact >= 5 ~ "5+"))
  }else{
    all_cows <- rbind(with_event, without_event) %>%
      mutate(evnt = ifelse(evt == T & min_time == T & dim_cutoff == T & out_pen == T, TRUE, FALSE),
             lact.f = as.factor(lact),
             lact_group = case_when(lact == 1 ~ "1",
                                    lact == 2 ~ "2",
                                    lact == 3 ~ "3",
                                    lact == 4 ~ "4",
                                    lact >= 5 ~ "5+"))
  }
  
  
  # CHECK IF LACT IS INCLUDED #
  if(time_var == "dim"){
    if(length(unique(all_cows$lact)) > 1){
      ag_model <- coxph(Surv(dim, evnt) ~ treatment*day_cow + lact_group , data = all_cows)
    }else{
      ag_model <- coxph(Surv(dim, evnt) ~ treatment + day_cow , data = all_cows)
    }
  }else{
    if(length(unique(all_cows$lact)) > 1){
      ag_model <- coxph(Surv(day_cow, evnt) ~ treatment + lact_group + dim , data = all_cows)
      print(ag_model)
    }else{
      ag_model <- coxph(Surv(day_cow, evnt) ~ treatment + dim , data = all_cows)
    }
  }
  
  HR.table <- tibble("factor" = character(),
                     "estimate" = numeric(),
                     "p-val" = numeric(),
                     "n-fro" = numeric(),
                     "total-fro" = numeric(),
                     "n-con" = numeric(),
                     "total-con" = numeric(),
                     "se" = numeric(),
                     "mean" = numeric(),
                     "lower" = numeric(),
                     "upper" = numeric())
  
  sum <- summary(ag_model)
  
  for(f in 1:nrow(sum[["coefficients"]])){
    rows <- nrow(sum[["coefficients"]])
    
    HR.table[nrow(HR.table) + 1, "factor"] <- names(ag_model[["coefficients"]])[f]
    HR.table[nrow(HR.table), "estimate"] <- round(sum[["coefficients"]][f], 4)
    HR.table[nrow(HR.table), "p-val"] <- round(sum[["coefficients"]][f + (rows * 4)], 4)
    HR.table[nrow(HR.table), "n-fro"] <- all_cows %>% filter(treatment == "Frontier", evnt == T) %>% ungroup() %>% tally() %>% pull(n)
    HR.table[nrow(HR.table), "total-fro"] <- all_cows %>% filter(treatment == "Frontier") %>% ungroup() %>% tally() %>% pull(n)
    HR.table[nrow(HR.table), "n-con"]<- all_cows %>% filter(treatment == "Control", evnt == T) %>% ungroup() %>% tally() %>% pull(n)
    HR.table[nrow(HR.table), "total-con"] <- all_cows %>% filter(treatment == "Control") %>% ungroup() %>% tally() %>% pull(n)
    HR.table[nrow(HR.table), "se"] <- round(sum[["coefficients"]][f + (rows * 2)], 4)
    HR.table[nrow(HR.table), "mean"] <- round(sum[["coefficients"]][f + (rows * 1)],4) 
    HR.table[nrow(HR.table), "lower"] <- round((sum[["coefficients"]][f + (rows * 1)] - sum[["coefficients"]][f + (rows * 2)]),4) 
    HR.table[nrow(HR.table), "upper"] <- round((sum[["coefficients"]][f + (rows * 1)] + sum[["coefficients"]][f + (rows * 2)]),4)
  }
  
  plot <- plot_survival(model = ag_model, processed_df = all_cows, xlims = xlim, ylims = ylim, event = name_group, time_variable = time_var)
  
  # PRINT CUMULATIVE COUNT PLOT IF TRUE #
  if(print_count == T){
    print_cumtally(merged_df = all_cows, event = group_events, name = name_group)
  }
  
  # GET SURVIVAL % #
  surv.df <- surv_stats(plots = plot, tbl = surv_tbl, event = name_group)
  print(surv.df)
  
  # RETURN DF WITH MODEL INFO #
  coef.df <- coef_table(model = ag_model, table = coef_tbl, QC_df = all_cows, event = name_group)
  print(coef.df)
  
  return(HR.table)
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

print_cumtally <- function(merged_df, event, name){
  # GET MAXIMUM DAY_COW #
  MAX = merged_df %>% 
    group_by(treatment) %>% 
    filter(evt == T) %>%
    summarise(max = max(day_cow)) %>%
    pull(max)
  
  # GET MAX NUM COWS IN EACH TREATMENT GROUP #
  MAX_TOTAL = merged_df %>% 
    group_by(treatment) %>% 
    summarise(max = max(day_cow)) %>%
    pull(max)
  
  # GET CUMULATIVE COUNT FOR EACH TRT # 
  TOTAL_COWS = merged_df %>% 
    group_by(day_cow, treatment) %>%
    tally() %>% ungroup() %>% group_by(treatment) %>%
    mutate(total_evt = cumsum(n)) %>%
    filter(day_cow == MAX_TOTAL) %>%
    pull(total_evt)
  
  # GET INFO IF ONLY 1 TREATMENT GROUP HAS INFO # 
  if(length(MAX) == 1){
    TREATMENT = merged_df %>% 
      group_by(treatment) %>% 
      filter(evt == T) %>%
      summarise(max = max(day_cow)) %>%
      pull(treatment)
    
    MAX_TOTAL = merged_df %>% 
      group_by(treatment) %>% 
      summarise(max = max(day_cow)) %>%
      filter(treatment == TREATMENT) %>%
      pull(max)
    
    TOTAL_COWS = merged_df %>% 
      group_by(day_cow, treatment) %>%
      tally() %>% ungroup() %>% group_by(treatment) %>%
      mutate(total_evt = cumsum(n)) %>%
      filter(day_cow == MAX_TOTAL, treatment == TREATMENT) %>%
      pull(total_evt)
  }
  
  # MAKE PLOT #
  print(ggplot(merged_df %>% 
                 filter(evt == T) %>%
                 group_by(cowid) %>%
                 filter(row_number() == 1) %>% 
                 group_by(day_cow, treatment) %>%
                 tally() %>% ungroup() %>% group_by(treatment) %>%
                 mutate(total_evt = cumsum(n)), aes(x = day_cow, y = total_evt, fill = treatment, col = treatment)) +
          geom_bar(stat = "identity", position = "dodge") +
          geom_path() +
          theme_bw() +
          scale_color_manual(values = c("gray", "hotpink"))+
          scale_fill_manual(values = c("gray", "hotpink")) +
          labs(x = "Day Cow",
               y = "Total number of \nevent occurrences",
               fill = "Treatment",
               col = "Treatment") +
          geom_label(data = merged_df %>% 
                       filter(evt == T) %>%
                       group_by(day_cow, treatment) %>%
                       tally() %>% ungroup() %>% group_by(treatment) %>%
                       mutate(total_evt = cumsum(n)) %>% filter(row_number() == n()) %>%
                       arrange(treatment), aes(x = day_cow, y = total_evt, col = treatment, label = paste0(round((total_evt/TOTAL_COWS) * 100, 2), "%")), fill = "white", alpha = .75)+
          xlim(c(0, max(MAX) + 20))+
          ggtitle(name))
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

survival_analysis <- function(milk_df, 
                              event_df, 
                              dim.cutoff = 400, 
                              events = NULL, 
                              group_events = NA, 
                              name_group = NA, 
                              print_count = F, 
                              MIN_WEEKS_COW = 0, 
                              ylim = c(), 
                              xlim = c(), 
                              time_var = "day_cow"){
  
  dat.merg <- clean_data(milk_df = milk_df, event_df = event_df, analysis.type = "survival", MIN_WEEKS_COW = MIN_WEEKS_COW, dim.cutoff = dim.cutoff)
  
  # CHECK IF EACH EVENT OCCURS IN EACH GROUP, IF NOT IT WILL BE REMOVED FROM ANALYSIS 
  Event.to.remove <- dat.merg %>% 
    filter(dim_cutoff == T, min_time == T) %>%
    group_by(Event, treatment) %>% 
    tally() %>%
    ungroup() %>% group_by(Event) %>%
    tally() %>%
    filter(n == 1) %>% pull(Event)
  
  if(length(group_events) == 1){
    
    # MAKE EVENT LIST # 
    if(is.null(events)){
      EVENT_LIST = unique(dat.merg %>% filter(dim_cutoff == T, min_time == T) %>% pull(Event))
      EVENT_LIST = EVENT_LIST[! EVENT_LIST %in% Event.to.remove]
    }else{
      EVENT_LIST = events
    }
    
    # CREATE EMPTY DF FOR MODEL INFO #
    if(time_var == "dim"){
      coef.df <- tibble(event = character(),
                        num_Frontier = numeric(),
                        num_Control = numeric(),
                        treatment_Frontier = character(),
                        lact = character(),
                        day_cow = character(),
                        `trt*time` = character())
    }else{
      coef.df <- tibble(event = character(),
                        num_Frontier = numeric(),
                        num_Control = numeric(),
                        treatment_Frontier = character(),
                        lact = character(),
                        dim = character())
    }
    
    # Create df for surv probability
    surv.df <- tibble(event = character(),
                      Fro_prev = numeric(),
                      Con_prev = numeric(),
                      surv_diff = numeric(),
                      prevalence_reduction = numeric())
    
    for(ev in EVENT_LIST){
      # CREATE LOGICAL COL FOR SELECT EVENT # 
      dat.merg <- dat.merg %>%
        mutate(evt = ifelse(Event == ev & min_time == T & dim_cutoff == T, TRUE, FALSE))
      
      # LOOK AT COWS WITH THE SELECT EVENT AND TAKE THE FIRST TIME THAT EVENT HAPPENS IN #
      with_event <- dat.merg %>% 
        filter(evt == T) %>%
        group_by(cowid) %>%
        filter(row_number() == 1) 
      
      cows.event <- unique(with_event$cowid)
      
      # LOOK AT COWS WITHOUT THAT EVENT AND LOOK AT THE LAST DAY_COW VALUE # 
      without_event <- dat.merg %>% 
        filter(evt == F, !cowid %in% cows.event) %>%
        group_by(cowid) %>% 
        arrange(desc(day_cow)) %>%
        filter(row_number() == 1)
      
      # RE-BIND DFS INTO ONE #
      all_cows <- rbind(with_event, without_event) %>%
        filter(!is.na(treatment)) %>%
        mutate(evnt = ifelse(evt==T & min_time ==T & dim_cutoff == T, TRUE, FALSE))
      
      # GET MODEL #
      if(time_var == "dim"){
        if(length(unique(all_cows$lact)) > 1){
          ag_model <- coxph(Surv(dim, evnt) ~ treatment*day_cow + lact, data = all_cows)
        }else{
          ag_model <- coxph(Surv(dim, evnt) ~ treatment*day_cow , data = all_cows)
        }
      }else{
        if(length(unique(all_cows$lact)) > 1){
          ag_model <- coxph(Surv(day_cow, evnt) ~ treatment + lact + dim, data = all_cows)
        }else{
          ag_model <- coxph(Surv(day_cow, evnt) ~ treatment + dim , data = all_cows)
        }
      }
      
      coef.df <- coef_table(model = ag_model, table = coef.df, QC_df = all_cows, event = ev)
      
      plot <- plot_survival(model = ag_model, processed_df = all_cows, xlims = xlim, ylims = ylim, event = ev, time_variable = time_var)
      print(plot)
      
      # PRINT CUMULATIVE COUNT IF NEEDED #
      if(print_count == T){
        print_cumtally(merged_df = all_cows, event = ev, name = ev)
      }
      
      # GET SURVIVAL STATS #
      surv.df <- surv_stats(plots = plot, tbl = surv.df, event = ev)
      
    }
    # PRINT SURV STATS AS WELL AS MODEL INFO #
    print(surv.df)
    return(coef.df)
  }else{
    
    # PLOT USER DEFINED GROUPS #
    return(group_survival(merge_DF = dat.merg, group_events = group_events, name_group = name_group, print_count = print_count))
  }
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
                          send_database = FALSE,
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
  
  if(send_database == TRUE){
    model_paramters = list("dim_cutoff" = dim.cutoff, "min_weeks" = MIN_WEEKS_COW, "out_trial" = OUT_TRIAL_CUTOFF, "early_cull" = early_cull, "time_var" = time_var)
    send_to_database(analysis_list = return.list, milk_df = milk_df, model_paramters = model_paramters)
  }
  
  return(return.list)
}

send_to_database <- function(analysis_list, milk_df, model_paramters){
  con <- dbConnect(odbc(),
                   Driver   = "ODBC Driver 17 for SQL Server", 
                   Server = "127.0.0.1,1433", 
                   Database = "Dairy", 
                   UID = "sa", 
                   PWD = "dockerStrongPwd123")
  
  ## UPDATE BASELINE TABLE ## 
  bl_table <- DBI::dbReadTable(conn = con, name = "farm_baseline") # pull baseline table
  dus_code <- str_split(unique(milk_df$study), "dusce")[[1]][2]
  if(dus_code %in% bl_table$dusce_code){ # check if dusce code is in the baseline table and update it
    tbl <- analysis_list$Baseline_Info %>%
      mutate(across(.cols = -c("fro_dim", "con_dim", "fro_lact", "con_lact"), ~as.numeric(str_extract(., "^[0-9.]+"))))
    for(col in c("ecm", "fat_perc", "prot_perc")){if(!col %in% colnames(tbl)){tbl[[col]] <- "NULL"}} # if a column isn't in the baseline tbl add it and make it NULL
    input <- paste0("UPDATE farm_baseline SET milk = ", tbl$my, ", culling = ", tbl$cull_rate, ", ecm = ", tbl$ecm, ", fat_perc = ", tbl$fat_perc,
                    ", frontier_dim = ", tbl$fro_dim, ", control_dim = ", tbl$con_dim, ", frontier_lact = ", tbl$fro_lact, ", control_lact = ", 
                    tbl$con_lact, " WHERE dusce_code = ", paste0("'", dus_code, "'"), ";") # Create UPDATE TABLE string
    DBI::dbSendStatement(conn = con, statement = input) # Send update to DB
  }else{
    tbl <- analysis_list$Baseline_Info %>%
      mutate(across(.cols = -c("fro_dim", "con_dim", "fro_lact", "con_lact"), ~as.numeric(str_extract(., "^[0-9.]+"))))
    for(col in c("ecm", "fat_perc", "prot_perc")){if(!col %in% colnames(tbl)){tbl[[col]] <- "NULL"}} # if a column isn't in the baseline tbl add it and make it NULL
    input <- paste0("INSERT INTO farm_baseline VALUES (", paste0("'", dus_code, "'"), ", ", tbl$my, ", ", tbl$cull_rate, ", ", tbl$ecm, ", ", 
                    tbl$fat_perc, ", ", tbl$fro_dim, ", ", tbl$con_dim, ", ", tbl$fro_lact, ", ", 
                    tbl$con_lact, ");") # Create INSERT INTO string
    DBI::dbSendStatement(conn = con, statement = input) # Send new row to DB
  }
  
  ## UPDATE CULLING TABLE ##
  cull_table <- DBI::dbReadTable(conn = con, name = "culling_results") # pull culling table
  farm_subset <- cull_table %>% filter(dusce_code == dus_code) # filter down to current farm
  MAX_DATE <- max(milk_df$date, na.rm = T) # get the max date
  row_exists <- any(apply(farm_subset, 1, function(row) {
    row["date"] == MAX_DATE && row["early_culls"] == model_paramters$early_cull && 
      row["dim_cutoff"] == model_paramters$dim_cutoff && row["min_weeks"] == model_paramters$min_weeks && row["time_var"] == model_paramters$time_var && 
      row["out_trial"] == model_paramters$out_trial
  }))
  if(row_exists){ #
    tbl <- analysis_list$Meta_analysis_table[1,]
    results_input <- paste0("UPDATE culling_results SET frontier_culls = ", tbl$`n-fro`, ", frontier_ncows = ", tbl$`total-fro`, 
                            ", control_culls = ", tbl$`n-con`, ", control_ncows = ", tbl$`total-con`, ", estimate = ", tbl$estimate,
                            ", se = ", tbl$se, ", max_week = ", tbl$trial_weeks, " WHERE dusce_code = ", paste0("'", dus_code, "'")," AND date = ",
                            paste0("'", MAX_DATE, "'"), " AND early_culls = ", as.integer(model_paramters$early_cull), " AND dim_cutoff = ", 
                            model_paramters$dim_cutoff, " AND min_weeks = ", model_paramters$min_weeks, " AND time_var = ", paste0("'", model_paramters$time_var, "'"), 
                            " AND out_trial = ", model_paramters$out_trial, ";") # Create statement to update culling_results
    DBI::dbSendStatement(conn = con, statement = results_input) # Send new row to DB
    
    tbl <- analysis_list$Culled_demographics  %>%
      mutate(across(.cols = c("lact", "day_cow"), ~as.numeric(str_extract(., "^[0-9.]+"))),
             dim = str_remove_all(str_extract(dim, "\\(\\d+\\)"), "[()]"))
    demo_input <- paste0("UPDATE culling_demo SET frontier_dim = ", tbl$dim[2], ", frontier_lact = ", tbl$lact[2], 
                         ", frontier_day_cow = ", tbl$day_cow[2], ", control_dim = ", tbl$dim[1], ", control_lact = ", tbl$lact[1],
                         ", control_day_cow = ", tbl$day_cow[1], " WHERE dusce_code = ", paste0("'", dus_code, "'")," AND date = ",
                         paste0("'", MAX_DATE, "'"), " AND early_culls = ", as.integer(model_paramters$early_cull), " AND dim_cutoff = ", 
                         model_paramters$dim_cutoff, " AND min_weeks = ", model_paramters$min_weeks, " AND time_var = ", paste0("'", model_paramters$time_var, "'"), 
                         " AND out_trial = ", model_paramters$out_trial, ";") # Create statement to update culling_demo
    DBI::dbSendStatement(conn = con, statement = demo_input) # Send new row to DB
  }else{
    tbl <- analysis_list$Meta_analysis_table[1,]
    results_input <- paste0("INSERT INTO culling_results VALUES (", paste0("'", dus_code, "'"), ", ", paste0("'", MAX_DATE, "'"), ", ", 
                            as.integer(model_paramters$early_cull), ", ", model_paramters$dim_cutoff, ", ", model_paramters$min_weeks, ", ",
                            paste0("'", model_paramters$time_var, "'"), ", ", model_paramters$out_trial, ", ", tbl$`n-fro`, ", ", tbl$`total-fro`, ", ",
                            tbl$`n-con`, ", ", tbl$`total-con`, ", ", tbl$estimate, ", ", tbl$se, ", ", tbl$trial_weeks, ");") # Create statement to insert into culling_results
    DBI::dbSendStatement(conn = con, statement = results_input) # Send new row to DB
    
    tbl <- analysis_list$Culled_demographics  %>%
      mutate(across(.cols = c("lact", "day_cow"), ~as.numeric(str_extract(., "^[0-9.]+"))),
             dim = str_remove_all(str_extract(dim, "\\(\\d+\\)"), "[()]"))
    demo_input <- paste0("INSERT INTO culling_demo VALUES (", paste0("'", dus_code, "'"), ", ", paste0("'", MAX_DATE, "'"), ", ", 
                         as.integer(model_paramters$early_cull), ", ", model_paramters$dim_cutoff, ", ", model_paramters$min_weeks, ", ",
                         paste0("'", model_paramters$time_var, "'"), ", ", model_paramters$out_trial, ", ", tbl$dim[2], ", ", tbl$dim[1], ", ",
                         tbl$lact[2], ", ", tbl$lact[1], ", ", tbl$day_cow[2], ", ", tbl$day_cow[1], ");") # Create statement to update culling_demo
    DBI::dbSendStatement(conn = con, statement = demo_input) # Send new row to DB
  }
  
}

plot_raw_counts <- function(cleaned_data, time_col){
  evnt.count <- cleaned_data %>%
    group_by(treatment, .data[[time_col]]) %>%
    filter(evnt == 1) %>%
    summarise(num_events = n()) %>%
    ungroup() %>% group_by(treatment) %>%
    mutate(cum_count = cumsum(num_events)) %>%
    left_join(cleaned_data %>%
                filter(!is.na(treatment)) %>%
                group_by(treatment) %>%
                distinct(cowid, .keep_all = T) %>%
                tally() %>% rename(num_cow = n), by = c("treatment")) %>%
    mutate(perc_evnt = 100-((cum_count/num_cow)*100))
  
  full.table <- tibble(!!time_col := rep(c(1:max(cleaned_data %>% pull(.data[[time_col]]))), 2),
                       treatment = rep(c("Control", "Frontier"), each = length(c(1:max(cleaned_data %>% pull(.data[[time_col]])))))) 
  
  expanded.df <- full.table %>%
    left_join(evnt.count, by = c("treatment", time_col)) %>%
    group_by(treatment) %>%
    fill(everything(), .direction = "down") %>%
    mutate(cum_count = ifelse(is.na(cum_count), 0, cum_count),
           perc_evnt = ifelse(is.na(perc_evnt), 100, perc_evnt))
  
  p.raw_counts <- (cowplot::plot_grid(ggplot(expanded.df, aes(x = .data[[time_col]], y = cum_count, col = treatment)) +
                                        geom_path(linewidth = 1) +
                                        theme_bw() +
                                        scale_color_manual(values = c("Frontier" = "hotpink", "Control" = "gray")) +
                                        labs(y = "Cumulative Count",
                                             color = "Treatment",
                                             x = "Days on Product") +
                                        theme(legend.position = "none"),
                                      ggplot(expanded.df, aes(x = .data[[time_col]], y = perc_evnt, col = treatment)) +
                                        geom_path(linewidth = 1) +
                                        theme_bw() +
                                        scale_color_manual(values = c("Frontier" = "hotpink", "Control" = "gray")) +
                                        labs(y = "% without Event",
                                             color = "Treatment",
                                             x = "Days on Product") +
                                        theme(legend.position = c(1,1), 
                                              legend.justification = c(1,1)), ncol = 2))
  
  return(p.raw_counts)
}

clean_data_post <- function(milk_df, event_df, MIN_WEEKS_COW, dim.cutoff, days_post_trial, early_cull){
  # CHECK IF DATE COL IS CHARACTER AND IF SO CONVERT IT TO DATE #
  if(class(milk_df$date) == "character"){
    milk_df <- milk_df %>%
      mutate(date = as.Date(date, "%m/%d/%y"))
  }
  
  # GET START AND END DATES #
  END_TRIAL <- max(milk_df$date, na.rm = T)
  POST_TRIAL <- END_TRIAL %m+% days(days_post_trial)
  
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
      filter(date >= END_TRIAL, date <= POST_TRIAL)
  }else{
    event_format <- event_df %>%
      mutate(Date = as.Date(Date, "%m/%d/%y"),
             early_cull = ifelse(DIM <= 60 & Event %in% c("SOLD", "DIED"), TRUE, FALSE)) %>%
      rename(cowid = ID,
             date = Date) %>%
      select(cowid, date, Event, Remark, CAR, early_cull, DIM) %>%
      filter(date >= END_TRIAL, date <= POST_TRIAL)
  }
  
  # GET COWID THAT PASS THE MIN WEEK REQUIREMENT #
  COWS_X_WEEKS <- milk_df %>%
    filter(week_cow >= MIN_WEEKS_COW) %>%
    pull(cowid) %>%
    unique()
  
  # Get the last day of the trial for each cow
  end_cow <- milk_df %>%
    filter(cowid %in% COWS_X_WEEKS, dim_cv <= dim.cutoff) %>%
    group_by(cowid) %>%
    arrange(cowid, date) %>%
    slice(n()) %>% select(cowid, date, dim, lact, treatment) %>% 
    mutate(date_post = date %m+% days(days_post_trial)) %>%
    rename(end_cow = date) %>%
    pivot_longer(cols = c(end_cow, date_post),
                 names_to = "time",
                 values_to = "date") %>%
    ungroup() %>%
    mutate(dim = ifelse(time == "date_post", NA, dim),
           lact = ifelse(time == "date_post", NA, lact))
  
  end_merg <- end_cow %>%
    full_join(event_format %>% 
                filter(Event %in% c("FRESH", "SOLD", "DIED"), cowid %in% COWS_X_WEEKS) %>% 
                distinct(cowid, date, .keep_all = T), by = c("cowid", "date")) %>%
    arrange(cowid, date) %>%
    group_by(cowid) %>%
    filter(!is.na(first(time))) %>%
    mutate(Event = ifelse(is.na(Event), "NA", Event),
           dim = ifelse(Event == "FRESH", 0, dim),
           date_diff = as.numeric(date - lag(date))) %>%
    mutate(dim = ifelse(is.na(dim), lag(dim) + date_diff, dim),
           dim = ifelse(is.na(dim), lag(dim) + date_diff, dim),
           lact = ifelse(Event == "FRESH", first(lact) + 1, lact)) %>%
    fill(lact, treatment, .direction = "down") %>%
    fill(early_cull, .direction = "updown") %>%
    mutate(cull_row = which(Event %in% c("SOLD", "DIED"))[1],
           fresh_row = which(Event == "FRESH")[1],
           rows = n(),
           last_fresh = ifelse(rows == fresh_row, TRUE, FALSE),
           last_fresh = ifelse(is.na(last_fresh), FALSE, last_fresh)) %>%
    filter(is.na(cull_row) | row_number() <= cull_row)%>%
    mutate(filter_row = ifelse(last_fresh == TRUE, fresh_row - 1, NA)) %>%
    filter(is.na(filter_row) | row_number() <= filter_row) %>%
    select(-rows, -cull_row, -filter_row, -fresh_row) %>%
    mutate(post_cow = as.numeric(date - first(date))) %>%
    filter(post_cow <= days_post_trial) %>%
    mutate(freshened = ifelse(any(Event == "FRESH"), TRUE, FALSE))
  
  if(early_cull){
    early_rows <- end_merg %>%
      filter(freshened == TRUE, early_cull == FALSE) %>%
      group_by(cowid) %>% filter(row_number() == n()) %>%
      filter(dim > 60) %>%
      mutate(days_since_60 = dim - 60,
             date = date %m-% days(days_since_60),
             dim = 60,
             across(c("Event", "CAR", "Remark", "DIM"), ~NA)) %>%
      select(-days_since_60)
    
    if(nrow(early_rows) > 0){
      end_merg <- end_merg %>%
        full_join(early_rows, by = names(early_rows)) %>%
        arrange(cowid, date) 
    }
  }
  
  return(end_merg)
}

post_cull_analysis <- function(milk_df, 
                               event_df, 
                               dim.cutoff = 400, 
                               MIN_WEEKS_COW = 0, 
                               days_post_trial = 150,
                               ylim = c(), 
                               xlim = c(), 
                               time_var = "post_cow", 
                               early_cull = FALSE,
                               post_fresh = FALSE,
                               print_excel = FALSE, 
                               check_events = c("SOLD", "DIED"), 
                               save_processed_df = FALSE){
  return.list <- list()
  
  if(early_cull == TRUE){
    xlim = c(0,60)
  }
  milk_df <- milk_df %>% mutate(treatment = ifelse(treatment == "Galaxis", "Frontier", treatment))
  dat <- clean_data_post(milk_df = milk_df, 
                         event_df = event_df, 
                         MIN_WEEKS_COW = MIN_WEEKS_COW, 
                         dim.cutoff = dim.cutoff,
                         days_post_trial = days_post_trial, early_cull = early_cull) 
  
  baseline <- baseline_info(milk_df = milk_df)
  baseline.cull <- cull_baseline(processed.df = dat)
  bl.bind <- cbind(baseline, baseline.cull)
  
  if(early_cull == TRUE | post_fresh == TRUE){
    time_var <- "dim"
  }
  
  # Create df for Counts and p-vals
  if(time_var == "dim"){
    coef.df <- tibble(event = character(),
                      num_Frontier = numeric(),
                      num_Control = numeric(),
                      treatment_Frontier = character(),
                      post_cow = character())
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
    if(ev == "DIED"){
      next
    }
    if(ev == "CULLED"){
      event = c("SOLD", "DIED")
      
    }else{
      event = ev
    }
    
    index <- index + 1
    # CREATE LOGICAL COL FOR SELECT EVENT # 
    if(early_cull == TRUE){
      dat <- dat %>%
        mutate(evt = ifelse(Event %in% event & !is.na(Event), TRUE, FALSE)) %>%
        filter(dim <= 60, freshened == TRUE)
    }else if(post_fresh){
      dat <- dat %>%
        mutate(evt = ifelse(Event %in% event & !is.na(Event), TRUE, FALSE)) %>%
        filter(freshened == TRUE)
    }else{
      dat <- dat %>%
        mutate(evt = ifelse(Event %in% event & !is.na(Event), TRUE, FALSE)) %>%
        filter(freshened == FALSE)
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
      arrange(desc(date)) %>%
      filter(row_number() == 1)
    
    # RE-BIND DFS INTO ONE #
    if(early_cull == TRUE | post_fresh == TRUE){
      all_cows <- rbind(with_event, without_event) %>%
        filter(!is.na(treatment)) %>%
        mutate(evnt = ifelse(evt==T & early_cull == early_cull & freshened == TRUE, TRUE, FALSE),
               lact.f = as.factor(lact),
               lact_group = case_when(lact == 1 ~ "1",
                                      lact == 2 ~ "2",
                                      lact == 3 ~ "3",
                                      lact == 4 ~ "4",
                                      lact >= 5 ~ "5+")) 
    }else{
      all_cows <- rbind(with_event, without_event) %>%
        filter(!is.na(treatment), freshened == FALSE) %>%
        mutate(evnt = ifelse(evt==T, TRUE, FALSE),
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
    #FIX raw_counts_plot <- plot_raw_counts(cleaned_data = all_cows, time_col = time_var)
    
    # CHECK IF LACT NEEDS TO BE ADDED TO THE MODEL #
    if(time_var == "dim"){
      if(length(unique(all_cows$lact)) > 1){
        ag_model <- coxph(Surv(dim, evnt) ~ treatment + post_cow + lact_group, data = all_cows)
      }else{
        ag_model <- coxph(Surv(dim, evnt) ~ treatment + post_cow , data = all_cows)
      }
    }else{
      if(length(unique(all_cows$lact)) > 1){
        ag_model <- coxph(Surv(post_cow, evnt) ~ treatment + lact_group + dim, data = all_cows)
      }else{
        ag_model <- coxph(Surv(post_cow, evnt) ~ treatment + dim , data = all_cows)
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
      meta.table <- meta_analysis_info(model = ag_model, df = all_cows, post_trial = TRUE)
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
      print(cull_remarks)
    }
    
  }
  
  cull.counts <- plot_num_culls(meta_tbl = meta.table)
  
  names(summaries) <- sum.names
  names(plots) <- plot.names
  return.list <- list(summaries, plots, coef.df, surv.df, meta.table, bl.bind, cull.demo, cull.counts, cull_remarks)
  names(return.list) <- c("Summary_tables", "Plots", "Coefficient_table", "Survival_stats", "Meta_analysis_table", "Baseline_Info", "Culled_demographics", "Culling_Counts", "Culling_Remarks")
  
  if(print_excel == T){
    
    type_cull = "all"
    
    write_to_excel(fun.list = return.list, 
                   farm = unique(milk_df$farm), 
                   week.min = MIN_WEEKS_COW, 
                   type.cull = type_cull, 
                   dim.cutoff = dim.cutoff,
                   early_culls = early_cull, post_trial = TRUE, post_fresh == post_fresh)
  }
  
  if(save_processed_df == TRUE){
    #paste0("Analyses/", farm, "/", farm, "_", early, type.cull, "_typeCull_", week.min, "_weeksMinimum")
    write_csv(all_cows, paste0("Processed_files/", unique(milk_df$farm), "_cleaned_", MIN_WEEKS_COW, "weeksMinimum_", dim.cutoff, "dimCutoff.csv"))
  }
  
  return(return.list)
}