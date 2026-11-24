# ---- Load Required Packages ----
# STEP0: run below & comment it out when done
# install.packages(ggplot2)
# install.packages(dplyr)
# install.packages(viridis)
# install.packages(ggrepel)
# install.packages(stringr)

# STEP1: run this chunk

library(ggplot2)
library(dplyr)
library(viridis)
library(ggrepel)
library(stringr)
library(data.table)
suffixes <- c("6")

# ---- Loading functions ----
# load_data takes in:
# 1. suffix (contact_all.dat) for all data files containing contact information. 
#    An example file that can be loaded: 12_contact_all.dat
# 2. what each data's new variable name should be.
#    If loading 12_contact_all.dat, This example creates a new dataframe called: new_contact_all12
# 3. prefix (character vector containing name of each TCR)
#    c("6", "7", "12") indicates that the function is loading contact information for TCR6, TCR7, TCR12

load_data <- function(filename_generic, variable_generic, suffixes) {
  for (suffix in suffixes) {
    file_name <- paste0(suffix, "_", filename_generic)
    
    
    if (file.exists(file_name)) {
      assign(paste0(variable_generic, suffix), read.table(file_name, header = TRUE, na.strings = c("NA", "N/A")), envir = .GlobalEnv)
    } else {
      
      message("File not found: ", file_name)
    }
  }
}



# ---- shaping contact info ----
# shape_new_contact_all: groups "contact" table data. Takes in a character vector containing TCR numbers.
# example vector: c("6", "7", "8", "9", "7_1GLY"). 
# creates new variables called shaped_new_contact_all###

shape_new_contact_all <- function(suffixes){
  for (suffix in suffixes){
    variable <- paste0("new_contact_all", suffix)
    output <- mget(variable, envir = .GlobalEnv)[[1]]
    
    #Group info into columns
    output$Residue <- paste0(output[,5], " ", output[,3])
    output$Peptide_Residue <- paste0(output[,10], " ", output[,8])
    
    output$Residue_Chain <- output[,2]
    output$Residue_Index <- output[,4]
    output$Peptide_Chain <- output[,7]
    output$Peptide_Index <- output[,9]
    
    output$Frame <- output[,1]
    output$Distance <- output[,12]
    
    #Assign factors & order
    output$Residue_Factor <- factor(interaction(output$Residue, output$Residue_Index, drop = TRUE))
    output$Peptide_Factor <- factor(interaction(output$Peptide_Residue, output$Peptide_Index, drop = TRUE))
    
    output$Peptide_Residue <- factor(output$Peptide_Residue, levels = unique(output[order(output$Peptide_Index), ]$Peptide_Residue))
    
    output <- output[order(output$Frame, output$Residue_Index), ]
    
    output_name <- paste0("shaped_new_contact_all", suffix)
    
    assign(output_name, output[, c("Frame", "Residue", "Residue_Chain", "Residue_Index", "Residue_Factor", "Peptide_Residue", "Peptide_Chain", "Peptide_Index", "Peptide_Factor", "Distance")], envir = .GlobalEnv)
  }
}


# ---- define color palette for peptide antigen residues ----
# Define a consistent color palette for Peptide_Residue
# REMEMBER TO RUN Color_Helpter.Rmd first

peptide_residue_colors <- peptide_col #peptide (chainE)
peptide_residue_colors <- mhc_A_col #MHC chainA
peptide_residue_colors <- mhc_B_col #MHC chainB

# STEP8: Run this chunk
palette <- data.frame(
  residue = names(peptide_residue_colors),
  ord = seq_along(peptide_residue_colors),
  col = peptide_residue_colors
) %>%
  mutate(
    residue = factor(residue, levels = residue[order(ord, decreasing = FALSE)])
  )

##take a look at the colors:
ggplot()+
  geom_bar(data = palette,
           aes(y = residue, fill = residue))+
  scale_fill_manual(values = peptide_residue_colors, name = "Peptide Residues") #+
#theme(legend.position = "bottom")+
#guides(fill=guide_legend(nrow=2, byrow = TRUE)) #this makes the legend horizontal


# ---- more labels: CDR range, ruler, etc ----

# find_cdr: find lower & upper resid bounds for specified CDR.
# Example usage:
# find_cdr(tcr = "11", chain = "C", CDR_num = "3", min_max = "min") --> min resid for CDR3, chain A, TCR11
# find_cdr(tcr = "11", chain = "D", CDR_num = "1", min_max = "max") --> max resid for CDR1, chain B, TCR11
# C & D are chain names in pdb file
find_cdr <- function(data, tcr, chain, CDR_num, min_max) {
  tcr_chain <- ifelse(chain == "C", "A", "B")
  
  indexing <- paste0(tcr_chain, "_CDR", CDR_num, "_")
  index_value <- as.numeric(CDR_ranges[CDR_ranges$Column.1 == tcr, paste0(indexing, min_max)])
  lower <- as.numeric(CDR_ranges[CDR_ranges$Column.1 == tcr, paste0(indexing, "min")])
  upper <- as.numeric(CDR_ranges[CDR_ranges$Column.1 == tcr, paste0(indexing, "max")])
  
  
  residues <- unique(data[data$Residue_Chain == chain, "Residue"])
  residue_factors <- unique(data[data$Residue_Chain == chain, "Residue_Factor"])
  residue_positions <- sapply(strsplit(as.character(residues), " "), `[`, 2)
  
  
  while (is.na(residues[match(as.character(index_value), residue_positions)]) 
         && index_value %in% (lower : upper)) {
    index_value <- ifelse(min_max == "min",  index_value + 1, index_value - 1)
  }
  
  matched_residue <- residue_factors[match(as.character(index_value), residue_positions)]
  return(as.factor(matched_residue))
}


# highlight_cdr: function used to highlight CDR regions in graphs
highlight_cdr <- function(data, tcr, chain, CDR_num, CDR_color, x_values, gpb) {
  
  #print(CDR_color)
  
  id <- find_cdr(data, tcr, chain, CDR_num, "min")
  layer <- as.numeric(CDR_num) + 4
  
  if (is.na(id) || (gpb$data[[layer]]$xmin > length(x_values[!is.na(x_values)]))) {
    return(list())
  } else {
    #return(c(gpb$data[[layer]]$xmin, gpb$data[[layer]]$xmax))
    return(list(
      annotate(
        "rect", ymin = -Inf, ymax = Inf,
        xmin = gpb$data[[layer]]$xmin - 0.5, xmax = gpb$data[[layer]]$xmax + 0.5,
        fill = CDR_color, alpha = 0.1
      ),
      annotate(
        "text", 
        x = mean(c(gpb$data[[layer]]$xmin, gpb$data[[layer]]$xmax)), 
        #y = 1,
        y = 3,
        color = "black", size = 3, label = paste0("CDR", CDR_num)
      )
    ))
  }
}


# gen_ruler takes in:
# 1) length of occurance in frames. The time in ns depends on the dcd trajectory
# 2) "factor"(name) of the last TCR residue, ensures gen_ruler is located in the bottom_right of the graph
gen_ruler <- function(occurance, last_res_factor, chain){
  # Convert last_res_factor to character and split it, then take the first part
  residue_split <- strsplit(as.character(last_res_factor), "\\.")[[1]][1]
  
  ruler <- data.frame(Frame = rep(9999, occurance), 
                      Residue = rep(residue_split, occurance), 
                      Residue_Chain = rep("dummy", occurance), 
                      Residue_Index = rep(999, occurance), 
                      Residue_Factor = rep(last_res_factor, occurance),
                      Peptide_Residue = rep("test", occurance), 
                      Peptide_Chain = rep(chain, occurance), 
                      Peptide_Index = rep(990, occurance), 
                      Peptide_Factor = rep("dummy.factor", occurance),
                      Distance = rep(3.25, occurance))
  return(ruler)
}





# ---- labeling time ----

load_data_time <- function(filename_generic, variable_generic, suffixes) {
  for (suffix in suffixes) {
    file_name <- paste0(suffix, "_", filename_generic)
    
    
    if (file.exists(file_name)) {
      assign(paste0(variable_generic, suffix), read.table(file_name, header = FALSE, na.strings = c("NA", "N/A")), envir = .GlobalEnv)
    } else {
      # Message if the file does not exist
      message("File not found: ", file_name)
    }
  }
}


# filters out contacts less than 40%
# put into format the same as correlation (what I originally wrote the code for)
shape_data_time <- function(chain2){
  for (i in suffixes){
    orig_name <- paste0("time", i)
    data <- mget(orig_name, envir = .GlobalEnv)[[1]]
    
    data <- data[data$V11 > 40, ] #STEP13: consider modifying "40" if you want another threshold for filtering
    data <- data[data$V6 == chain2, ]
    
    new_data <- data %>%
      mutate(
        i = 0,
        iRes = paste0(str_to_sentence(V4), ":", V2, "_", V1, "P1"),
        jRes = paste0(str_to_sentence(V9), ":", V7, "_", V6, "P1"),
        Corr = paste0(V11, " %"),
        EdgeType = "Interface"
      ) %>%
      select(i, iRes, jRes, Corr, EdgeType)
    
    assign(paste0("connect", i), new_data, envir = .GlobalEnv)
  }
}





# ---- LABELING % OF TIME/CORRELATION IN CONTACT ----

###Part 1: generate lookup tables (LUT) ############
# Convert to data.table for faster operations

gen_LUT <- function(tcr, chains, chains2){
  test <<- as.data.table(mget(paste0("shaped_new_contact_all", tcr), envir = .GlobalEnv)[[1]])
  test_connect <<- mget(paste0("connect", tcr), envir = .GlobalEnv)[[1]]
  
  format_residue <- function(vector) {
    return(gsub("([A-Za-z]{3}):([0-9]+).*", "\\U\\1 \\2", vector, perl = TRUE))
  }
  
  # Extract residue chain
  test_connect$iRes_Chain <<- substr(test_connect$iRes, nchar(test_connect$iRes) - 2, nchar(test_connect$iRes) - 2)
  test_connect$jRes_Chain <<- substr(test_connect$jRes, nchar(test_connect$jRes) - 2, nchar(test_connect$jRes) - 2)
  test_connect$iRes <<- format_residue(test_connect$iRes)
  test_connect$jRes <<- format_residue(test_connect$jRes)
  
  # Get unique TCR and peptide residues
  all_tcr_res <<- unique(test[Residue_Chain %in% chains, as.character(Residue_Factor)])
  all_peptide_res <<- unique(test[Peptide_Chain %in% chains2, as.character(Peptide_Factor)])
  
  # Initialize matrices for results
  df_cont <<- matrix(NA, nrow = length(all_tcr_res), ncol = length(all_peptide_res),
                     dimnames = list(all_tcr_res, all_peptide_res))
  for (c in chains){
    name <- paste0("df_corr_", c)
    assign(name,  
           matrix(NA, nrow = length(all_tcr_res), ncol = length(all_peptide_res),
                  dimnames = list(all_tcr_res, all_peptide_res)),
           envir = .GlobalEnv)
  }
  
  # Function to find correlation
  findcorr <- function(tcr_res, peptide_res, chain_desired, chains) {
    df <- test_connect
    
    formatted_tcr_res <- strsplit(tcr_res, ".", fixed = TRUE)[[1]][1]
    formatted_peptide_res <- strsplit(peptide_res, ".", fixed = TRUE)[[1]][1]
    ans <- df[df$iRes == formatted_tcr_res & 
                df$jRes == formatted_peptide_res & 
                df$iRes_Chain == chain_desired, ]$Corr
    
    if (length(ans) > 0) {
      return(ans[1])  # Ensure only the first correlation is returned
    } else {
      return(NA)  # Return NA if no correlation found
    }
  }
  
  
  # Loop through all TCR and peptide residues
  for (i in all_tcr_res) {
    for (j in all_peptide_res) {
      subset_data <- test[Residue_Factor == i & Peptide_Factor == j, ]$Distance
      
      # Compute median for df_cont
      if (length(subset_data) > 0) {
        df_cont[i, j] <- median(subset_data, na.rm = TRUE)
      }
      
      # Assign correlations directly using `i` and `j`
      for (c in chains){
        corr <- findcorr(i, j, c)
        name <- paste0("df_corr_", c)
        matrix <- mget(name, envir = .GlobalEnv)[[1]]
        
        # Update the correlation matrices
        if (!is.na(corr)){
          matrix[i, j] <- corr
          assign(name, matrix, envir = .GlobalEnv)
        }
        
      }
    }
  }
  
  # Convert matrices to data frames
  df_cont <<- as.data.frame(df_cont)
  df_cont$Res_Factors <<- unique((test[Residue_Chain %in% chains, ]$Residue_Factor))
  #df_cont$Res_Factors <<- unique((test[Residue_Chain %in% c("A", "B"), ]$Residue_Factor))
  df_cont$Residue <<- all_tcr_res
}

###result:
# 1. df_cont: LUT for contact distance (median for each pair)
# 2. df_corr_<chain1>: LUT for correlation / % of time, of chain1
# 3. df_corr_<chain2>: LUT for correlation / % of time, of chain2
####and so on
# 4. character vector of all tcr_res and all peptide_res (for part 2)


###Part 2: helper for 1 annotation############
genLabel <- function(tcr_res_names, peptide_res_names, chain) {
  df_corr <- mget(paste0("df_corr_", chain), envir = .GlobalEnv)[[1]]
  
  annotation_data <- data.frame(x = numeric(0), y = numeric(0), label = character(0), fill = character(0))
  
  for (i in tcr_res_names) {
    for (j in peptide_res_names) {
      tcr_res_name <- i
      peptide_res_name <- j
      
      # Extract the first part of tcr_res_name for correct indexing
      #tcr_res_index <- sapply(strsplit(tcr_res_name, "\\."), `[`, 1)
      tcr_res_index <-tcr_res_name
      
      # Get correlation and contact information
      corr <- try(df_corr[tcr_res_index, peptide_res_name], silent = TRUE)
      cont <- try(median(df_cont[tcr_res_name, peptide_res_name]), silent = TRUE)
      
      # Move on if a residue can't be found in LUT
      if (is.na(corr) || is.na(cont) || class(corr) == 'try-error' || class(cont) == 'try-error') next
      
      # Append to annotation_data
      annotation_data <- rbind(annotation_data, data.frame(
        x = df_cont[tcr_res_name, "Res_Factors"],
        y = cont,
        #label = as.character(round(corr, 3)), ########################################### CORRELATION
        label = as.character(corr),            ########################################### PERCENTAGE OF CONTACT
        fill = strsplit(peptide_res_name, "\\.")[[1]][1]
      ))
    }
  }
  
  residue_levels <- levels(test$Peptide_Residue)
  num_colors <- length(residue_levels)
  
  peptide_residue_colors <- setNames(turbo(num_colors), residue_levels)
  
  return(
    geom_label(data = annotation_data, aes(x = x, y = y, label = label, fill = fill, alpha = .3), size = 3)
  )
}


#STEP15: do the labels look as expected?
# gen_LUT("6", c("C", "D"), c("A")) #generates lookup table for contacts between peptide & the 2 chains on TCR-H6
# ggplot(shaped_new_contact_all6, aes(x = Residue_Factor, y = Distance))+ 
#   genLabel(all_tcr_res, all_peptide_res, "C") +
#   scale_fill_manual(values = peptide_residue_colors)

# ---- new plotting function labeling time ----
## say that we're plotting chain1's contact with chain2, with chain1's residues shown on the x-axis
## plot_contact_hist takes in:
# 1) tcr # (or "prefix" of file, e.g. "6")
# 2) chain1's name ("tcr", "mhc", "peptide", etc)
# 3) chain1's chain ("C", "D", etc)
# 4) chain2's chain ("E", "A", "B", etc)
## NOTE: ONLY PLOT 1 chain against 1 chain!!!!!!! PLEASE

plot_contact_hist <- function(tcr, protein, chain1, chain2){
  
  test2 <- mget(paste0("shaped_new_contact_all", tcr), envir = .GlobalEnv)[[1]]
  test2 <- test2[test2$Residue_Chain == chain1, ]
  test2 <- test2[test2$Peptide_Chain == chain2, ]
  if (nrow(test2) == 0) {return(NULL)}
  
  last_resid <- max(test2$Residue_Index)
  last_residue <- tail(test2$Residue_Factor[test2$Residue_Index == last_resid], n = 1)
  ruler <- gen_ruler(400, last_residue, chain2)
  test2 <- rbind(test2, ruler)
  
  #test2 <- test2[!is.na(test2$Residue_Factor), ]
  
  label_df <- unique(test2[c("Residue", "Residue_Factor")])
  p <- ggplot(test2, aes(x = Residue_Factor, y = Distance)) + 
    
    geom_dotplot(aes(fill = Peptide_Residue), 
                 color = NA, 
                 binaxis = 'y', 
                 stackdir = 'center', 
                 stackratio = 0.01, 
                 binwidth = 0.1, 
                 dotsize = 0.4, 
                 stackgroups = TRUE, 
                 alpha = 1,
                 show.legend = TRUE) +
    
    scale_x_discrete(labels = label_df[order(label_df$Residue_Factor), ]$Residue)+
    scale_fill_manual(values = peptide_residue_colors) + 
    
    annotate(
      "text",
      x = last_residue, 
      y = 3.40, 
      label = "20 ns",
      color = "red", size = 3, fontface = "bold"
    ) +
    
    
    theme_bw() +
    labs(fill = "Peptide Residue")+
    
    #############NEW CODE#############################
  stat_summary(fun = "median", geom="point", shape=18,
               #position = position_nudge(x = 0.5),  ## nudge position side-ways
               size = 3,
               aes(group=Peptide_Residue, color = Peptide_Residue))+
    scale_color_manual(values = peptide_residue_colors)+
    #############END NEW CODE#########################
  
  genLabel(all_tcr_res, all_peptide_res, chain1) +
    
    annotate("rect", ymin= -Inf, ymax = Inf,
             xmin = find_cdr(test2, tcr, chain1, CDR_num = "1", min_max = "min"),
             xmax = find_cdr(test2, tcr, chain1, "1", "max"),
             fill = "pink", alpha=0.1)+
    
    annotate("rect", ymin= -Inf, ymax = Inf,
             xmin = find_cdr(test2, tcr, chain1, CDR_num = "2", min_max = "min"),
             xmax = find_cdr(test2, tcr, chain1, "2", "max"),
             fill = "green", alpha=0.1)+
    
    annotate("rect", ymin= -Inf, ymax = Inf,
             xmin = find_cdr(test2, tcr, chain1, CDR_num = "3", min_max = "min"),
             xmax = find_cdr(test2, tcr, chain1, "3", "max"),
             fill = "yellow", alpha=0.1)
  
  
  gpb <- ggplot_build(p)
  #return(gpb)
  
  
  gptable <- ggplot_gtable(gpb)
  
  line_data <- gpb$data[[1]] %>%
    mutate(
      group = as.factor(group),                        
      ymin = stackpos/max(stackpos) - 0.05,            
      ymax = stackpos/max(stackpos) + 0.05,            
      fill_color = fill                                
    )%>%
    filter(!is.na(fill_color))
  
  

  
  #############NEW CODE#############################
  median_data <- gpb$data[[3]]
  median_data <- median_data[median_data$colour != "grey50", ]
  #############END NEW CODE#########################
  
  #############MODIFIED OLD CODE####################
  if (length(gpb$data) >= 4 && !is.null(gpb$data[[4]]) && nrow(gpb$data[[4]]) > 0) {
  corr_data <- gpb$data[[4]] %>%
    mutate(
      x = x,
      fill = if ("fill" %in% colnames(gpb$data[[4]])) {
        sapply(fill, function(f) {
          matched <- names(peptide_residue_colors)[peptide_residue_colors == f]
          if (length(matched) > 0) matched else "black"
        })
      } else {
        "gray"
      }
    )
}
  #return(corr_data)
  #############END MODIFIED OLD CODE################
  
  
  test <- mget("panel_params", gpb[["layout"]])[[1]][[1]]
  lim <- mget("breaks", test[[1]])[[1]]
  
  
  #Custom plot with vertical lines
  finalp <- ggplot(line_data, aes(x = x + stackpos/(2.5 * max(stackpos)), y = y)) +
    
    #CDR1
    highlight_cdr(test2, tcr, chain1, "1", "pink", lim, gpb)+
    
    #CDR2
    highlight_cdr(test2, tcr, chain1, "2", "green", lim, gpb)+
    
    #CDR3
    highlight_cdr(test2, tcr, chain1, "3", "lightskyblue", lim, gpb)+
    
    
    geom_point(
      shape = "█",
      size = 0.4,
      position = "identity",
      show.legend = FALSE,
      color = line_data$fill
    )+
    
    #############NEW CODE#############################
  geom_point(
    data = median_data,
    aes(x = x, y = y),
    shape = 18, 
    size = 3,
    position = "identity",
    color = "black"
  )+
    
    geom_point(
      data = median_data,
      aes(x = x, y = y),
      shape = 18, 
      size = 1.5,
      position = "identity",
      color = median_data$colour
    )+
    #############END NEW CODE#########################
  
  annotate(
    "text",
    x = length(unique(line_data$x)), 
    y = 3.40, 
    label = "20 ns",
    color = "red", size = 3, fontface = "bold"
  ) +
    
    
    
    ggtitle(paste0("TCR-H", tcr, " ", 
                   ifelse(chain1 == "C", "α", "β"), " chain - ",
                   ifelse(chain2 == "E", "peptide", paste0("MHC chain ", ifelse(chain2 == "A", "α", "β"))))) +
    
    xlab(paste(protein, "Residues")) +
    ylab("Distance (Å)") +
    scale_x_continuous(breaks = 1:length(unique(line_data$x)),
                       labels = sapply(strsplit(na.omit(lim[1:length(unique(line_data$x))]), "\\."), `[`, 1)) + 
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      legend.position = "none"            
    )+
    scale_fill_manual(values = peptide_residue_colors)+
    if (length(gpb$data) >= 4 && !is.null(gpb$data[[4]]) && nrow(gpb$data[[4]]) > 0) {
      geom_label_repel(data = corr_data,
                       aes(x = x, y = y, label = label, fill = fill, alpha = .9),
                       size = 2.5,
                       nudge_x = 0.5)
    }
  
  
  return(finalp)
  
}


#STEP18: check to see if plot is as expected
# gen_LUT("6", c("C", "D"), "E")
# plot_contact_hist(6, "TCR", "C", "E")
# plot_contact_hist(6, "TCR", "D", "E")


# #STEP19: replace path with desired folder where you want to save your graphs
# path <- "REPLACEME"
# #example: 
# #path <- "/full/path/to/TCR/all_TCR_complex/Analysis/new_contact_map/corr_labeled/"
# 
# #STEP20: run chunk to save graphs as PNG files
# for (i in suffixes){
#   gen_LUT(i, c("C", "D"))
#   ggsave(paste0(path, i, "_A.png"), plot = plot_contact_hist(i, "TCR", "C"), device = "png", width = 8, height = 3.5)
#   ggsave(paste0(path, i, "_B.png"), plot = plot_contact_hist(i, "TCR", "D"), device = "png", width = 8, height = 3.5)
# }
