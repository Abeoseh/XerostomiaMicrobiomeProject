# .libPaths( c( .libPaths(), "~/my_R_libs") )
library(nlme)
library(readxl)
library(dplyr)

setwd("C:/Users/brean/Downloads/masters/Atrium/Xerostomia/revisions")

microbiome_data <- read_excel("Xero-Microbiome RA data patient matched AH 07 23 25 females 10 percent.xlsx")

microbiome_data <- relocate(microbiome_data, Group, Condition, Site)
microbiome_data <- microbiome_data[,1:length(microbiome_data)-1] %>% as.data.frame()
colnames(microbiome_data)[6:length(microbiome_data)] <- make.names( colnames(microbiome_data[,6:length(microbiome_data)]), unique = T )
bacteria_cols <- colnames(microbiome_data)[6:length(microbiome_data)] 


non0_bacteria_cols = c()
all_0 <- c()

for(bact in bacteria_cols){
  if (sum(microbiome_data[bact]) != 0){non0_bacteria_cols <- append(non0_bacteria_cols, bact)
  }else(all_0 <- append(all_0, bact))
}

# 2. Fit lme() for each bacterium
results_list <- lapply(non0_bacteria_cols, function(bact) {
  
  if (sum(microbiome_data[bact]) != 0){
  # print(bact)
  # print(sum(microbiome_data[bact]))
  # print("-----------------------------------------")
  # Dynamically build the formula: Bact_X ~ group
  form <- as.formula(paste(bact, "~ Group"))
  
  # Fit model with random intercept for site (and sample_id if repeated measures exist)
  fit <- lme(fixed = form, random = ~ 1 | Site, data = microbiome_data, na.action = na.omit)

  # Extract fixed effects table (excluding the intercept)
  coef_table <- as.data.frame(summary(fit)$tTable)[-1, , drop = FALSE]
  coef_table$taxon <- bact
  coef_table$term <- rownames(coef_table)
  return(coef_table)
  
  }else(all_0 <- append(all_0, bact))
})

# 3. Combine results and adjust p-values for multiple testing (Benjamini-Hochberg FDR)
final_results <- bind_rows(results_list) %>%
  mutate(p_adj = p.adjust(`p-value`, method = "fdr")) %>%
  select(taxon, term, Value, Std.Error, DF, `t-value`, `p-value`, p_adj)

View(final_results)

write.csv(final_results, "mixed_linear_model.csv", row.names = F)




