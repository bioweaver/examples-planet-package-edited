#Epigenetic examples from planet package.
#https://bioconductor.org/packages/release/bioc/vignettes/planet/inst/doc/planet.html


# if(!requireNamespace("BiocManager", quietly = TRUE))#Bioconductor installation if you don't have it yet
#   install.packages("BiocManager")
 # BiocManager::install("planet") #packages for the example
 # BiocManager::install("minfi")
 # BiocManager::install("EpiDISH")
 # BiocManager::install("ExperimentHub")
# BiocManager::install("AnnotationHub")
# BiocManager::install("BiocFileCache")
# BiocManager::install("eoPredData")
# BiocManager::install("mixOmics")

library(easypackages)#easypackages optimizes the code because it makes easier the upload of the packages  
libraries("ggplot2", "ggsci","minfi", "EpiDISH", "dplyr", "tidyr", "planet","mixOmics","ExperimentHub","eoPredData", "AnnotationHub") #Libraries to solve the exercises 

#Change the working directory to the repository path
setwd("D:\\repo\\epigenetic_examples_planetPackage\\src\\Epigeneticexamples\\")

#Databases
data("plBetas")
data("plCellCpGsThird")
data("plColors")
head(plCellCpGsThird)#verification 


######Cell composition exercise

#Deconvolution

houseman_estimates <- minfi:::projectCellType(
  plBetas[rownames(plCellCpGsThird), ],
  plCellCpGsThird,
  lessThanOne = FALSE
)

#head(houseman_estimates)#verification


# robust partial correlations
epidish_RPC <- epidish(
  beta.m = plBetas[rownames(plCellCpGsThird), ],
  ref.m = plCellCpGsThird,
  method = "RPC"
)

# CIBERSORT
epidish_CBS <- epidish(
  beta.m = plBetas[rownames(plCellCpGsThird), ],
  ref.m = plCellCpGsThird,
  method = "CBS"
)


epidish_CP <- epidish(
  beta.m = plBetas[rownames(plCellCpGsThird), ],
  ref.m = plCellCpGsThird,
  method = "CP"
)


# bind estimate data frames and reshape for plotting
cell_composition<-bind_rows(#To allow saving the plot, it is stored in a vector.
  houseman_estimates %>% as.data.frame() %>% mutate(algorithm = "CP (Houseman)"),
  epidish_RPC$estF %>% as.data.frame() %>% mutate(algorithm = "RPC"),
  epidish_CBS$estF %>% as.data.frame() %>% mutate(algorithm = "CBS"),
  epidish_CP$estF %>% as.data.frame() %>% mutate(algorithm = "CP (EpiDISH)")
) %>%
  mutate(sample = rep(rownames(houseman_estimates), 4)) %>%
  as_tibble() %>%
  pivot_longer(
    cols = -c(algorithm, sample),
    names_to = "component",
    values_to = "estimate"
  ) %>%
  
  # relevel for plot
  mutate(component = factor(component,
                            levels = c(
                              "nRBC", "Endothelial", "Hofbauer",
                              "Stromal", "Trophoblasts",
                              "Syncytiotrophoblast"
                            )
  )) %>%
  
  # plot #modifications to the code to improve the plot.
  ggplot(aes(x = sample, y = estimate, fill = component)) +
  geom_bar(stat = "identity") +
  facet_wrap(~algorithm, ncol = 1) +
  scale_fill_npg() +#Palette changed, the actual one is inspired in Nature Journal
  scale_y_continuous(
    limits = c(-0.1, 1.1), breaks = c(0, 0.5, 1),
    labels = scales::percent 
  ) +
  guides(fill = guide_legend(title = "Cell types"))+#added
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size=15), axis.title.y = element_text(size = 20), 
        legend.title=element_text(size=20), legend.text = element_text(size=20),plot.title = element_text(size = 30),
        axis.text.y = element_text(size = 20),axis.title.x = element_text(size = 20),strip.text = element_text(size = 15)) +#angle and vjust are from template, else were edited or added
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Sample(GEO)",y="Estimate",title = "Cell Composition", fill = "")#labels are added

#save plot
ggsave("Cell composition original.png", path ="output", plot=cell_composition, dpi = 600, width = 14, height = 10, units= "in")


# methylation example, the code isn't changed.

data(plBetas)
data(plPhenoData)

dim(plBetas)
head(plPhenoData)


plPhenoData <- plPhenoData %>%
  mutate(
    ga_RPC = predictAge(plBetas, type = "RPC"),
    ga_CPC = predictAge(plBetas, type = "CPC"),
    ga_RRPC = predictAge(plBetas, type = "RRPC")
  )


plPhenoData %>%
  
  # reshape, to plot
  pivot_longer(
    cols = contains("ga"),
    names_to = "clock_type",
    names_prefix = "ga_",
    values_to = "ga"
  ) %>%
  
  # plot code
  ggplot(aes(x = gestation_wk, y = ga, col = disease)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~clock_type) +
  theme(legend.position = "top") +
  labs(x = "Reported GA (weeks)", y = "Inferred GA (weeks)", col = "")


data(ethnicityCpGs)
all(ethnicityCpGs %in% rownames(plBetas))

results <- predictEthnicity(plBetas)

results %>%
  tail(8)


results %>%
  ggplot(aes(
    x = Prob_Caucasian, y = Prob_African,
    col = Predicted_ethnicity
  )) +
  geom_point(alpha = 0.7) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "P(Caucasian)", y = "P(African)")


results %>%
  ggplot(aes(
    x = Prob_Caucasian, y = Prob_Asian,
    col = Predicted_ethnicity
  )) +
  geom_point(alpha = 0.7) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "P(Caucasian)", y = "P(Asian)")

table(results$Predicted_ethnicity)

# It was necessary a modification, as due to version and compatibility issues, 
#the preeclampsia function could not be used.  
#Therefore, it was necessary to used the Oxiomics package to implement this functionality 
#and allow to function the predictive model.


eh <- ExperimentHub() #connection to database
eope_model <- eh[['EH8090']]#load the predictive model
x_test <- eh[['EH8403']] #input data from database
valMeta_raw <- eh[['EH8404']]#load metadata of the test samples

#Reorganizing the data frame to prepare it for the model
x_test_df <- as.data.frame(x_test)
x_test_transposed <- t(x_test_df) 
x_test_final <- as.data.frame(x_test_transposed)
expected_columns <- colnames(eope_model$X) #allow the model to function (cols names)
x_test_final <- x_test_final[, expected_columns] #allow the model to function (Filter and reorder)

#predictive model
model_preds <- predict(eope_model, x_test_final) 


#probability extraction
spreds_matrix <- model_preds$predict[,,1]
spreds_probs <- as.data.frame(spreds_matrix)
colnames(spreds_probs) <- c("EOPE", "Non-PE Preterm")

#combine data for plotting
spreds_df <- spreds_probs %>% 
  tibble::rownames_to_column(var = "Sample_ID")

valMeta <- left_join(valMeta_raw, spreds_df, by = "Sample_ID")

# visualize results
plot_predictions <- function(df, predicted_class_column) {
  df %>% 
    ggplot() +
    geom_boxplot(
      aes(x = Class, y = EOPE), # Class is the true probability, EOPE is the predicted
      width = 0.3,
      alpha = 0.5,
      color = "black"#changed colour
    ) +
    geom_jitter(
      aes(x = Class, y = EOPE, color = {{predicted_class_column}}),
      alpha = 0.75,
      position = position_jitter(width = .1),
      size=5
    ) +
    coord_flip() +
    labs(#This was changed to put the title
      title = "Prediction of Early-Onset Preeclampsia (EOPE)",
      y= "Class Probability of EOPE",
      x= "True Class") +
    ylim(0,1) +
    scale_color_manual(
      name = "Predicted Class",
      values = c("EOPE" = "blueviolet", "Non-PE Preterm" = "plum1", "low-confidence" = "turquoise1")#different colours
    ) +
    theme(plot.title = element_text(size = 30, face = "bold"),#Changed to add more details to plot          
          axis.title = element_text(size = 25, face = "bold"),          
          axis.text = element_text(size = 25),                          
          legend.title = element_text(size = 25, face = "bold"),        
          legend.text = element_text(size = 25),
          panel.background = element_rect(fill = "white", color = "black"), 
          plot.background = element_rect(fill = "white", color = "black"),
          panel.grid = element_blank())
}

#True Class
valMeta %>% plot_predictions(Class)

#Predicted class
df_to_plot <- valMeta %>% 
  mutate(
    Pred_Class = case_when(
      EOPE > 0.7 ~ "EOPE",
      `Non-PE Preterm` > 0.7 ~ "Non-PE Preterm",
      .default = 'low-confidence'
    )
  )


#To save the real class
my_class_plot <- valMeta %>% plot_predictions(Class)

#To save the predicted class
plot_pred_class <- df_to_plot %>% plot_predictions(Pred_Class)

##save plot
ggsave("RealClass.png", path ="output", plot=my_class_plot, dpi = 600, width = 14, height = 10, units= "in")

ggsave("Prediction.png", path ="output", plot=plot_pred_class, dpi = 600, width = 14, height = 10, units= "in")

