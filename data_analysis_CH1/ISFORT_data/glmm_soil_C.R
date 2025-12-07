## PACKAGES --------------------------------------------------------------------

# Install and load necessary packages
install.packages(c("tidyverse","ggrepel","ggcorrplot","lme4","lmerTest","MuMIn","performance","DHARMa","car"))
my_packages <- c("tidyverse","ggrepel","ggcorrplot","lme4","lmerTest","MuMIn","performance","DHARMa","car")
lapply(my_packages, require, character.only = TRUE)

# Breakdown of what each package was used for
  # tidyverse: passe-partout (data wrangling, ggplot2)
  # ggrepel: for jittered points in boxplots
  # ggcorrplot: to plot correlation matrix in ggplot
  # fitdistrplus: to test fitness of various probability density functions to response variable
  # lme4: to carry out GLMM
  # lmerTest: extension to lme4 for testing significance
  # marginaleffects: pairwise comparison
  # MuMIn: calculate pseudo-R2
  # performance: model diagnostics
  # DHARMa: model diagnostics
  # car: model diagnostics (Durbin-Watson autocorrelation test, Levene's Test for homogeneity of residual variance)


## ANALYSING CARBON ------------------------------------------------------------

# Load data
carb <- read.csv("Input/Nutrients_data_ISFORT.csv")
carb$legacy <- as.factor(carb$legacy)

# Remove NA
carb <- drop_na(carb)


## OUTLIERS --------------------------------------------------------------------

# Outlier function
find_outlier <- function(x) {return(x < quantile(x, .25) - 1.5*IQR(x) | x > quantile(x, .75) + 1.5*IQR(x))} 

# Making new dataframe and adding calculated outliers, if not, then fill with NA 
carb_out <- carb %>%
  group_by(legacy) %>%
  mutate(outlier = ifelse(find_outlier(perc_C), complete_id, NA))

# Boxplot of soil C with outliers labeled
ggplot(data = carb_out, aes(x = legacy, y = perc_C, fill = legacy)) + 
  geom_boxplot(outlier.colour = "black", outlier.shape = 22, outlier.size = 3, show.legend = FALSE) + 
  geom_text_repel(aes(label = outlier), na.rm = TRUE, hjust = -0.25) +
  labs(x = "\nHistorical land-use",
       y = "Percent carbon\n") +
  theme_gray() +
  theme(axis.text.x = element_text(size = 14,),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16)) +
  scale_fill_manual(values = c("gold","forestgreen","blue")) +
  scale_x_discrete(labels = c("Agricultural","Forested","Industrial")) 
ggsave("outliers_boxplot.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_carbon_ISFORT")

# Cleveland dotplot 
ggplot(data = carb, aes(x = perc_C, y = order)) +
  geom_point(aes(color = legacy), shape = 16, size = 2) + 
  labs(x = "\nSoil carbon",
       y = "Order of the data\n",
       color = "Historical land-use") + 
  theme_gray() +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12)) +
  scale_color_manual(values = c("goldenrod","forestgreen","blue"), labels = c("Agricultural", "Forested", "Industrial"))
ggsave("outliers_dotplot.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_carbon_ISFORT")


## COLLINEARITY ----------------------------------------------------------------

# Sub-setting only continuous variables of interest
carb_subset <- carb[,c(6:8,10,12,14)]

# Correlation matrix 
ggcorrplot(cor(carb_subset),
           outline.color = "white",
           colors = c("#FDE725","#20A387","#39568C"),
           lab = TRUE)
ggsave("corr_matrix.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_carbon_ISFORT")


## FITTING THE MODEL -----------------------------------------------------------

# Setting model reference 
carb$legacy <- relevel(carb$legacy, ref = "agriculture") 
contrasts(carb$legacy)

# Removing observations due to human error
carb <- carb[-c(116,139),]
  # During soil preparation for granulometry analysis, samples FOR3-LOW3 & FOR6-LOW3 were accidentally mixed together
  # Therefore, both samples are compromised

# Model
mod_carb <- lmer(perc_C ~ legacy + bulk_hyb + age + perc_OM + perc_clay + (1|site_id), data = carb, REML = TRUE)


## GOODNESS-OF-FIT -------------------------------------------------------------

# Calculating pseudo-R2
  # Marginal R2 represents variance explained by fixed effects
  # Conditional R2 represents variance explained by entire model
r.squaredGLMM(mod_carb)
  # R2c = 0.4086645


## MODEL SUMMARY AND SIGNIFICANCE ----------------------------------------------

# Summary of model statistics
summary(mod_carb)

# Test of effects: KR approximation
anova(mod_carb, type = 3, ddf = "Kenward-Roger")
  # Legacy is not significant (p = 0.47272)
  # Bulk density is significant (p = 0.00241)
  # Organic matter content is significant (p = 2.291e-05)


## MODEL DIAGNOSTICS -----------------------------------------------------------

# Checking for violated model assumptions
check_model(mod_carb, check = c("qq","homogeneity"), residual_type = "normal")
ggsave("model_check.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_carbon_ISFORT")

# Simulating data
simul_output <- (simulateResiduals(fittedModel = mod_carb))
plot(simul_output) 

# Checking homoskedasticity graphically
res <- resid(mod_carb)
plot(fitted(mod_carb), res)
abline(0,0)

# Checking residual normality graphically
qqnorm(res)
qqline(res)

# Check for model independence
e <- resid(mod_carb)
durbinWatsonTest(e)
  #  2.113018
acf(e)


## VISUALIZING MODEL -----------------------------------------------------------

carb$predict_carb <- predict(mod_carb, type = "response", newdata = carb)
carb$legacy <- factor(carb$legacy, levels = c("agriculture", "industrial", "forested")) 

# Graphing model predictions, boxplot
ggplot(carb, aes(x = legacy, y = predict_carb, fill = legacy)) +
  geom_boxplot() +
  geom_jitter(shape = 16, size = 1.5, position = position_jitter(0.2)) +
  theme_grey() +
  labs(y = "Predicted %C",
       x = "\nHistorical land-use") +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") +
  scale_x_discrete(labels = c("Agricultural","Industrial","Forested")) + 
  scale_fill_manual(values = c("gold","blue","forestgreen"))  
ggsave("glmm_result1.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_carbon_ISFORT")

# Visualizing fixed effects
require(visreg)

legs <- c(
  `agriculture` = "Agricultural",
  `industrial` = "Industrial",
  `forested` = "Forested")

visreg(mod_carb, "bulk_hyb", by = "legacy", gg = TRUE) +
  theme_grey() + 
  labs(x = expression(paste(rho)[b]~(gm^-3)),
       y = "Predicted %C") +
  geom_point(aes(fill = legacy)) +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        strip.text = element_text(size = 18, color = "black"),
        legend.position = "none") +
  facet_wrap(legacy ~ ., labeller = as_labeller(legs)) 
ggsave("visreg_contrast1.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_carbon_ISFORT")

v <- visreg(mod_carb, "bulk_hyb", by = "legacy", plot = FALSE)
ggplot(v$fit, aes(bulk_hyb, visregFit, fill = legacy)) +
  geom_line(aes(col = legacy), linewidth = 1) +
  geom_point(data = carb, mapping = aes(x = bulk_hyb, y = perc_C)) + 
  labs(y = "Predicted %C",
       x = expression(paste(rho)[b]~(gm^-3))) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") +
  scale_color_manual(values = c("goldenrod","blue","forestgreen"))
ggsave("visreg_contrast2.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_carbon_ISFORT")

v <- visreg(mod_carb, "perc_OM", by = "legacy", plot = FALSE)
ggplot(v$fit, aes(perc_OM, visregFit, fill = legacy)) +
  geom_line(aes(col = legacy), linewidth = 1) +
  geom_point(data = carb, mapping = aes(x = perc_OM, y = perc_C)) + 
  labs(y = "Predicted %C",
       x = "%OM") +
  theme_bw() +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") +
  scale_color_manual(values = c("goldenrod","blue","forestgreen"))
ggsave("visreg_contrast3.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_carbon_ISFORT")

