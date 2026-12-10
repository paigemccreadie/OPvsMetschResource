# Standalone combined analysis for the resource quantity (Experiment 1)
# and resource quality (Experiment 2) datasets.
#
# Experiment 1 objects use the _mkd suffix. Experiment 2 uses the original
# names, so the two analyses can run consecutively in one workspace.

setwd("~/Library/CloudStorage/OneDrive-UCB-O365/Umich/Umich R files/Thesis/OPvsMetschResource/Full_analysis_OPvsMetschResource")

###################### EXPERIMENT 1: RESOURCE QUANTITY ########################

library(readxl)
library(ggplot2)
library(survival)
library(ggpubr)
library(survminer) 
library(bdsmatrix) 
library(coxme)
library(plyr) 
library(lattice)
library(Rmisc)
library(emmeans)
library(dplyr) 
library(carData)
library(car) 
library(ARTool)
library(emmeans)
library(tidyr)
library(forecast)
library(zoo) 
library(gridExtra)
library(ggpattern)

###################### DATA IMPORT AND SUBSETTING ##############################

gut_penetration_mkd <- read.csv("gut_penetration_mkd.csv") #load data
gut_penetration_mkd <- subset(gut_penetration_mkd, exptime == "early")
gut_penetration_mkd$spores <- gut_penetration_mkd$penup + gut_penetration_mkd$pendw
gut_penetration_mkd$spores <- as.numeric(gut_penetration_mkd$spores)
gut_penetration_mkd$coinfected <- ifelse(
    gut_penetration_mkd$parasite == "MG_MET",
    "coinf",
    "single"
)
gut_penetration_mkd$group <- interaction(
    gut_penetration_mkd$parasite,
    gut_penetration_mkd$food,
    gut_penetration_mkd$coinfected,
    sep = "_"
)

mortality_mkd <- read.csv("mortality_mkd.csv") #load data
mortality_mkd$lifespan <- as.numeric(mortality_mkd$lifespan)
mortality_mkd$food <- as.factor(mortality_mkd$food)
mortality_mkd$parasite <- as.factor(mortality_mkd$parasite)
mortality_mkd$rep <- as.character(mortality_mkd$rep)
mortality_filtered_mkd <- subset(mortality_mkd, parasite %in% c("MET", "MG_MET"))
mortality_filtered_mkd$parasite <- droplevels(mortality_filtered_mkd$parasite)

reproduction_mkd <- read.csv("reproduction_mkd.csv") #load data
reproduction_mkd$age <- as.numeric(reproduction_mkd$age)
reproduction_mkd$NB <- as.numeric(reproduction_mkd$NB)
reproduction_mkd$rep <- as.character(reproduction_mkd$rep)
reproduction_mkd$parasite <- as.factor(reproduction_mkd$parasite)
reproduction_mkd$food <- as.factor(reproduction_mkd$food)
reproduction_mkd <- subset(reproduction_mkd, parasite %in% c("MET", "MG_MET"))

totbabies_mkd <- reproduction_mkd %>%
    group_by(food, parasite, rep) %>%
    summarise(
        totbabies_mkd = sum(NB),
        .groups = "drop"
    ) %>%
    as.data.frame()

totbabies_mkd <- na.omit(totbabies_mkd)

metsch_infection_mkd <- read.csv("metsch_infection_MKD.csv") #load data
metsch_infection_mkd$food <- as.factor(metsch_infection_mkd$food)
metsch_infection_mkd$parasite <- as.factor(metsch_infection_mkd$parasite)
metsch_infection_mkd$rep <- as.character(metsch_infection_mkd$rep)

subset_metsch_exposure_mkd <- subset(
    metsch_infection_mkd,
    parasite %in% c("MET", "MG_MET")
)

combined_df_mort_mkd <- merge(
    mortality_filtered_mkd,
    subset_metsch_exposure_mkd,
    by = c("parasite", "food", "rep")
)
infected_df_mort_mkd <- combined_df_mort_mkd[combined_df_mort_mkd$M > 5, ]

combined_df_mkd <- merge(
    totbabies_mkd,
    subset_metsch_exposure_mkd,
    by = c("parasite", "food", "rep")
)
infected_df_mkd <- combined_df_mkd[combined_df_mkd$M > 5, ]

InfNoZero_mkd <- subset(subset_metsch_exposure_mkd, !is.na(MetschAll) & M > 0)
InfNoZero_mkd$parasite <- factor(InfNoZero_mkd$parasite)
InfNoZero_mkd$food <- factor(InfNoZero_mkd$food)
InfNoZero_mkd$M <- as.numeric(InfNoZero_mkd$M)


###################### GUT PENETRATION ########################################

gut_penetration_mkd$penetrating <- gut_penetration_mkd$penup+gut_penetration_mkd$pendw



hist(gut_penetration_mkd$penetrating,
     main = "Histogram of Spore Counts",
     xlab = "Spores",
     ylab = "Frequency",)

M1_mkd<-lm(penetrating~parasite*food, data = gut_penetration_mkd) # creates linear model 
anova(M1_mkd) # prints stats

average_attacking_food_mkd <- gut_penetration_mkd %>%
  group_by(food) %>%
  summarize(attaching = mean(penetrating, na.rm = TRUE))
print(average_attacking_food_mkd)

average_attacking_para_mkd <- gut_penetration_mkd %>%
    group_by(parasite) %>%
    summarize(attaching = mean(penetrating, na.rm = TRUE))
print(average_attacking_para_mkd)

op_mkd <- par(mfrow = c(2, 2)) # following three lines create diagnostic plots on non square rooted value
plot(M1_mkd)             
par(op_mkd) 


gptemp_mkd<-na.omit(gut_penetration_mkd) # removes all NAs from the database (necessary for summarySE)
gptempSE_mkd<-summarySE(data=gptemp_mkd,measurevar = 'spores', groupvars = c('food','parasite'))



SVP2_mkd <- ggplot(gut_penetration_mkd, aes(x = food, y = penetrating, fill = interaction(parasite, food), pattern= coinfected)) + 
    geom_violin_pattern(
        position = position_dodge(.8),
        alpha = 0.8,
        pattern_fill = "grey30",
        pattern_angle = 45,
        pattern_density = 0.15,
        pattern_spacing = 0.05
    ) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2,
                 position = position_dodge(.8), color = "white") +
    scale_fill_manual(
        values = c('#09753f','#09753f','#a3d952','#a3d952'),
        labels = c("AM High","OP/AM High","AM Low","OP/AM Low"),
        guide = "none"
    ) +
    
    scale_pattern_manual(
        name = "Parasite",
        values = c(single = "none", coinf = "stripe"),
        labels = c("AM", "OP/AM")
    ) +
    
    guides(
        pattern = guide_legend(
            override.aes = list(
                fill = "white",
                colour = "black",
                pattern_fill = "black",
                pattern = c("none","stripe"),
                pattern_density = 0.4,
                pattern_spacing = 0.02
            )
        )
    )+
    ylab(expression(atop(italic(A.~monospora)~"attacking spores"))) +
    xlab("Food") +
    scale_y_continuous(limits = c(0, 10), expand = c(0, 0)) +
    theme_classic() +
    ggtitle("Experiment 1") +
    theme(
        plot.title = element_text(hjust = 0.5, size=24 ), 
        axis.text = element_text(size = 20, colour = "black"),
        axis.title.x = element_text(size = 20, colour = "black"),
        axis.title.y = element_text(size = 20, colour = "black"),
        legend.position = c(1,0.95),
        legend.justification = c("right", "top"),
        legend.background = element_rect(fill = "transparent", color = NA),
        legend.title = element_text(size = 16),
        legend.text  = element_text(size = 14)
    ) +    
geom_text(aes(x = 0.5, y = 9, label = "A)"), size = 6)

        
ggsave("SVP2_MKD.png", SVP2_mkd, width = 8, height = 8) # exports the plot to .png
SVP2_mkd

if (exists("testSVP1")) {
    spore_plots_mkd <- grid.arrange(SVP2_mkd, testSVP1, ncol = 2) #arrange the plots
    ggsave("spore_plots_mkd.png", plot = spore_plots_mkd, width = 16, height = 8) # exports the plot
}


################# MORTALITY ####################################################

cox2_mkd<- coxph(Surv(lifespan,status) ~ parasite*food, data = infected_df_mort_mkd) # setting up cox model
Anova(cox2_mkd) # prints stats

hist(infected_df_mort_mkd$lifespan,
     main = "Histogram of infected mortality_mkd",
     xlab = "lifespan",
     ylab = "Frequency",)

LM_filtered_MKD_mkd<- # produces Kaplan-Meier plot for Ank Food treatments
  ggsurvplot(survfit(Surv(lifespan,   status) ~ parasite +food, data = infected_df_mort_mkd),
             conf.int=F,
             xlim = c(0, 25),
             linetype = "parasite"
             )
LM_filtered_MKD_mkd$plot<-LM_filtered_MKD_mkd$plot+
  ggplot2::annotate("text", 
                    x = 10, y = 0.2, # x and y coordinates of the text
                    label = "",size = 10)+
    scale_color_manual(values = c('#09753f', '#a3d952', '#09753f', '#a3d952'), 
                       labels = c("AM High", "AM Low", "OP/AM High", "OP/AM Low")) +
  xlab("Day")+
  ylab("Survival probability")+
  ggtitle("Experiment 1\n Infected with AM")+
  scale_y_continuous(limits=c(0,1.05),expand = c(0,0))+
  scale_x_continuous(limits = c(0,25), expand = expansion(mult = c(0.05, 0.07)))+
    scale_linetype_manual(values = c("MET" = "solid",
                                     "MG_MET" = "22"))+
    guides(
        color = guide_legend(
            override.aes = list(
                linetype = c("solid","solid","22","22"),
                size = 1.4
            )
        ),
        linetype = "none"
    ) +
  theme(legend.text = element_text(size = 7),
        legend.title = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 15),
        legend.position = c(0.21, 0.21),
        axis.text.x = element_text(colour = "black", size = 15),
        axis.text.y = element_text(color = "black",size = 15),
        axis.title.x = element_text(color = "black", size = 15),
        axis.title.y = element_text(colour = "black", size = 15))+
    geom_text(aes(x = 2.5, y = 0.9, label = "A)"), size = 6)

ggsave("Kaplan_Meier_Plot_MKD.png", plot = LM_filtered_MKD_mkd$plot, width = 9, height = 6, units = "in", dpi = 300)
LM_filtered_MKD_mkd

############################ REPRODUCTION ######################################

str(reproduction_mkd)
summary(reproduction_mkd)

hist(reproduction_mkd$NB,
     main = "Histogram of totbabies_mkd",
     xlab = "babies",
     ylab = "Frequency",)

average_totbabies_mkd <- totbabies_mkd %>%
  group_by(food, parasite) %>%
  summarize(average_totbabies_mkd = mean(totbabies_mkd, na.rm = TRUE))
print(average_totbabies_mkd)

# instead of using the column MetschInfectious or MetschAll I used
# the number of spores because there are instances that are marked as infected
# but the number of spores there is super low and so I am guessing they weren't really
#infected, probably rather contaminated

repM3_mkd <- glm(totbabies_mkd ~ parasite * food, family = poisson, data = infected_df_mkd)
op_mkd <- par(mfrow = c(2, 2))                         # diagnostic plots
plot(repM3_mkd)            
par(op_mkd)
Anova(repM3_mkd, type = 2)

emmeans(repM3_mkd, pairwise ~ parasite * food)

totbabies_SE_mkd<-summarySE(data = infected_df_mkd, measurevar = "totbabies_mkd", groupvars = c("food","parasite"), na.rm=T)
totbabies_SE_mkd <- na.omit(totbabies_SE_mkd)

# Create the plot with the filtered data
R3_mkd <- ggplot(totbabies_SE_mkd, aes(
    x = food, y = totbabies_mkd,
    fill = interaction(parasite, food),
    shape = interaction(parasite, food)
)) +
    geom_errorbar(aes(ymin=totbabies_mkd-se, ymax=totbabies_mkd+se), colour="black", width=.3, position=position_dodge(0.4)) +
    geom_point(position=position_dodge(0.4), size=4)+
    scale_y_continuous(limits = c(0,40), expand = c(0,0))+
    xlab("Food")+
    ylab("Lifetime offspring production")+
    ggtitle("Experiment 1\n Infected with AM")+
    scale_x_discrete(labels=c("High","Low"))+
    theme_classic()+
    theme(axis.text = element_text(size = 15, colour = "black"),
          axis.title.x = element_text(size = 15, colour = "black"),
          axis.title.y = element_text(size = 15, colour = "black"),
          plot.title = element_text(hjust = 0.5, size = 20),
          legend.title = element_text(size = 5, colour = "black"),
          legend.text = element_text(size = 10, color = "black"),
          legend.position = c(0.8, 0.8)
    ) +
    scale_fill_manual(
        name = "",
        labels = c("AM High", "OP/AM High", "AM Low", "OP/AM Low"),
        values = c("#09753f", "#09753f", "#a3d952", "#a3d952")
    ) +
    scale_shape_manual(
        name = "",
        labels = c("AM High", "OP/AM High", "AM Low", "OP/AM Low"),
        values = c(21, 24, 21, 24)
    ) +
    annotate("text", x = 0.6, y = 38, label = "A)", size = 6)

ggsave( "Reproduction_MKD.png", plot = R3_mkd, width = 4, height = 4) # exports the plot
R3_mkd

####################### PREVALENCE AND BURDEN ##################################

#### INFECTION PROBABILITY ####
prevM1_mkd<-glm(MetschAll~parasite*food,family = binomial(link = "logit"),data = subset_metsch_exposure_mkd) # global binomial glm model with interaction
prevM1_mkd
Anova(prevM1_mkd)


prevSE_mkd<-summarySE(data = subset_metsch_exposure_mkd, measurevar = "MetschAll", groupvars = c("parasite", "food"), na.rm = T)
# the line above summarizes data within treatments and calculates sd, se and ci

S2_mkd<- # makes the plot
  ggplot(prevSE_mkd, aes(x=food, y=MetschAll, fill=interaction(parasite,food), shape = interaction(parasite,food),
                     #alpha = food
                     )) + 
  geom_line(position=position_dodge(.4))+
  scale_alpha_discrete(range = c(1, 0.5))+
  geom_errorbar(aes(ymin=MetschAll-ci, ymax=MetschAll+ci), width=.2, 
                position=position_dodge(.4)) + 
  scale_y_continuous(limits = c(-0.041,1.1))+
  ylab(expression(atop(italic(A.~monospora), "infection probability")))+
  xlab("Food")+
  ggtitle("Experiment 1\nInfection Probability")+
  scale_x_discrete(labels=c("High","Low"))+
  geom_point(position=position_dodge(.4), size=4)+
  theme_classic()+
  theme_classic() +
  theme(plot.margin = margin(20, 0, 0, 0),
    axis.text = element_text(size = 15, colour = "black"),
    axis.title.x = element_text(size = 15, colour = "black"),
    axis.title.y = element_text(size = 15, colour = "black"),
    plot.title = element_text(hjust = 0.5, size = 15),
    legend.title = element_text(size = 15, colour = "black"), 
    legend.text = element_text(size = 10, color = "black"),
    legend.position = c(0.7,0.3) 
  ) +
    scale_fill_manual(
        name = "",
        labels = c("AM High", "OP/AM High", "AM Low", "OP/AM Low"),
        values = c("#09753f", "#09753f", "#a3d952", "#a3d952")
    ) +
    scale_shape_manual(
        name = "",
        labels = c("AM High", "OP/AM High", "AM Low", "OP/AM Low"),
        values = c(21, 24, 21, 24) 
    ) +
    geom_text(aes(x = 0.6, y = 0.95, label = "A)"), size = 6)
S2_mkd # prints the plot

ggsave("metsch_infection_prob_MKD.png", plot = S2_mkd, width = 4, height = 4) # exports the plot

#### MATURE SPORES BURDEN ####
#InfNoZero_mkd<-InfNoZero_mkd[,-which(names(InfNoZero_mkd) == "X")]
#InfNoZero_mkd<-InfNoZero_mkd[,-which(names(InfNoZero_mkd) == "X.1")]

par(mfrow=c(1,1))
hist(InfNoZero_mkd$M,
     main = "Histogram of Metsch Spores",
     xlab = "Spores",
     ylab = "Frequency",
     breaks=10)

mature_burden2_mkd<-lm(M~parasite*food,data=InfNoZero_mkd) # creates a linear model
summary(mature_burden2_mkd) # prints stats


op_mkd <- par(mfrow = c(2, 2)) 
plot(mature_burden2_mkd)             
par(op_mkd)


metsch_infection_matureSE_mkd<-summarySE(data = InfNoZero_mkd, measurevar = "M", groupvars = c("parasite", "food"), na.rm=T)
# the line above summarizes data within treatments and calculates sd, se and ci

# Create the plot with all 4 groups for consistency but the analysis is on treatment
S3_mkd <- ggplot(metsch_infection_matureSE_mkd, aes(
  x = food, y = M,
  fill = interaction(parasite, food),
  shape = interaction(parasite, food)
)) + 
  geom_errorbar(aes(ymin=M-se, ymax=M+se), colour="black", width=.3, position=position_dodge(0.4)) +
  geom_point(position=position_dodge(0.4), size=4)+
  scale_y_continuous(limits = c(0,100), expand = c(0,0))+
  ylab(expression(atop(italic(A.~monospora)~"mature spore", "burden x10,000")))+
  xlab("Food")+
  ggtitle("Experiment 1\nSpore Burden")+
    scale_x_discrete(labels=c("High","Low"))+
  theme_classic()+
  theme(plot.margin = margin(20, 0, 0, 0),
        axis.text = element_text(size = 15, colour = "black"),
        axis.title.x = element_text(size = 15, colour = "black"),
        axis.title.y = element_text(size = 15, colour = "black"),
        plot.title = element_text(hjust = 0.5, size = 15),
        legend.title = element_text(size = 5, colour = "black"),
        legend.text = element_text(size = 10, color = "black"),
        legend.position = c(0.3,0.3) 
  ) +
  scale_fill_manual(
    name = "",
    labels = c("AM High", "OP/AM High", "AM Low", "OP/AM Low"),
    values = c("#09753f", "#09753f", "#a3d952", "#a3d952")
  ) +
  scale_shape_manual(
    name = "",
    labels = c("AM High", "OP/AM High", "AM Low", "OP/AM Low"),
    values = c(21, 24, 21, 24)
  )  +
    geom_text(aes(x = 0.6, y = 92, label = "C)"), size = 6)

ggsave("spores_mkd.png", plot = S3_mkd, width = 4, height = 4) # exports the plot
S3_mkd


###################### EXPERIMENT 2: RESOURCE QUALITY #########################

library(readxl)
library(ggplot2)
library(survival)
library(ggpubr)
library(survminer) 
library(bdsmatrix) 
library(coxme)
library(plyr) 
library(lattice)
library(Rmisc)
library(emmeans)
library(dplyr) 
library(carData)
library(car) 
library(ARTool)
library(emmeans)
library(tidyr)
library(forecast)
library(zoo) 
library(gridExtra)
library(ggpattern)
###################### DATA IMPORT AND SUBSETTING ##############################


gut_penetration <- read.csv("penetration.csv") #read-in data
gut_penetration$coinfected <- ifelse(
    gut_penetration$parasite == "MicG/Metsch",
    "coinf",
    "single"
)
gut_penetration$food<-as.factor(gut_penetration$food)
gut_penetration$parasite<-as.factor(gut_penetration$parasite)

mortality <- read.csv("mortality.csv") #load data
mortality$lifespan<-as.numeric(mortality$lifespan) #lifespan as numeric
mortality$metsch_infection<-as.factor(mortality$metsch_infection) #infection as factor
mortality$food<-as.factor(mortality$food) # food as factor
mortality$parasite<-as.factor(mortality$parasite) # parasite as factor

mortality_subset_inf <- subset(
    mortality,
    parasite %in% c("Metsch", "MicG/Metsch") & metsch_infection == 1
)
mortality_subset_uninf <- subset(
    mortality,
    parasite %in% c("Metsch", "MicG/Metsch") & metsch_infection == 0
)
mortality_subset_inf$parasite <- droplevels(mortality_subset_inf$parasite)
mortality_subset_uninf$parasite <- droplevels(mortality_subset_uninf$parasite)

totbabies_metsch <- read.csv("totbabies_metsch.csv") #load data
totbabies_metsch$metsch_infection <- as.factor(totbabies_metsch$metsch_infection) #mestch infection as factor
totbabies_metsch$parasite <- factor(totbabies_metsch$parasite) #parasite as factor
totbabies_metsch$food <- factor(totbabies_metsch$food) #food as factor

subset_totbabies_inf <- subset(
    totbabies_metsch,
    metsch_infection == "1" & (parasite == "Metsch" | parasite == "MicG/Metsch")
)
subset_totbabies_uninf <- subset(
    totbabies_metsch,
    metsch_infection == "0" & (parasite == "Metsch" | parasite == "MicG/Metsch")
)

metsch_infection <- read.csv("metsch_infection.csv") #load data
metsch_infection$Mature<-as.numeric(metsch_infection$mature) # changes n. of mature spores into numeric
metsch_infection$infected<-as.numeric(metsch_infection$infected) # changes effective infection score into numeric
metsch_infection$food<-as.factor(metsch_infection$food) # changes food into factor
metsch_infection$parasite<-as.factor(metsch_infection$parasite) # changes parasite into factor
subset_metsch_exposure <- subset(metsch_infection, (parasite == "Metsch" | parasite == "MicG/Metsch")) #subsets data into only those exposed to metsch

InfNoZero <- subset(subset_metsch_exposure, !is.na(infected) & mature > 0) #subests data to only include infected individuals
InfNoZero$parasite <- factor(InfNoZero$parasite) #parasite as factor
InfNoZero$food <- factor(InfNoZero$food) #food as factor

food_label_expressions <- c(
  Ank = expression(italic(A.~falcatus)),
  CYA = expression(italic(M.~aeruginosa))
)

pathogen_label_expressions <- c(
  expression("AM"~italic(A.~falcatus)),
  expression("OP/AM"~italic(A.~falcatus)),
  expression("AM"~italic(M.~aeruginosa)),
  expression("OP/AM"~italic(M.~aeruginosa))
)
survival_label_expressions <- c(
  expression("AM"~italic(A.~falcatus)),
  expression("AM"~italic(M.~aeruginosa)),
  expression("OP/AM"~italic(A.~falcatus)),
  expression("OP/AM"~italic(M.~aeruginosa))
)

# Explicitly map legend order to parasite and food strata so color and line
# type match the treatment labels in the Experiment 2 survival plots.
exp2_survival_strata <- c(
  "parasite=Metsch, food=Ank",
  "parasite=Metsch, food=CYA",
  "parasite=MicG/Metsch, food=Ank",
  "parasite=MicG/Metsch, food=CYA"
)
exp2_survival_colors <- c(
  "parasite=Metsch, food=Ank" = "#09753f",
  "parasite=Metsch, food=CYA" = "#8fdbf2",
  "parasite=MicG/Metsch, food=Ank" = "#09753f",
  "parasite=MicG/Metsch, food=CYA" = "#8fdbf2"
)

###################### GUT PENETRATION ########################################

hist(gut_penetration$spores_piercing, #visualize distribution of data in a histogram
     main = "Histogram of Spore Counts",
     xlab = "Spores",
     ylab = "Frequency",)

M2<-glm(spores_piercing~parasite*food, data = gut_penetration, family= poisson) # creates generalized linear model 
summary(M2)# prints stats


average_attacking <- gut_penetration %>% #calcualtes average number of attacking spores by group
  group_by(food) %>%
  summarize(attaching = mean(spores_piercing, na.rm = TRUE))
print(average_attacking)

op <- par(mfrow = c(2, 2)) # creates diagnostic plots
plot(M2)             
par(op) 
library(glmmTMB)
M3<-glmmTMB(spores_piercing~parasite*food, data = gut_penetration, family= nbinom2()) # creates generalized linear model
summary(M3)
hist(resid(M3))
library(DHARMa)
# Simulate residuals for your model
simulationOutput <- simulateResiduals(fittedModel = M3)

# Generate QQ plot
plotQQunif(simulationOutput)

library(ARTool)
M4<-art(spores_piercing~parasite*food, data = gut_penetration)
anova(M4)

gptemp<-na.omit(gut_penetration) # removes all NAs from the database (necessary for summarySE)
gptempSE<-summarySE(data=gptemp,measurevar = 'spores_piercing', groupvars = c('food','parasite')) #summary statistics for attacking spores data

testSVP1 <- ggplot(
    gut_penetration, 
    aes(
        x = food, 
        y = spores_piercing, 
        fill = interaction(parasite, food),
        pattern = coinfected
    )
) +
    geom_violin_pattern(
        position = position_dodge(.8),
        alpha = 0.8,
        pattern_fill = "grey30",
        pattern_angle = 45,
        pattern_density = 0.15,
        pattern_spacing = 0.05
    ) +
    stat_summary(
        fun = mean, geom = "point", shape = 23, size = 2,
        position = position_dodge(.8), color = "white"
    ) +
    scale_fill_manual(
        values = c('#09753f','#09753f','#8fdbf2','#8fdbf2'),
        labels = pathogen_label_expressions,
        name = "Pathogen"
    ) +
    scale_pattern_manual(values = c(single = "none", coinf = "stripe")) +
    ylab("") +
    xlab("Food") +
    scale_x_discrete(labels = food_label_expressions) +
    theme_classic() +
    ggtitle("Experiment 2") +
    scale_y_continuous(limits = c(0,5.05), expand = c(0,0)) +
    theme(
        plot.title = element_text(hjust = 0.5, size = 24),
        axis.text = element_text(size = 20, colour = "black"),
        axis.title = element_text(size = 20, colour = "black"),
        legend.position = "none"
    ) +
    geom_text(aes(x = 0.5, y = 4.7, label = "B)"), size = 6)

ggsave("testSVP1.png", testSVP1, width = 8, height = 8) # exports the plot to .png
testSVP1

################# MORTALITY ####################################################
average_lifespan <- mortality_subset_inf %>% #calculates average lifespan by parasite and food for infected animals
  group_by(food, parasite, ) %>%
  summarize(average_lifespan = mean(lifespan, na.rm = TRUE))
print(average_lifespan)

average_lifespan <- mortality_subset_inf %>% #calculates average lifespan by parasite and food for infected animals
  group_by(food) %>%
  summarize(average_lifespan = mean(lifespan, na.rm = TRUE))
print(average_lifespan)

cox_inf<- coxph(Surv(lifespan) ~ parasite*food, data = mortality_subset_inf) # setting up cox model
Anova(cox_inf) # prints stats

cox_uninf<- coxph(Surv(lifespan) ~ parasite*food, data = mortality_subset_uninf) # setting up cox model
Anova(cox_uninf) # prints stats


LM_inf2 <- # produces Kaplan-Meier plot for infected subset
    ggsurvplot( 
        survfit(Surv(lifespan, status) ~ parasite + food, data = mortality_subset_inf),
        conf.int = FALSE,
        xlim = c(0, 25),  # Ensure consistency
        linetype= "parasite"
    )

LM_inf2$plot <- LM_inf2$plot +
    ggplot2::annotate("text", x = 3, y = 0.9, label = "B)", size = 6) +  # Fix text annotation
    scale_color_manual(values = exp2_survival_colors,
                       breaks = exp2_survival_strata,
                       labels = survival_label_expressions) +
    xlab("Day") +
    ylab("") +
    ggtitle("Experiment 2\nInfected with AM") +
    scale_y_continuous(limits = c(0, 1.05), expand = c(0, 0)) +  
    scale_x_continuous(limits = c(0, 25), expand = c(0.05, 0)) + 
    scale_linetype_manual(values = c("Metsch" = "solid",
                                     "MicG/Metsch" = "22"))+
    guides(
        color = guide_legend(
            override.aes = list(
                linetype = c("solid","solid","22","22"),
                size = 1.4
            )
        ),
        linetype = "none"
    ) + 
    theme(legend.text = element_text(size = 7),
          legend.title = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 15),
          legend.position = c(0.31, 0.21),
          axis.text.x = element_text(colour = "black", size = 15),
          axis.text.y = element_text(color = "black", size = 15),
          axis.title.x = element_text(color = "black", size = 15),
          axis.title.y = element_text(colour = "black", size = 15))

# Save the plot
ggsave("Kaplan_Meier_Plot_Inf2.png", plot = LM_inf2$plot, width = 8, height = 6, units = "in", dpi = 300)
LM_inf2

testLM_uninf<- # produces Kaplan-Meier plot for uninfected subset
    ggsurvplot(survfit(Surv(lifespan,   status) ~ parasite +food, data = mortality_subset_uninf),
               conf.int=F,
               xlim = c(0, 90),
               linetype = "parasite" 
    )
testLM_uninf$plot<-testLM_uninf$plot+
    ggplot2::annotate("text", 
                      x = 10, y = 0.2, # x and y coordinates of the text
                      label = "",size = 10)+
    scale_color_manual(values = exp2_survival_colors,
                       breaks = exp2_survival_strata,
                       labels = survival_label_expressions) +
    
    xlab("Day")+
    ylab("")+
    ggtitle("Experiment 2\nUninfected with AM")+
    scale_y_continuous(limits=c(0,1.05),expand = c(0,0))+
    scale_x_continuous(limits = c(0,90), expand = c(0,0))+
    scale_linetype_manual(values = c("Metsch" = "solid",
                                     "MicG/Metsch" = "22"))+
    guides(
        color = guide_legend(
            override.aes = list(
                linetype = c("solid","solid","22","22"),
                size = 1.4
            )
        ),
        linetype = "none"
    ) +
    theme(
        legend.text = element_text(size = 7),
        legend.title = element_blank(),
        legend.position = c(0.25, 0.21),
        plot.title = element_text(hjust = 0.5, size = 15),
        axis.text.y = element_text(color = "black",size = 15),
        axis.text.x = element_text(color = "black",size = 15),
        axis.title.y = element_text(color = "black",size = 15),
        axis.title.x = element_text(color = "black",size = 15),
        legend.background = element_rect(fill = "transparent", color = NA),
        legend.box.background = element_rect(fill = "transparent", color = NA),
        legend.key = element_rect(fill = "transparent", color = NA)
    )+
    geom_text(aes(x = 4, y = 0.9, label = "C)"), size = 6)

ggsave("Kaplan_Meier_Plot_Uninf.png", plot = testLM_uninf$plot, width = 8.5, height = 6, units = "in", dpi = 300)
testLM_uninf

mortality_plots2 <- grid.arrange(LM_filtered_MKD_mkd$plot, LM_inf2$plot, testLM_uninf$plot, ncol = 3) #arrange the plots

ggsave("Mortality_plots2.png", plot = mortality_plots2, width = 12, height = 4) # exports the plot

############################ REPRODUCTION ######################################

hist(subset_totbabies_inf$totbabies, #visualizes infected subset data with a histogram
     main = "Histogram of totbabies inf",
     xlab = "babies",
     ylab = "Frequency",)

hist(subset_totbabies_uninf$totbabies, #visualizes uninfected data with a histogram
     main = "Histogram of totbabies Uninf",
     xlab = "babies",
     ylab = "Frequency",)



repM_inf <- glm(totbabies ~ parasite * food, family = poisson, data = subset_totbabies_inf) #makes GLM with poisson distribution of infected subset

op <- par(mfrow = c(2, 2)) # diagnostic plots
plot(repM_inf)             
par(op)
Anova(repM_inf, type = 2) #runs Anova on the glm


repM_uninf <- glm(totbabies ~ parasite * food, family = Gamma, data = subset_totbabies_uninf) #makes GLM with poisson distribution of infected subset
op <- par(mfrow = c(2, 2))                        # diagnostic plots
plot(repM_uninf)             
par(op)
Anova(repM_uninf, type = 2)
emmeans_results_uninf <- emmeans(repM_uninf, pairwise ~ parasite * food) #pairwise comparisons
emmeans_results_uninf #prints pairwise comparisons
summary(emmeans_results_uninf$contrasts, adjust = "tukey")

totbabies_SE_inf<-summarySE(data = subset_totbabies_inf, measurevar = "totbabies", groupvars = c("food","parasite"), na.rm=T)

# creates plot with infected subset
R5 <- ggplot(totbabies_SE_inf, aes(
    x = food, y = totbabies,
    fill = interaction(parasite, food),
    shape = interaction(parasite, food)
)) + 
    geom_errorbar(aes(ymin=totbabies-se, ymax=totbabies+se), colour="black", width=.3, position=position_dodge(0.4)) +
    geom_point(position=position_dodge(0.4), size=4)+
    scale_y_continuous(limits = c(0,40), expand = c(0,0))+
    ylab("")+
    xlab("Food")+
    scale_x_discrete(labels = food_label_expressions) +
    ggtitle("Experiment 2\nInfected with AM")+
    theme_classic()+
    theme(axis.text = element_text(size = 15, colour = "black"),
          axis.title.x = element_text(size = 15, colour = "black"),
          axis.title.y = element_text(size = 15, colour = "black"),
          plot.title = element_text(hjust = 0.5, size = 18),
          legend.title = element_text(size = 5, colour = "black"),
          legend.text = element_text(size = 10, color = "black"),
          legend.position = c(0.35,0.25) 
    ) +
    scale_fill_manual(
        name = "",
        labels = pathogen_label_expressions,
        values = c("#09753f", "#09753f", "#8fdbf2", "#8fdbf2")
    ) +
    scale_shape_manual(
        name = "",
        labels = pathogen_label_expressions,
        values = c(21, 24, 21, 24)
    ) +
    geom_text(aes(x = 0.6, y = 38, label = "B)"), size = 6)

ggsave("Reproduction_inf.png", plot = R5, width = 4, height = 4) # exports the plot
R5

totbabies_SE_uninf<-summarySE(data = subset_totbabies_uninf, measurevar = "totbabies", groupvars = c("food","parasite"), na.rm=T)

 # creates plot with uninfected subset
R4 <- ggplot(totbabies_SE_uninf, aes(
  x = food, y = totbabies,
  fill = interaction(parasite, food),
  shape = interaction(parasite, food)
)) + 
  geom_errorbar(aes(ymin=totbabies-se, ymax=totbabies+se), colour="black", width=.3, position=position_dodge(0.4)) +
  geom_point(position=position_dodge(0.4), size=4)+
  scale_y_continuous(limits = c(0,350), expand = c(0,0))+
  xlab("Food")+
  scale_x_discrete(labels = food_label_expressions) +
  ylab("")+
  ggtitle("Experiment 2\nUninfected with AM")+
  theme_classic()+
  theme(axis.text = element_text(size = 15, colour = "black"),
        axis.title.x = element_text(size = 15, colour = "black"),
        axis.title.y = element_text(size = 15, colour = "black"),
        plot.title = element_text(hjust = 0.5, size = 18),
        legend.title = element_text(size = 5, colour = "black"),
        legend.text = element_text(size = 10, color = "black"),
        legend.position = c(0.7,0.8)
  ) +
  scale_fill_manual(
    name = "",
    labels = pathogen_label_expressions,
    values = c("#09753f", "#09753f", "#8fdbf2", "#8fdbf2")
  ) +
  scale_shape_manual(
    name = "",
    labels = pathogen_label_expressions,
    values = c(21, 24, 21, 24)
  ) +
  geom_text(aes(x = 0.6, y = 320, label = "C)"), size = 6) 

ggsave("Reproduction_uninf.png", plot = R4, width = 5, height = 4) # exports the plot
R4



reproduction_plots <- grid.arrange(R3_mkd, R5, R4, ncol = 3) #arranges plots
ggsave("Reproduction_plots.png", plot = reproduction_plots, width = 12, height = 4) # exports the plots

####################### PREVALENCE AND BURDEN ##################################

#### INFECTION PROBABILITY ####
prevM1<-glm(infected~parasite*food,family = binomial(link = "logit"),data = subset_metsch_exposure) # makes global binomial glm model with interaction
prevM1
Anova(prevM1)


prevSE<-summarySE(data = subset_metsch_exposure, measurevar = "infected", groupvars = c("parasite", "food"), na.rm = T) #summarizes data within treatments and calculates sd, se and ci

S4<- # makes the plot
  ggplot(prevSE, aes(x=food, y=infected, fill=interaction(parasite,food), shape = interaction(parasite,food),
                     #alpha = food
                     )) + 
  geom_line(position=position_dodge(.4))+
  scale_alpha_discrete(range = c(1, 0.5))+
  #guides(fill=guide_legend("Parasite"), alpha = "none")+
  #expand_limits(y=c(0,4))+
  geom_errorbar(aes(ymin=infected-ci, ymax=infected+ci), width=.2, 
                position=position_dodge(.4)) + 
  scale_y_continuous(limits = c(-0.041,1.1))+
  ylab("A. monospora \n infection probability")+
  xlab("Food")+
  ggtitle("Experiment 2\nInfection Probability")+
  scale_x_discrete(labels = food_label_expressions)+
  geom_point(position=position_dodge(.4), size=4)+
  theme_classic()+
  theme_classic() +
  theme(plot.margin = margin(20, 0, 0, 0),
    axis.text = element_text(size = 15, colour = "black"),
    axis.title.x = element_text(size = 15, colour = "black"),
    axis.title.y = element_text(size = 15, colour = "black"),
    plot.title = element_text(hjust = 0.5, size = 15),
    legend.title = element_text(size = 15, colour = "black"), 
    legend.text = element_text(size = 10, color = "black"),
    legend.position = c(0.7,0.7) # Adjusted argument
  ) +
  scale_fill_manual(
    name = "",
    labels = pathogen_label_expressions,
    values = c("#09753f", "#09753f", "#8fdbf2", "#8fdbf2")
  ) +
  scale_shape_manual(
    name = "",
    labels = pathogen_label_expressions,
    values = c(21, 24, 21, 24)
  ) +
    geom_text(aes(x = 0.6, y = 0.95, label = "B)"), size = 6)
S4 # prints the plot

ggsave("metsch_infection_prob.png", plot = S4, width = 4, height = 4) # exports the plot

#### MATURE SPORES BURDEN ####

hist(InfNoZero$mature, #visualizes spore data with a histogram
     main = "Histogram of Metsch Spores",
     xlab = "Spores",
     ylab = "Frequency",)


#taking out the category wioth only one infected animal because you can't compare without error bars?
#making 3 separate cetegories by combining food and parasite and then removing the category with one infected made unique "treatment" with the food and parasite combinations

InfNoZero$treatment <- paste(InfNoZero$parasite,InfNoZero$food, sep="_") #creates new variable called treatment that is a combination of parasite and food
InfNoZero.analysis<-InfNoZero[!InfNoZero$treatment == "MicG/Metsch_CYA",] #removes MicG/Metsch_CYA because it only had one observation

mature_burden2<-glm(mature~treatment,data=InfNoZero.analysis) # creates generalized linear model w/ treatment
Anova(mature_burden2)

emmeans(mature_burden2,pairwise ~ treatment) #pairwise comparison

op <- par(mfrow = c(2, 2)) #diagnostic plots
plot(mature_burden2)             
par(op)


metsch_infection_matureSE<-summarySE(data = InfNoZero, measurevar = "mature", groupvars = c("parasite", "food"), na.rm=T) #summarizes data within treatments and calculates sd, se and ci


# Create the plot with all 4 groups for consistency but the analysis is only on treatment
S5 <- ggplot(metsch_infection_matureSE, aes(
  x = food, y = mature,
  fill = interaction(parasite, food),
  shape = interaction(parasite, food)
)) + 
  geom_errorbar(aes(ymin=mature-se, ymax=mature+se), colour="black", width=.3, position=position_dodge(0.4)) +
  geom_point(position=position_dodge(0.4), size=4)+
  scale_y_continuous(limits = c(0,200), expand = c(0,0))+
  ylab("A. monospora mature spore\nburden x10,000")+
  xlab("Food")+
  scale_x_discrete(labels = food_label_expressions) +
  ggtitle("Experiment 2\nSpore Burden")+
  theme_classic()+
  theme(plot.margin = margin(20, 0, 0, 0),
        axis.text = element_text(size = 15, colour = "black"),
        axis.title.x = element_text(size = 15, colour = "black"),
        axis.title.y = element_text(size = 15, colour = "black"),
        plot.title = element_text(hjust = 0.5, size = 15),
        legend.title = element_text(size = 5, colour = "black"),
        legend.text = element_text(size = 10, color = "black"),
        legend.position = c(0.7,0.8) 
  ) +
  scale_fill_manual(
    name = "",
    labels = pathogen_label_expressions,
    values = c("#09753f", "#09753f", "#8fdbf2", "#8fdbf2")
  ) +
  scale_shape_manual(
    name = "",
    labels = pathogen_label_expressions,
    values = c(21, 24, 21, 24)
  ) +
  geom_text(aes(x = 0.6, y = 180, label = "D)"), size = 6)

ggsave("spores.png", plot = S5, width = 4, height = 4) # exports the plot
S5

spore_plots_all <- grid.arrange(S2_mkd, S4, S3_mkd, S5, ncol = 2)

ggsave("spore_plots_all.png", plot = spore_plots_all, width = 8, height = 8) # exports the plot


###################### FINAL CROSS-EXPERIMENT PANEL ############################

# This panel requires plots from both experiments and is made after both blocks.
spore_plots <- gridExtra::grid.arrange(SVP2_mkd, testSVP1, ncol = 2)
ggplot2::ggsave(
  filename = "spore_plots.png",
  plot = spore_plots,
  width = 16,
  height = 8
)

