eps <- read.csv("EPS/data/EPS_data.csv")


library(tidyverse)

data_summary <- function(data, varname, groupnames){
  require(plyr)
  summary_func <- function(x, col){
    c(mean = mean(x[[col]], na.rm=TRUE),
      sd = sd(x[[col]], na.rm=TRUE))
  }
  data_sum<-ddply(data, groupnames, .fun=summary_func,
                  varname)
  data_sum <- rename(data_sum, c("mean" = varname))
  return(data_sum)
}


df2 <- data_summary(eps, varname="Conc_mg_g", 
                    groupnames=c("Day", "Plant", "Treatment"))


df2$Day <- factor(df2$Day)

# Error bars represent standard error of the mean
ggplot(df2, aes(x=Day, y=Conc_mg_g, fill=Plant)) + 
  geom_bar(position=position_dodge(), stat="identity") +
  geom_errorbar(aes(ymin=Conc_mg_g-sd, ymax=Conc_mg_g+sd),
                width=.2,                    # Width of the error bars
                position=position_dodge(.9)) + theme_bw() + scale_fill_manual(values = c("#654783FF","#B5C861FF","#CB8573FF"))+ labs(x = "Day", y = "mg sugar/g")
   # Add global p-value


ggplot(df2, aes(x=Day, y=Conc_mg_g, fill=Day)) + 
  geom_bar(position=position_dodge(), stat="identity") +
  geom_errorbar(aes(ymin=Conc_mg_g-sd, ymax=Conc_mg_g+sd),
                width=.2,                    # Width of the error bars
                position=position_dodge(.9)) + theme_bw()+ labs(x = "Day", y = "mg sugar/g") + facet_grid(.~Plant, scales = "free") + scale_fill_manual(values = c("#DE7424FF", "#F5CA37FF", "#496849FF"))+ theme(strip.text = element_text(face = "italic"))
# Add global p-value



library(multcompView)

# analysis of variance
anova <- aov(Conc_mg_g ~ Plant, data = eps)

# Tukey's test
tukey <- TukeyHSD(anova)
tukey
# compact letter display
cld <- multcompLetters4(anova, tukey)

# extracting the compact letter display and adding to the Tk table
cld <- as.data.frame.list(cld$Plant)

print(df2)

df2$Treatment <- c("Arucaria_Day01","Metasequoia_Day01","Podocarpus_Day01","Arucaria_Day07","Metasequoia_Day07","Podocarpus_Day07","Arucaria_Day14","Metasequoia_Day14","Podocarpus_Day14" )
  

df3 <- data_summary(eps, varname="Conc_mg_g", 
                    groupnames=c("Plant"))
df4 <- data_summary(eps, varname="Conc_mg_g", 
                    groupnames=c("Day"))

ggplot(df3, aes(Plant, Conc_mg_g)) + 
  geom_bar(stat = "identity", aes(fill = Plant), show.legend = FALSE) +
  geom_errorbar(aes(ymin = Conc_mg_g-sd, ymax=Conc_mg_g+sd), width = 0.2) +
  labs(x = "Plant", y = "mg EPS/g") + theme_bw() + scale_fill_manual(values = c("#654783FF","#B5C861FF","#CB8573FF"))+
  geom_text(aes(label = cld$Letters, y = Conc_mg_g + sd), vjust = -0.5)


eps$Day <- as.factor(eps$Day)
anova <- aov(Conc_mg_g ~ Day, data = eps)
# Tukey's test
tukey <- TukeyHSD(anova)
# compact letter display
cld <- multcompLetters4(anova, tukey)

# extracting the compact letter display and adding to the Tk table
cld <- as.data.frame.list(cld$Day)
df4$Day <- as.factor(df4$Day)
ggplot(df4, aes(Day, Conc_mg_g)) + 
  geom_bar(stat = "identity", aes(fill = Day), show.legend = FALSE) +
  geom_errorbar(aes(ymin = Conc_mg_g-sd, ymax=Conc_mg_g+sd), width = 0.2) +
  labs(x = "Day", y = "mg EPS/g") + theme_bw() + scale_fill_manual(values = c("#DE7424FF", "#F5CA37FF", "#496849FF"))+
  geom_text(aes(label = cld$Letters, y = Conc_mg_g + sd), vjust = -0.5)


summary(aov(lm(Conc_mg_g ~ Day, eps)))
summary(aov(lm(Conc_mg_g ~ Plant, eps))) # significant difference between plants! 
summary(aov(lm(Conc_mg_g ~ Treatment, eps))) # no significant difference in treatment 
TukeyHSD(aov(lm(Conc_mg_g ~ Treatment, eps)))
summary(aov(lm(Conc_mg_g ~ Day, eps %>% dplyr::filter(Plant == "Metasequoia"))))
summary(aov(lm(Conc_mg_g ~ Day, eps %>% dplyr::filter(Plant == "Podocarpus"))))
summary(aov(lm(Conc_mg_g ~ Day, eps %>% dplyr::filter(Plant == "Arucaria"))))



eps$Day <- as.factor(eps$Day)
anova <- aov(Conc_mg_g ~ Day, data = eps %>% filter(Plant == "Metasequoia"))
# Tukey's test
tukey <- TukeyHSD(anova)
# compact letter display
cld <- multcompLetters4(anova, tukey)

df4 <- data_summary(eps %>% filter(Plant == "Metasequoia"), varname="Conc_mg_g", 
                    groupnames=c("Day"))

# extracting the compact letter display and adding to the Tk table
cld <- as.data.frame.list(cld$Day)
df4$Day <- as.factor(df4$Day)
ggplot(df4, aes(Day, Conc_mg_g)) + 
  geom_bar(stat = "identity", aes(fill = Day), show.legend = FALSE) +
  geom_errorbar(aes(ymin = Conc_mg_g-sd, ymax=Conc_mg_g+sd), width = 0.2) +
  labs(x = "Day", y = "mg EPS/g") + theme_bw() + scale_fill_manual(values = c("#DE7424FF", "#F5CA37FF", "#496849FF"))+
  geom_text(aes(label = cld$Letters, y = Conc_mg_g + sd), vjust = -0.5)
