### load libraries ####
library(microeco)
library(data.table)
library(tidyverse)
library(magrittr)
library(phyloseq)
library(ape)
library(file2meco)
library(paletteer)
library(ggpubr)

theme_set(theme_bw())

pal <- c("#DE7424FF", "#F5CA37FF", "#496849FF","#654783FF","#B5C861FF","#CB8573FF","#0FB2D3FF","#E4B3E2FF","#045CB4FF", "#E05959FF", "#172530FF" )

## load data ####
data <- fread("/Users/briannepalmer/Library/CloudStorage/OneDrive-Personal/LeafFossilization/Leaf Fossilization R/All_Experiments/EPS/data/16_data.csv")
data <- data %>% dplyr::filter(kingdom %in% c("d__Bacteria", "d__Archaea", "k__Fungi"))
metadata <- fread("/Users/briannepalmer/Library/CloudStorage/OneDrive-Personal/LeafFossilization/Leaf Fossilization R/All_Experiments/EPS/data/metadata.csv", header = TRUE)
metadata$Day <- c("14", "14", "14", "01", "01", "01", "07","07","07", "0","0", "0","14", "14", "14", "01", "01", "01", "07","07","07", "14", "14", "14", "01", "01", "01", "07","07","07" )

# convert data into otu and tax tables 
data[,c(2:31)][is.na(data[,c(2:31)])]<-0
x <- seq(1:37679)

otu.names <- as.vector(paste0("ASV", x))
data$ASV <- otu.names
otu.table <- data[,c(2:31)]
otu.table <- as.matrix(otu.table)
rownames(otu.table) <- data$ASV
otu.table <- data.frame(otu.table)
otu.table.ps <- otu_table(otu.table, taxa_are_rows = TRUE)

metadata$Day <- as.factor(metadata$Day)
sam.data <- as.matrix(metadata)
rownames(sam.data) <- metadata$SampleID
sam.data <- as.data.frame(sam.data)
sam.data.ps <- sample_data(sam.data)

tax.table <- data[,c(32:38)]
tax.table$Genus[tax.table$Genus == "g__uncultured"] <- ""
tax.table <- as.matrix(tax.table)
rownames(tax.table) <- data$ASV
tax.table.ps <- tax_table(tax.table) 

# make into phyloseq object 
ps <- phyloseq(otu.table.ps, tax.table.ps, sam.data.ps)
ps <- subset_taxa(ps, kingdom !="Unassigned")
ps <- subset_taxa(ps, phylum != "NA")
ps <- subset_taxa(ps, phylum != "")
ps <- subset_taxa(ps, genus != "g__Chloroplast") #maybe Cyanobacteria but we don't know

# make into microeco object 
df <- phyloseq2meco(physeq = ps)
df
df$filter_pollution(taxa = c("mitochondria", "chloroplast"))

df$sample_sums() %>% range
df$tidy_dataset()
df

ps.genus <- tax_glom(ps, "genus") # genus level is used for the PcOA, takes a while to run
df.genus <- phyloseq2meco(physeq = ps.genus)
df.genus
df.genus$filter_pollution(taxa = c("mitochondria", "chloroplast"))

df.genus$sample_sums() %>% range
df.genus$tidy_dataset()
df.genus

# make Venn Diagrams #
# can do is on the ASV or genus level #
df2 <- clone(df)
df2$sample_table <- as.data.frame(df2$sample_table) %>% filter(Plant != "Water")
df2$tidy_dataset()
df2 <- df2$merge_samples(group = "Day")
t1 <- trans_venn$new(df2, ratio = "numratio")
t1$plot_venn(color_circle = pal, alpha = 0.6)

df2 <- clone(df)
df2$sample_table <- as.data.frame(df2$sample_table) %>% filter(Plant != "Water")
df2$tidy_dataset()
df2 <- df2$merge_samples(group = "Plant")
t1 <- trans_venn$new(df2, ratio = "numratio")
t1$plot_venn(color_circle = c("#654783FF","#B5C861FF","#CB8573FF"), alpha = 0.6, )

set.seed(12345)
# make PCOA #
df$tax_table <- as.data.frame(df$tax_table) #%>% filter(genus != "g__")
df$tidy_dataset()
df$cal_betadiv()
t1 <- trans_beta$new(dataset = df, group = "Condition", measure = "bray")
t1$cal_ordination(method = "PCoA")
t1$plot_ordination(plot_type = c("point", "chull"), plot_color = "Day") + 
  geom_vline(xintercept = 0, linetype = 2) + 
  geom_hline(yintercept = 0, linetype = 2) +
  theme(panel.grid = element_blank(), text=element_text(size=30)) + facet_grid(.~Plant) + scale_fill_manual(values = pal) + scale_color_manual(values = pal)

df$cal_betadiv()
t1 <- trans_beta$new(dataset = df, group = "Plant", measure = "bray")
t1$cal_manova(manova_all = TRUE)
t1$res_manova # P = 0.068

t1 <- trans_beta$new(dataset = df, group = "Day", measure = "bray")
t1$cal_manova(manova_all = TRUE)
t1$res_manova # P = 0.001 


t1 <- trans_beta$new(dataset = df, group = "Condition", measure = "bray")
t1$cal_ordination(method = "PCoA")
t1$plot_ordination(plot_type = c("point", "chull"), plot_color = "Plant") + 
  geom_vline(xintercept = 0, linetype = 2) + 
  geom_hline(yintercept = 0, linetype = 2) +
  theme(panel.grid = element_blank(), text=element_text(size=30)) + facet_grid(.~Day) + scale_fill_manual(values = c("#654783FF","#B5C861FF","#CB8573FF", "lightblue")) + scale_color_manual(values = c("#654783FF","#B5C861FF","#CB8573FF", "lightblue"))

t1 <- trans_beta$new(dataset = df, group = "Condition", measure = "bray")
t1$cal_ordination(method = "PCoA")
t1$plot_ordination(plot_color = "Day",  plot_type = c("point", "chull"), point_size = 8)+ 
  geom_vline(xintercept = 0, linetype = 2) + 
  geom_hline(yintercept = 0, linetype = 2) +
  theme(panel.grid = element_blank(), text=element_text(size=30))+ scale_fill_manual(values = pal) + scale_color_manual(values = pal)


# araucaria only 
ar <- clone(df)
ar$sample_table <- as.data.frame(ar$sample_table) %>% filter(Plant == "Araucaria")
ar$tidy_dataset()

t1 <- trans_beta$new(dataset = ar, group = "Day", measure = "bray")
t1$cal_manova(manova_all = TRUE)
t1$res_manova # 0.019

# metasequoia only
ms <- clone(df)
ms$sample_table <- as.data.frame(ms$sample_table) %>% filter(Plant == "Metasequoia")
ms$tidy_dataset()

t1 <- trans_beta$new(dataset = ms, group = "Day", measure = "bray")
t1$cal_manova(manova_all = TRUE)
t1$res_manova # 0.124

# podocarpus only 
po <- clone(df)
po$sample_table <- as.data.frame(po$sample_table) %>% filter(Plant == "Podocarpus")
po$tidy_dataset()

t1 <- trans_beta$new(dataset = po, group = "Day", measure = "bray")
t1$cal_manova(manova_all = TRUE)
t1$res_manova # 0.031

## there is a difference over time for Podocarpus but not the other species ## 


# community composition #
df$cal_abund()
df$cal_alphadiv(PD = FALSE) # Faith's phylogenetic diversity 
df$alpha_diversity

t1 <- trans_abund$new(dataset = df, taxrank = "phylum", ntaxa = 15, groupmean = "Condition")
t1$plot_bar(others_color = "grey70", xtext_keep = TRUE, legend_text_italic = FALSE) + theme_classic() + theme(text = element_text(size=35), axis.text.x = element_text(angle = 45, hjust=1, vjust = 1), plot.margin=unit(c(3,1,1,2), 'cm')) + scale_fill_manual(values = colorRampPalette(pal)(21))


# heat map # 

library(ampvis2)
md <- metadata
d <- amp_load(otutable = otu.table,
              metadata = md,
              taxonomy = tax.table)
d <- amp_filter_taxa(d, tax_vector = "g__Chloroplast", remove = T)
d <- amp_filter_taxa(d, tax_vector = "g__Mitochondria", remove = T)
d <- amp_filter_taxa(d, tax_vector = "g__uncultured", remove = T)

amp_rank_abundance(d, "Condition", showSD = TRUE, log10_x = TRUE)

amp_rarecurve(
  d,
  stepsize = 1000,
  color_by = "SampleID",
  facet_by = NULL,
  facet_scales = "fixed"
)

d.rare <- amp_rarefy(d, 24419) # rareified to the lowest value
amp_heatmap(data = d.rare, 
            tax_aggregate = "Genus",
            group_by = "Condition",
            tax_show = 25,
            plot_colorscale = "sqrt",
            color_vector = c("#3d98d3","#FFCE4E",  "#ff363c"), 
            plot_values = T) + theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust=1, vjust = 1)) + theme(axis.text = element_text(face = "italic"))

# top ten genera over time
t1 <- trans_abund$new(dataset = df, taxrank = "genus", ntaxa = 10, groupmean = "Day")
t1$plot_line(position = position_dodge(0.3), xtext_angle = 0) + scale_color_manual(values = pal)



##### alpha diversity biofilms with ASVs ####
df.genus$cal_alphadiv()

t1 <- trans_alpha$new(dataset = df.genus, group = "Condition") 

## multi factor ANOVA ## 
t1$cal_diff(method = "anova", formula = "Plant + Day + Condition")
head(t1$res_diff)
View(t1$res_diff)

alpha <- amp_alpha_diversity(d.rare)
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

observed <- data_summary(alpha, varname= "uniqueOTUs", groupnames = c("Plant", "Day"))

shannon <- data_summary(alpha, varname="Shannon", 
                        groupnames=c("Plant", "Day"))

simpson <- data_summary(alpha, varname="Simpson", 
                        groupnames=c("Plant", "Day"))

ggplot(observed, aes(x=as.factor(Day), y=uniqueOTUs)) + 
  geom_bar(stat="identity", 
           position=position_dodge(), aes(fill = Plant)) +
  geom_errorbar(aes(ymin=uniqueOTUs-sd, ymax=uniqueOTUs+sd), width=.2, position=position_dodge(.9)) + theme_bw() + theme(legend.position = "none", text = element_text(size =20)) + facet_grid(.~Plant, scales = "free") + scale_fill_manual(values = pal) + labs(x = "Day", y = "Observed ASVs")


ggplot(simpson, aes(x=as.factor(Day), y=Simpson)) + 
  geom_bar(stat="identity", 
           position=position_dodge(), aes(fill = Plant)) +
  geom_errorbar(aes(ymin=Simpson-sd, ymax=Simpson+sd), width=.2, position=position_dodge(.9)) + theme_bw() + theme(legend.position = "none", text = element_text(size =20)) + facet_grid(.~Plant, scales = "free") + scale_fill_manual(values = pal) + labs(x = "Day", y = "Simpson")

ggplot(shannon, aes(x=as.factor(Day), y=Shannon)) + 
  geom_bar(stat="identity", 
           position=position_dodge(), aes(fill = Plant)) +
  geom_errorbar(aes(ymin=Shannon-sd, ymax=Shannon+sd), width=.2, position=position_dodge(.9)) + theme_bw() + theme(legend.position = "none", text = element_text(size =20)) + facet_grid(.~Plant, scales = "free")+ scale_fill_manual(values = pal) + labs(x = "Day", y = "Shannon Diversity")

ggboxplot(alpha %>% filter(Plant != "Water"), x = "Plant", y = "uniqueOTUs", fill = "Day", palette = pal, ylab = "# of Genera")+ stat_anova_test(aes(group = Day), label = "p = {p.format}{p.signif}") + theme(axis.text.x = element_text(face = "italic"))


# alpha diversity on the genus level 
genus.table <- as.data.frame(df.genus$otu_table)
ASV <- rownames(genus.table)
genus.table$ASV <- ASV
genus.table <- genus.table %>% dplyr::select(ASV,AraucariaDay14R1:PodocarpusDay7R3)

genus.tax <- as.data.frame(ps.genus@tax_table)
genus.tax$ASV <- ASV
genus.tax <- genus.tax %>% dplyr::select(ASV, phylum:genus)

d.genus <- amp_load(otutable = genus.table,
                    metadata = md,
                    taxonomy = genus.tax)

d.genus <- amp_filter_taxa(d.genus, tax_vector = "g__Chloroplast", remove = T)
d.genus <- amp_filter_taxa(d.genus, tax_vector = "g__Mitochondria", remove = T)
d.genus <- amp_filter_taxa(d.genus, tax_vector = "g__uncultured", remove = T)
alpha.genus <- amp_alpha_diversity(d.genus)

alpha.genus$Day <- as.factor(alpha.genus$Day)

ggboxplot(alpha.genus %>% filter(Plant != "Water"), x = "Plant", y = "uniqueOTUs", fill = "Day", palette = pal, ylab = "# of Genera")+ stat_anova_test(aes(group = Day), label = "p = {p.format}{p.signif}") + theme(axis.text.x = element_text(face = "italic"))

ggboxplot(alpha.genus %>% filter(Plant != "Water"), x = "Plant", y = "Shannon", fill = "Day", palette = pal, ylab = "Shannon Diversity")+ stat_anova_test(aes(group = Day), label = "p = {p.format}{p.signif}")

ggboxplot(alpha.genus %>% filter(Plant != "Water"), x = "Plant", y = "Simpson", fill = "Day", palette = pal, ylab = "Simpson")+ stat_anova_test(aes(group = Day), label = "p = {p.format}{p.signif}")+ theme(axis.text.x = element_text(face = "italic"))


### FAROTAX ###
t2 <- trans_func$new(df)
t2$for_what <- 'prok'
# mapping the taxonomy to the database
# this can recognize prokaryotes or fungi automatically if the names of taxonomic levels are standard.
# for fungi example, see https://chiliubio.github.io/microeco_tutorial/other-dataset.html#fungi-data
# default database for prokaryotes is FAPROTAX database
t2$cal_spe_func(prok_database = "FAPROTAX")
t2$cal_spe_func_perc(abundance_weighted = FALSE)
t2$trans_spe_func_perc()
t2$plot_spe_func_perc()




library(microViz)
# randomly select 20 taxa from the 50 most abundant taxa

ps.new <- subset_samples(ps.genus, Plant != "Water")
ps.new <- subset_taxa(ps.new, grepl('g__', genus))

# create a couple of numerical variables to use
ps.new <- ps.new %>%
  ps_mutate(
    Plant = recode(Plant, Araucaria = 1, Metasequoia = 2, Podocarpus = 3),
    Day = as.numeric(ps.new@sam_data$Day),
    EPS = as.numeric(ps.new@sam_data$EPS))

# the phyloseq object needs to be reformatted for microViz
ps.new %>% tax_fix()
ps.new <- ps.new %>% tax_fix(unknowns = c("g__Incertae_Sedis", "g__uncultured")) 
ps.new <- ps.new %>% tax_fix(unknowns = c("f__Unknown_Family family", "f__uncultured family"))
ps.new <- ps.new %>%
  tax_fix(
    min_length = 4,
    unknowns = c("f__uncultured", "o__uncultured", "c__uncultured", "p__uncultured", "f__uncultured family"),
    sep = " ", anon_unique = TRUE,
    suffix_rank = "classified"
  )

# ps.new %>% tax_fix_interactive()

ps.new <- ps.new %>%
  tax_fix(
    min_length = 4,
    unknowns = c("g__Unknown_Family", "g__Unknown_Family genus", "f__Unknown_Family", "f__Unknown_Family family"),
    sep = " ", anon_unique = TRUE,
    suffix_rank = "classified"
  )

ps.new <- tax_agg(ps.new, "genus")
ps.new <- subset_taxa(ps.new, genus != "g__Mitochondria")

set.seed(123456)
taxa <- sample(tax_top(ps.new, n = 1000, size = 500))

# make simple correlation heatmap with all numeric-like variables
hm <- cor_heatmap(
  data = ps.new, taxa = taxa, vars = c("EPS", "Plant", "Day"))


cor_heatmap(
  data = ps.new, taxa = taxa[1:50], vars = c("EPS"),
  var_anno = varAnnotation(
    value = anno_var_hist(size = grid::unit(15, "mm"))
  )
)

hm <- cor_heatmap(
  data = ps.new, taxa = taxa[1:100], vars = c("EPS"))
)

png(filename = "EPS/figures/CorPlot.png", width = 21, height = 29.7, units = "cm", res = 300)
ps.new %>%
  tax_agg("genus") %>%
  cor_heatmap(
    taxa = tax_top(ps.new, 100, by = max, rank = "genus"),
    vars = c("EPS"), cor = "pearson")
dev.off()


hm <- ps.new %>%
  tax_agg("genus") %>%
  cor_heatmap(
    taxa = tax_top(ps.new, 100, by = max, rank = "genus"),
    vars = c("EPS"), cor = "pearson")

hm.mat <- as.data.frame(hm@matrix)
hm.mat$Genus <- rownames(hm.mat)
eps.pos <- hm.mat %>% filter(EPS >0)
eps.pos <- eps.pos[order(-eps.pos$EPS), ]
eps.neg <- hm.mat %>% filter(EPS < 0)

eps.melt <- psmelt(ps)
eps.positive <- eps.melt %>% filter(genus %in% eps.pos$Genus, Plant != "Water")

largepal <- colorRampPalette(pal)(19)

ggplot(data = eps.positive, aes(x = Plant, y = Abundance, fill = class)) + geom_bar(stat = "identity") + scale_fill_manual(values = largepal)
ggplot(data = eps.positive, aes(x = Plant, y = Abundance, fill = class)) + geom_bar(stat = "identity", position = "fill") + scale_fill_manual(values = largepal)

eps.positive$RelAbundance <- eps.positive$Abundance/sum(eps.positive$Abundance)

summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Acidobacteriae"))))
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Actinobacteria")))) # more in Arucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Alphaproteobacteria")))) # more in Arucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Bacilli")))) # more in arucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Bacteroidia")))) # more in aurcaria
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Chloroflexia"))))
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Clostridia")))) # more in aucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Gammaproteobacteria")))) # more in aurcaria
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Gemmatimonadetes")))) # more in aucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Limnochordia"))))
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Negativicutes")))) # more in aucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Phycisphaerae")))) # more in aucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Polyangia")))) # more in aucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__S0134_terrestrial_group"))))
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Saccharimonadia")))) # more in aucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Thermoleophilia")))) # more in aucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Thermotogae"))))
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Verrucomicrobiae")))) # more in aucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Vicinamibacteria")))) # more in aucaria 

summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Acidobacteriae"))))
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Actinobacteria")))) # more in Arucaria 
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Alphaproteobacteria")))) # more in Arucaria 
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Bacilli")))) # more in arucaria 
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Bacteroidia")))) # more in aurcaria
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Chloroflexia"))))
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Clostridia")))) # more in aucaria 
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Gammaproteobacteria")))) # more in aurcaria
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Gemmatimonadetes")))) # more in aucaria 
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Limnochordia"))))
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Negativicutes")))) # more in aucaria 
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Phycisphaerae")))) # more in aucaria 
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Polyangia")))) # more in aucaria 
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__S0134_terrestrial_group"))))
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Saccharimonadia")))) # more in aucaria 
summary(aov(lm(Abundance ~ Plant, eps.positive %>% filter(class == "c__Thermoleophilia")))) # more in aucaria 
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Thermotogae"))))
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Verrucomicrobiae")))) # more in aucaria 
summary(aov(lm(RelAbundance ~ Plant, eps.positive %>% filter(class == "c__Vicinamibacteria")))) # more in aucaria 



cor_heatmap(
  data = ps.new, taxa = taxa[51:100], vars = c("EPS"),
  var_anno = varAnnotation(
    value = anno_var_hist(size = grid::unit(15, "mm"))
  )
)



# make heatmap with only the significant genera with clustering (pheatmap)

# compute correlations, with p values, and store in a dataframe
correlations_df <- ps.new %>% 
  tax_model(
    trans = "clr",
    rank = "genus", variables = list("EPS", "Day", "Plant"), 
    type = microViz::cor_test, method = "pearson", taxa = taxa, #only use the top 500 most abundant genera
    return_psx = FALSE, verbose = FALSE
  ) %>% 
  tax_models2stats(rank = "genus")

# get nice looking ordering of correlation estimates using hclust
taxa_hclust <- correlations_df %>% 
  dplyr::select(term, taxon, estimate) %>% 
  tidyr::pivot_wider(
    id_cols = taxon, names_from = term, values_from = estimate
  ) %>% 
  tibble::column_to_rownames("taxon") %>% 
  as.matrix() %>% 
  stats::dist(method = "euclidean") %>% 
  hclust(method = "ward.D2") 

taxa_order <- taxa_hclust$labels[taxa_hclust$order]

correlations_df1 <- correlations_df %>% 
  mutate(p.FDR = p.adjust(p.value, method = "fdr")) %>% filter(grepl('g__', taxon))%>% filter(p.value < 0.05 | p.FDR < 0.05) %>% filter(term == "EPS" | term == "Day")


# no clustering 
ggplot(correlations_df1 , aes(x = term, y = taxon)) +
  geom_raster(aes(fill = estimate)) +
  geom_point(
    data = function(x) filter(x, p.value < 0.05),
    shape = "asterisk"
  ) +
  geom_point(
    data = function(x) filter(x, p.FDR < 0.05),
    shape = "circle", size = 3
  ) +
  scale_fill_distiller(palette = "RdBu") + 
  theme_minimal() +
  labs(
    x = NULL, y = NULL, fill = "Pearson's\nRank\nCorrelation",
    caption = paste(
      "Asterisk indicates p < 0.05, not FDR adjusted",
      "Filled circle indicates FDR corrected p < 0.05", sep = "\n"
    ))

correlations_df2 <- correlations_df %>% 
  mutate(p.FDR = p.adjust(p.value, method = "fdr")) %>% filter(grepl('g__', taxon))%>% filter(p.value < 0.01 | p.FDR < 0.01) %>% filter(term == "Day")


correlations_df2 %>%  arrange(desc(estimate)) %>% mutate(estimate = sort(estimate)) %>% ggplot(aes(x = term, y = taxon, fill = estimate)) +
  geom_raster(aes(fill = estimate)) +
  geom_point(
    data = function(x) filter(x, p.value < 0.05),
    shape = "asterisk"
  ) +
  geom_point(
    data = function(x) filter(x, p.FDR < 0.05),
    shape = "circle", size = 3
  ) +
  scale_fill_distiller(palette = "BrBG") + 
  theme_minimal() +
  labs(
    x = NULL, y = NULL, fill = "Pearson's\nRank\nCorrelation",
    caption = paste(
      "Asterisk indicates p < 0.05, not FDR adjusted",
      "Filled circle indicates FDR corrected p < 0.05", sep = "\n"
    ))

test.df <- correlations_df2 

test.df <- test.df %>%                      
  arrange(estimate, taxon)

test.df

ggplot(data = test.df, aes(x = term , y = taxon , fill = estimate)) + geom_raster() + scale_fill_gradient(low="blue", high="red") + 
  theme_bw()

test.df <- test.df %>% 
  mutate(Taxa = fct_reorder(taxon, as.integer(estimate)))

library(forcats)
df_means = test.df %>%
    group_by(group) %>%
    summarize(value = mean(value))

correlations_df2 %>%
    ggplot(aes(x = fct_reorder(taxon, estimate), y = term)) +
    geom_tile(aes(fill = estimate)) + coord_flip()+ scale_fill_gradient2()



# with clustering
library(pheatmap)
correlations_df3 <- correlations_df %>% 
  mutate(p.FDR = p.adjust(p.value, method = "fdr")) %>% filter(grepl('g__', taxon)) %>% filter(p.value < 0.05) %>% filter(term == "EPS" | term == "Plant") # set to 0.2 because 0.5 was too hard to read and 0.1 removed a lot 
eps.mat <- correlations_df3 %>% dplyr::select(taxon, term, estimate)
eps.mat <- eps.mat %>% pivot_wider(names_from = term, values_from = estimate)
eps.m <- as.matrix(eps.mat)
eps.m[,c(2,3)] <- sapply(eps.m[, c(2,3)], as.numeric)
rownames(eps.m) <- eps.mat$taxon
eps.m <- as.data.frame(eps.m[,c(2,3)])
eps.m[is.na(eps.m)] <- 0


eps.m <- sapply(eps.m, as.numeric)
eps.m <- as.matrix(eps.m)
rownames(eps.m) <- eps.mat$taxon

pheatmap(eps.m, scale = "column", cluster_cols = T, fontsize_row = 6, cellheight = 6)

eps.mat <- correlations_df3 %>% dplyr::select(taxon, term, estimate)
eps.mat <- eps.mat %>% pivot_wider(names_from = term, values_from = estimate)
eps.m <- as.matrix(eps.mat)
rownames(eps.m) <- eps.mat$taxon
eps.m <- eps.m[,-1]
eps.m[is.na(eps.m)] <- 0
eps.m <- apply(eps.m, 2, as.numeric)
rownames(eps.m) <- eps.mat$taxon

pheatmap(eps.m, scale = "column", cluster_cols = T, fontsize_row = 6, cellheight = 6)

all.eps.genera <- correlations_df %>% filter(term == "EPS", p.value < 0.05) %>% 
  mutate(color = if_else(estimate > 0, "Postive", "Negative")) %>%
  arrange(color)

ggplot(all.eps.genera  %>%
         arrange(color), aes(x = taxon, y = estimate, fill = color)) + geom_bar(stat = "identity")+ theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

  
all.eps.genera %>%
    arrange(estimate) %>%    # First sort by val. This sort the dataframe but NOT the factor levels
    mutate(taxon=factor(taxon, levels=taxon)) %>% filter(grepl('g__', taxon)) %>%  # This trick update the factor levels
    ggplot(aes(x=taxon, y=estimate, fill = color)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_manual(values = c("#CB8573FF","#0FB2D3FF")) +
    theme(legend.position = "none") +
    labs(x = "", y = "Pearson's Correlation Estimate")


all.day.genera <- correlations_df %>% filter(term == "Day", p.value < 0.05) %>% 
  mutate(color = if_else(estimate > 0, "Postive", "Negative")) %>%
  arrange(color)

all.day.genera %>%
  arrange(estimate) %>%    # First sort by val. This sort the dataframe but NOT the factor levels
  mutate(taxon=factor(taxon, levels=taxon)) %>% filter(grepl('g__', taxon)) %>%   # This trick update the factor levels
  ggplot(aes(x=taxon, y=estimate, fill = color)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_manual(values = c("#DE7424FF", "#F5CA37FF")) +
  theme(legend.position = "none") +
  labs(x = "", y = "Pearson's Correlation Estimate")

all.plant.genera <- correlations_df %>% filter(term == "Plant", p.value < 0.05) %>% 
  mutate(color = if_else(estimate > 0, "Postive", "Negative")) %>%
  arrange(color)

all.plant.genera %>%
  arrange(estimate) %>%    # First sort by val. This sort the dataframe but NOT the factor levels
  mutate(taxon=factor(taxon, levels=taxon)) %>% filter(grepl('g__', taxon)) %>%   # This trick update the factor levels
  ggplot(aes(x=taxon, y=estimate, fill = color)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_manual(values = c("#DE7424FF", "#F5CA37FF")) +
  theme(legend.position = "none") +
  labs(x = "", y = "Pearson's Correlation Estimate")


## taxa data with only EPS significant 

eps.positive <- all.eps.genera %>% filter(estimate > 0)
tax.new <- as.data.frame(df.genus$tax_table) %>% filter(genus %in% eps.positive$taxon)
df.new <- clone(df.genus)
df.new$tax_table <- tax.new
df.new$tidy_dataset()

t1 <- trans_abund$new(dataset = df.new, taxrank = "genus", ntaxa = 31, groupmean = "Plant")
t1$plot_bar()

### only with top 500 #### 

data <-
  ps.new %>%
  tax_glom("family") %>%
  transform_sample_counts(function(x)100* x / sum(x)) %>%
  psmelt() %>%
  as_tibble()

# highest abundance: all samples pooled together
data %>%
  group_by(family) %>%
  summarise(Abundance = mean(Abundance)) %>%
  arrange(-Abundance)


data <-
  ps.new %>%
  tax_glom("genus") %>%
  transform_sample_counts(function(x)100* x / sum(x)) %>%
  psmelt() %>%
  as_tibble()


data <-
  ps.new %>%
  tax_glom("genus") %>%
  psmelt() %>%
  as_tibble()

taxa = tax_top(ps.new, 100, by = max, rank = "genus")
data1 <- data %>% filter(OTU %in% taxa)

data1$Plant[data1$Plant=="1"] <- "Araucaria"
data1$Plant[data1$Plant=="2"] <- "Metasequoia"
data1$Plant[data1$Plant=="3"] <- "Podocarpus"


ggplot(data1, aes(Plant, Abundance, fill = genus)) + geom_bar(stat = "identity", position = "fill") + scale_fill_manual(values = largepal)


hm <- ps.new %>%
  tax_agg("genus") %>%
  cor_heatmap(
    taxa = tax_top(ps.new, 100, by = max, rank = "genus"),
    vars = c("EPS"), cor = "pearson"
  )

pos <- as.data.frame(hm@row_order)
pos <- as.data.frame(rownames(pos)[c(48:100)])

largepal <- colorRampPalette(pal)(18)
ggplot(data1 %>% filter(genus %in% pos$`rownames(pos)[c(48:100)]`), aes(Plant, Abundance, fill = class)) + geom_bar(stat = "identity", position = "fill") + scale_fill_manual(values = largepal)

ggplot(data1 %>% filter(genus %in% pos$`rownames(pos)[c(48:100)]`), aes(as.factor(Day), Abundance, fill = class)) + geom_bar(stat = "identity", position = "fill") + scale_fill_manual(values = largepal)
