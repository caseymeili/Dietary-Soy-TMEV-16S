# Beta diversity analysis
# PCoA plots of Bray-Curtis distance
# PERMANOVA and homogeneity of dispersions

library(readxl)
library(phyloseq)
library(ape)
library(dplyr)
library(vegan)
library(DESeq2)
library(ggplot2)
library(ggrepel)


# create phyloseq object for all samples at 7 dpi
otu_mat <-read_excel("/Users/caseymeili/Desktop/26454R/Fastq/Diet/diet_phyloseq_7dpi.xlsx", sheet="OTU")
tax_mat<- read_excel("/Users/caseymeili/Desktop/26454R/Fastq/Diet/diet_phyloseq_7dpi.xlsx", sheet="taxon")
Meta <-read_excel("/Users/caseymeili/Desktop/26454R/Fastq/Diet/diet_phyloseq_7dpi.xlsx", sheet="Samples")
Meta <- Meta %>%
  tibble::column_to_rownames("Sample")
otu_mat <- otu_mat %>%
  tibble::column_to_rownames("#OTU ID")
tax_mat <- tax_mat %>%
  tibble::column_to_rownames("#OTU ID")
otu_mat <- as.matrix(otu_mat)
tax_mat <- as.matrix(tax_mat)
OTU = otu_table(otu_mat, taxa_are_rows = TRUE)
TAX = tax_table(tax_mat)
samples = sample_data(Meta)
samples
Physeq <-phyloseq(OTU, TAX, samples)

# calculate bray curtis
pcoa_bc = ordinate(Physeq, "PCoA", "bray") 

# rename levels
# check current levels
levels(sample_data(Physeq)$Group)
levels(samples$Group)

# rename levels
sample_data(Physeq)$Group <- factor(sample_data(Physeq)$Diet,
                                    levels = c("8904", "2920X"),
                                    labels = c("8904", "2920X"))

# plot bray curtis
plot_ordination(Physeq, pcoa_bc, color = "Diet") +
  geom_point(size = 3) +
  stat_ellipse(aes(color = Group), type = "t", linetype = 1, linewidth = .5) +
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5)) +
  labs(color = "Diet") +
  ggtitle("7 DPI") +
  scale_color_manual(values = c("#B04F96", "#26843F"))  

# extract distance matrix
bc_dist <- phyloseq::distance(Physeq, method = "bray")

# run PERMANOVA
adonis2(bc_dist ~ Diet, data = as(sample_data(Physeq), "data.frame"))

# test for homogeneity of dispersions
disp <- betadisper(bc_dist, sample_data(Physeq)$Diet)
anova(disp)  

# permutation test
permutest(disp)  # permutation test

# save plot
ggsave("/Users/caseymeili/Downloads/diet-7dpi.jpg",
       plot = last_plot(),
       width = 5, height = 5, dpi = 300)
