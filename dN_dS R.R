setwd()

library(dplyr)
library(ggplot2)
library(viridis)
library(hrbrthemes)

d <- read.table("biomart_human_chimp.txt", header=TRUE, sep = "\t", quote="", fill=TRUE, stringsAsFactors = FALSE)
View(table)

tfs_table <- read.table("HumanTFs_DBD.txt", header=TRUE, sep = "\t", quote = "", fill=TRUE,stringsAsFactors = FALSE)

bhlh_ids <- tfs_table %>%
  filter(DBD == "bHLH") %>%
  pull(Ensembl.ID)

d_clean <- d%>%
  filter(!is.na(dN) & !is.na(dS) & !is.na(Ensembl.Gene.ID)) %>%
  distinct(Ensembl.Gene.ID, .keep_all=TRUE) %>%
  filter(dS > 0.001) %>%
  mutate(Homo_sapiens.w= dN/dS) %>%
  filter(Homo_sapiens.w <= 2)

df_bhlh <- filter(d_clean, Ensembl.Gene.ID %in% bhlh_ids)
df_bhlh$Geneset <- "bHLH"

df_genome <- filter(d_clean, !Ensembl.Gene.ID %in% bhlh_ids & Associated.Gene.Name != "NEUROG2")
df_genome$Geneset <- "Rest of Genome"

df <- rbind(df_bhlh, df_genome)

neurog2_data <- filter(d_clean, Associated.Gene.Name == "NEUROG2")
neurog2_w <- neurog2_data$Homo_sapiens.w

df %>% 
  ggplot(aes(x=Geneset, y=Homo_sapiens.w, fill=Geneset)) + 
  geom_violin(width=1.2) +
  geom_boxplot(width = 0.1, color="black", alpha = 0.5) +

annotate("point", x="bHLH", y=neurog2_w, color="red", size=2.5) +
  annotate("text", x="bHLH", y=neurog2_w + 0.05, label="NEUROG2", color="red", fontface="bold") +

  scale_fill_manual(values = c("bHLH" = "#3182bd", "Rest of Genome" = "#cccccc")) + 
  theme_ipsum() +
  theme(
    legend.position="none",
    plot.title = element_text(size=12, face="bold")
  ) +
  labs(
    title = "dN/dS ratio comparison: NEUROG2 vs bHLH vs Genome",
    x = "Gene-set",
    y = "dN/dS ratio (w)"
  ) +
  ylim(c(0,1))


wilcox.test(Homo_sapiens.w ~ Geneset, data = df)


summary_table <- df %>%
  group_by(Geneset) %>%
  summarise(
    n = n(),
    Mean_dNdS = round(mean(Homo_sapiens.w), 4),
    Median_dNdS = round(median(Homo_sapiens.w), 4),
    SD_dNdS = round(sd(Homo_sapiens.w), 4),
    IQR_dNdS = round(IQR(Homo_sapiens.w), 4)
  )

print(summary_table)
View(summary_table)  

cat("Valor dN/dS de NEUROG2:", neurog2_w, "\n")

perc_bhlh <- round(ecdf(df_bhlh$Homo_sapiens.w)(neurog2_w) * 100, 2)

perc_genome <- round(ecdf(df_genome$Homo_sapiens.w)(neurog2_w) * 100, 2)

cat("NEUROG2 està al percentil", perc_bhlh, "% dels bHLH\n")
cat("NEUROG2 està al percentil", perc_genome, "% del genoma complet\n")


library(dplyr)
library(ggplot2)
library(hrbrthemes)


d <- read.table("biomart_human_chimp.txt", header=TRUE, sep="\t", stringsAsFactors=FALSE, quote="", fill=TRUE)
tfs_table <- read.table("HumanTFs_DBD.txt", header=TRUE, sep="\t", stringsAsFactors=FALSE, quote="", fill=TRUE)

bhlh_ids <- tfs_table %>% 
  filter(DBD == "bHLH") %>% 
  pull(Ensembl.ID)

df_clean <- d %>%
  filter(!is.na(dN) & !is.na(dS) & !is.na(Ensembl.Gene.ID)) %>%
  distinct(Ensembl.Gene.ID, .keep_all = TRUE) %>%
  filter(dS > 0.001) %>%
  mutate(Homo_sapiens.w = dN / dS) %>%
  filter(Homo_sapiens.w <= 2)

neurog2_w <- df_clean %>% 
  filter(Associated.Gene.Name == "NEUROG2") %>% 
  pull(Homo_sapiens.w)

df_bhlh <- df_clean %>% 
  filter(Ensembl.Gene.ID %in% bhlh_ids)

percentil_val <- ecdf(df_bhlh$Homo_sapiens.w)(neurog2_w) * 100


ggplot(df_bhlh, aes(x = Homo_sapiens.w)) +
  geom_density(fill = "#3182bd", alpha = 0.4, color = "#3182bd", size = 1) +
  
  geom_vline(xintercept = neurog2_w, color = "red", linetype = "dashed", size = 1) +
  
  annotate("point", x = neurog2_w, y = 0, color = "red", size = 3.5) +
  
  annotate("text", x = neurog2_w + 0.03, y = 1.8, 
           label = paste0("NEUROG2\n(Percentil ", round(percentil_val, 1), "%)"), 
           color = "red", fontface = "bold", hjust = 0) +
  
  theme_ipsum() +
  labs(
    title = "Density Distribution of dN/dS in bHLH Family",
    x = "dN/dS ratio (w)",
    y = "Density"
  ) +
  xlim(c(0, 1))


df_proneural <- df_clean %>%
  filter(grepl("^NEUROG|^NEUROD", Associated.Gene.Name)) %>%
  select(Associated.Gene.Name, Homo_sapiens.w) %>%
  arrange(Homo_sapiens.w)

print(df_proneural)



library(dplyr)
library(ggplot2)
library(hrbrthemes)


ribo_df <- df_clean %>%
  filter(grepl("^RPL|^RPS", Associated.Gene.Name)) %>%
  mutate(Group = "Ribosomal Proteins")

bhlh_df <- df_clean %>%
  filter(Ensembl.Gene.ID %in% bhlh_ids) %>%
  mutate(Group = "bHLH Family")

immune_df <- df_clean %>%
  filter(grepl("^HLA-|^IL[0-9]|^OAS[1-3]|^MX[12]|^IFN", Associated.Gene.Name)) %>%
  mutate(Group = "Immune Response")

df_styled <- bind_rows(ribo_df, bhlh_df, immune_df) %>%
  mutate(Group = factor(Group, levels = c("Ribosomal", "bHLH", "Immune")))


ggplot(df_styled, aes(x = Group, y = Homo_sapiens.w, fill = Group)) +
  geom_violin(width = 0.85, color = "black", linewidth = 0.6, trim = TRUE) +
  
  geom_boxplot(width = 0.12, fill = NA, color = "black", linewidth = 0.6, outlier.shape = NA) +
  
  annotate("point", x = 2, y = neurog2_w, color = "red", size = 3.5) +
  annotate("text", x = 2, y = neurog2_w + 0.055, 
           label = "NEUROG2", 
           color = "red", fontface = "bold", size = 4.2) +
  
  scale_fill_manual(values = c(
    "Ribosomal" = "#a6bddb",
    "bHLH"      = "#2b8cbe",
    "Immune"    = "#cccccc"
  )) +
  
  coord_cartesian(ylim = c(0, 1.02)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  
  theme_ipsum(base_size = 12, plot_title_size = 14) +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(size = 12, color = "#333333"),
    axis.title.y = element_text(size = 11, hjust = 1),
    axis.title.x = element_text(size = 11, hjust = 1)
  ) +
  labs(
    title = "dN/dS ratio comparison: NEUROG2 across genomic benchmarks",
    x = "Gene-set",
    y = "dN/dS ratio (w)"
  )




library(dplyr)
library(ggplot2)
library(hrbrthemes)

df_styled <- df_clean %>%
  mutate(Group = case_when(
    grepl("^RPL|^RPS", Associated.Gene.Name) ~ "Ribosomal",
    Ensembl.Gene.ID %in% bhlh_ids ~ "bHLH",
    grepl("^HLA-|^IL[0-9]|^OAS[1-3]|^MX[12]|^IFN", Associated.Gene.Name) ~ "Immune",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(Group)) %>%
  mutate(Group = factor(Group, levels = c("Ribosomal", "bHLH", "Immune")))

table(df_styled$Group)

ggplot(df_styled, aes(x = Group, y = Homo_sapiens.w, fill = Group)) +
  geom_violin(width = 0.85, color = "black", linewidth = 0.6, trim = TRUE) +
  geom_boxplot(width = 0.12, fill = NA, color = "black", linewidth = 0.6, outlier.shape = NA) +
 
  geom_hline(yintercept = neurog2_w, color = "#d95f02", linetype = "dashed", size = 0.7) +
   
  annotate("point", x = "bHLH", y = neurog2_w, color = "#d95f02", size = 3) +
  annotate("label", x = 2.35, y = neurog2_w, 
           label = paste0("NEUROG2\n(ω = ", round(neurog2_w, 3), ")"), 
           color = "#d95f02", fontface = "bold", size = 3.5, fill = "white", label.size = 0.4) +
  
  scale_fill_manual(values = c(
    "Ribosomal" = "#a6bddb",
    "bHLH"      = "#2b8cbe",
    "Immune"    = "#cccccc"
  )) +
  
  coord_cartesian(ylim = c(0, 1.35)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +
  
  theme_ipsum(base_size = 12, plot_title_size = 14) +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(size = 12, color = "#333333"),
    axis.title.y = element_text(size = 11, hjust = 1),
    axis.title.x = element_text(size = 11, hjust = 1)
  ) +
  labs(
    title = "dN/dS ratio comparison: NEUROG2 across genomic benchmarks",
    x = "Gene-set",
    y = "dN/dS ratio (ω)"
  )

tapply(df_styled$Homo_sapiens.w, df_styled$Group, median)

df_clean %>% filter(Associated.Gene.Name == "NEUROG2") %>% select(Associated.Gene.Name, dN, dS, Homo_sapiens.w)










