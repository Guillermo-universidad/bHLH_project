
library(dplyr)
library(ggplot2)

dades_raw <- read.delim("biomart_chimp_mouse.txt", 
                        sep = "\t", 
                        header = TRUE, 
                        na.strings = c("", "NA"), 
                        stringsAsFactors = FALSE)

colnames(dades_raw) <- c(
  "Human_Gene_ID", "Gene_Name",
  "Chimp_Gene_ID", "Chimp_Homology", "Chimp_dN", "Chimp_dS", "Chimp_Confidence",
  "Mouse_Gene_ID", "Mouse_Homology", "Mouse_dN", "Mouse_dS", "Mouse_Confidence"
)

dades_netes <- dades_raw %>%
  filter(
    Chimp_Homology == "ortholog_one2one",
    Mouse_Homology == "ortholog_one2one",
    Chimp_Confidence == 1,
    Mouse_Confidence == 1,
    !is.na(Chimp_dN), !is.na(Chimp_dS), Chimp_dS > 0,
    !is.na(Mouse_dN), !is.na(Mouse_dS), Mouse_dS > 0
  ) %>%
  mutate(
    Chimp_dNdS = Chimp_dN / Chimp_dS,
    Mouse_dNdS = Mouse_dN / Mouse_dS
  )

nrow(dades_netes)
summary(dades_netes[, c("Chimp_dNdS", "Mouse_dNdS")])


library(tidyr) # Si no el tens instal·lat: install.packages("tidyr")

test_global_wilcox <- wilcox.test(dades_netes$Chimp_dNdS, dades_netes$Mouse_dNdS, paired = TRUE)
print(test_global_wilcox)


cor_global <- cor.test(dades_netes$Chimp_dNdS, dades_netes$Mouse_dNdS, method = "spearman")
print(cor_global)


artefactes_chimp <- dades_netes %>%
  filter(Chimp_dNdS > 2) %>%
  select(Human_Gene_ID, Gene_Name, Chimp_dN, Chimp_dS, Chimp_dNdS, Mouse_dNdS) %>%
  arrange(desc(Chimp_dNdS))
head(artefactes_chimp, 10)

dades_global_llarg <- dades_netes %>%
  select(Gene_Name, Chimp_dNdS, Mouse_dNdS) %>%
  pivot_longer(cols = c(Chimp_dNdS, Mouse_dNdS),
               names_to = "Comparison", values_to = "dNdS") %>%
  mutate(Comparacio = ifelse(Comparison == "Chimp_dNdS", "Humà - Ximpanzé", "Humà - Ratolí"))

ggplot(dades_global_llarg, aes(x = Comparison, y = dNdS, fill = Comparison)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75) +
  coord_cartesian(ylim = c(0, 1.2)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  labs(title = "Genome-Wide Evolutionary Rates (dN/dS) Across Lineages",
       x = "Pairwise Ortholog Comparison", y = "dN/dS Ratio") +
  theme_minimal() +
  theme(legend.position = "none")

neurog2_raw <- dades_raw %>%
  filter(Gene_Name == "NEUROG2")
print(neurog2_raw)

neurog2_detall <- neurog2_raw %>%
  mutate(
    Chimp_dNdS = ifelse(Chimp_dS > 0, Chimp_dN / Chimp_dS, NA),
    Mouse_dNdS = ifelse(Mouse_dS > 0, Mouse_dN / Mouse_dS, NA)
  ) %>%
  select(Gene_Name, Chimp_dN, Chimp_dS, Chimp_dNdS, Mouse_dN, Mouse_dS, Mouse_dNdS)
print(neurog2_detall)


patro_bhlh <- "^(NEUROG|NEUROD|ASCL|ATOH|OLIG|HES|HEY|ID[1-4]|MYOD|MYF|MYOG|TWIST|HAND|TAL[12]|LYL1|TCF[34]|TCF12|TCF15|TCF21|BHLHE|BHLHA|MAX|MYC|MYCN|MYCL|MXD|MNT|MLX|USF[12]|HIF1A|EPAS1|HIF3A|ARNTL|CLOCK|NPAS|SIM[12]|AHR|AHRR|ARNT|SREBF[12]|MITF|TFE[3B]|TFEC|FERD3L|PTF1A|SCX|MESP[12]|MSGN1|FIGLA)"

dades_bhlh <- dades_netes %>%
  mutate(
    Grup = case_when(
      Gene_Name == "NEUROG2" ~ "NEUROG2",
      grepl(patro_bhlh, Gene_Name) ~ "Família bHLH",
      TRUE ~ "Resta del genoma"
    )
  )

resum_conservacio <- dades_bhlh %>%
  group_by(Grup) %>%
  summarise(
    N_gens = n(),
    Mediana_Chimp = median(Chimp_dNdS, na.rm = TRUE),
    Q1_Chimp = quantile(Chimp_dNdS, 0.25, na.rm = TRUE),
    Q3_Chimp = quantile(Chimp_dNdS, 0.75, na.rm = TRUE),
    Mediana_Mouse = median(Mouse_dNdS, na.rm = TRUE),
    Q1_Mouse = quantile(Mouse_dNdS, 0.25, na.rm = TRUE),
    Q3_Mouse = quantile(Mouse_dNdS, 0.75, na.rm = TRUE)
  )
print(resum_conservacio)

if ("NEUROG2" %in% dades_bhlh$Gene_Name) {
  val_mouse_neurog2 <- dades_bhlh$Mouse_dNdS[dades_bhlh$Gene_Name == "NEUROG2"]
  percentil_genoma <- mean(dades_bhlh$Mouse_dNdS <= val_mouse_neurog2) * 100
  cat("NEUROG2 percentile rank in Human-Mouse dN/dS (genome-wide):", round(percentil_genoma, 2), "%\n")
}

wilcox_bhlh_chimp <- wilcox.test(Chimp_dNdS ~ (Grup != "Resta del genoma"), data = dades_bhlh)
wilcox_bhlh_mouse <- wilcox.test(Mouse_dNdS ~ (Grup != "Resta del genoma"), data = dades_bhlh)
print(wilcox_bhlh_chimp)
print(wilcox_bhlh_mouse)

dades_plot_bhlh <- dades_bhlh %>%
  select(Gene_Name, Grup, Chimp_dNdS, Mouse_dNdS) %>%
  pivot_longer(cols = c(Chimp_dNdS, Mouse_dNdS),
               names_to = "Comparison", values_to = "dNdS") %>%
  mutate(
    Comparison = ifelse(Comparison == "Chimp_dNdS", "Human - Chimpanzee", "Human - Mouse"),
    Box_Group = ifelse(Grup %in% c("NEUROG2", "Família bHLH", "bHLH Family"), 
                       "bHLH Family", "Rest of Genome")
  )

ggplot(dades_plot_bhlh, aes(x = Box_Group, y = dNdS, fill = Box_Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.55) +
  
  geom_point(data = filter(dades_plot_bhlh, Gene_Name == "NEUROG2"),
             color = "#D62728", size = 2.2) +
  
  geom_label(data = filter(dades_plot_bhlh, Gene_Name == "NEUROG2"),
             aes(label = paste0("NEUROG2 (", round(dNdS, 3), ")")),
             nudge_x = 0.30,
             nudge_y = 0.05,
             fill = "white",
             color = "#D62728",
             fontface = "bold",
             size = 2.8,
             label.padding = unit(0.18, "lines"),
             label.size = 0.25) +
  
  facet_wrap(~Comparison) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(title = "Evolutionary Conservation of NEUROG2 and the bHLH Family",
       subtitle = "Comparison of purifying selection across primate and rodent lineages",
       x = "",
       y = "dN/dS Ratio") +
  scale_fill_manual(values = c("bHLH Family" = "#F48C84", "Rest of Genome" = "#4DC4C7")) +
  theme_minimal() +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 10, color = "gray30"),
        strip.text = element_text(face = "bold", size = 11),
        axis.text.x = element_text(face = "bold", size = 10))




rm(list = ls()) 
setwd("C:/Users/oriol/Desktop/Oriol/Master/Principles of genome bioinformatics/bHLH project")

library(dplyr)
library(tidyr)
library(ggplot2)

raw_data <- read.delim("biomart_chimp_mouse_cow.txt",
                       sep = "\t",
                       header = TRUE,
                       na.strings = c("", "NA"),
                       stringsAsFactors = FALSE)

colnames(raw_data) <- c(
  "Human_Gene_ID", "Gene_Name",
  "Chimp_Gene_ID", "Chimp_Homology", "Chimp_dN", "Chimp_dS", "Chimp_Confidence",
  "Mouse_Gene_ID", "Mouse_Homology", "Mouse_dN", "Mouse_dS", "Mouse_Confidence",
  "Cow_Gene_ID",   "Cow_Homology",   "Cow_dN",   "Cow_dS",   "Cow_Confidence"
)

clean_data <- raw_data %>%
  filter(
    Chimp_Homology == "ortholog_one2one",
    Mouse_Homology == "ortholog_one2one",
    Cow_Homology   == "ortholog_one2one",
    Chimp_Confidence == 1,
    Mouse_Confidence == 1,
    Cow_Confidence   == 1,
    !is.na(Chimp_dN), !is.na(Chimp_dS), Chimp_dS > 0,
    !is.na(Mouse_dN), !is.na(Mouse_dS), Mouse_dS > 0,
    !is.na(Cow_dN),   !is.na(Cow_dS),   Cow_dS > 0
  ) %>%
  mutate(
    Chimp_dNdS = Chimp_dN / Chimp_dS,
    Mouse_dNdS = Mouse_dN / Mouse_dS,
    Cow_dNdS   = Cow_dN   / Cow_dS
  )

cat("Number of shared high-confidence 1:1 orthologs:", nrow(clean_data), "\n")
summary(clean_data[, c("Chimp_dNdS", "Mouse_dNdS", "Cow_dNdS")])

wilcox_chimp_mouse <- wilcox.test(clean_data$Chimp_dNdS, clean_data$Mouse_dNdS, paired = TRUE)
wilcox_chimp_cow   <- wilcox.test(clean_data$Chimp_dNdS, clean_data$Cow_dNdS,   paired = TRUE)
wilcox_mouse_cow   <- wilcox.test(clean_data$Mouse_dNdS, clean_data$Cow_dNdS,   paired = TRUE)

print(wilcox_chimp_mouse)
print(wilcox_chimp_cow)
print(wilcox_mouse_cow)

cor_chimp_mouse <- cor.test(clean_data$Chimp_dNdS, clean_data$Mouse_dNdS, method = "spearman")
cor_chimp_cow   <- cor.test(clean_data$Chimp_dNdS, clean_data$Cow_dNdS,   method = "spearman")
cor_mouse_cow   <- cor.test(clean_data$Mouse_dNdS, clean_data$Cow_dNdS,   method = "spearman")

print(cor_chimp_mouse)
print(cor_chimp_cow)
print(cor_mouse_cow)

extreme_artifacts <- clean_data %>%
  filter(Chimp_dNdS > 2 | Mouse_dNdS > 2 | Cow_dNdS > 2) %>%
  select(Human_Gene_ID, Gene_Name,
         Chimp_dN, Chimp_dS, Chimp_dNdS,
         Mouse_dN, Mouse_dS, Mouse_dNdS,
         Cow_dN,   Cow_dS,   Cow_dNdS) %>%
  arrange(desc(Chimp_dNdS))

head(extreme_artifacts, 10)

global_long <- clean_data %>%
  select(Gene_Name, Chimp_dNdS, Mouse_dNdS, Cow_dNdS) %>%
  pivot_longer(
    cols = c(Chimp_dNdS, Mouse_dNdS, Cow_dNdS),
    names_to = "Comparison",
    values_to = "dNdS"
  ) %>%
  mutate(
    Comparison = factor(
      Comparison,
      levels = c("Chimp_dNdS", "Mouse_dNdS", "Cow_dNdS"),
      labels = c("Human - Chimpanzee", "Human - Mouse", "Human - Cow")
    )
  )

ggplot(global_long, aes(x = Comparison, y = dNdS, fill = Comparison)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.55) +
  coord_cartesian(ylim = c(0, 1.2)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  labs(
    title = "Genome-Wide Evolutionary Rates (dN/dS) Across Lineages",
    subtitle = "Shared 1:1 high-confidence orthologs (dashed line indicates neutrality, dN/dS = 1)",
    x = "Pairwise Ortholog Comparison",
    y = "dN/dS Ratio"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, color = "gray30"),
    axis.text.x = element_text(face = "bold", size = 10)
  )

neurog2_raw <- raw_data %>%
  filter(Gene_Name == "NEUROG2")
print(neurog2_raw)

neurog2_detail <- neurog2_raw %>%
  mutate(
    Chimp_dNdS = ifelse(Chimp_dS > 0, Chimp_dN / Chimp_dS, NA),
    Mouse_dNdS = ifelse(Mouse_dS > 0, Mouse_dN / Mouse_dS, NA),
    Cow_dNdS   = ifelse(Cow_dS > 0,   Cow_dN   / Cow_dS,   NA)
  ) %>%
  select(
    Gene_Name,
    Chimp_dN, Chimp_dS, Chimp_dNdS, Chimp_Confidence,
    Mouse_dN, Mouse_dS, Mouse_dNdS, Mouse_Confidence,
    Cow_dN,   Cow_dS,   Cow_dNdS,   Cow_Confidence
  )
print(neurog2_detail)


bhlh_pattern <- "^(NEUROG|NEUROD|ASCL|ATOH|OLIG|HES|HEY|ID[1-4]|MYOD|MYF|MYOG|TWIST|HAND|TAL[12]|LYL1|TCF[34]|TCF12|TCF15|TCF21|BHLHE|BHLHA|MAX|MYC|MYCN|MYCL|MXD|MNT|MLX|USF[12]|HIF1A|EPAS1|HIF3A|ARNTL|CLOCK|NPAS|SIM[12]|AHR|AHRR|ARNT|SREBF[12]|MITF|TFE[3B]|TFEC|FERD3L|PTF1A|SCX|MESP[12]|MSGN1|FIGLA)"

bhlh_data <- clean_data %>%
  mutate(
    Group = case_when(
      Gene_Name == "NEUROG2" ~ "NEUROG2",
      grepl(bhlh_pattern, Gene_Name) ~ "bHLH Family",
      TRUE ~ "Rest of Genome"
    )
  )

conservation_summary <- bhlh_data %>%
  group_by(Group) %>%
  summarise(
    N_Genes      = n(),
    Median_Chimp = median(Chimp_dNdS, na.rm = TRUE),
    Q1_Chimp     = quantile(Chimp_dNdS, 0.25, na.rm = TRUE),
    Q3_Chimp     = quantile(Chimp_dNdS, 0.75, na.rm = TRUE),
    Median_Mouse = median(Mouse_dNdS, na.rm = TRUE),
    Q1_Mouse     = quantile(Mouse_dNdS, 0.25, na.rm = TRUE),
    Q3_Mouse     = quantile(Mouse_dNdS, 0.75, na.rm = TRUE),
    Median_Cow   = median(Cow_dNdS,   na.rm = TRUE),
    Q1_Cow       = quantile(Cow_dNdS,   0.25, na.rm = TRUE),
    Q3_Cow       = quantile(Cow_dNdS,   0.75, na.rm = TRUE),
    .groups = "drop"
  )
print(conservation_summary)

if ("NEUROG2" %in% bhlh_data$Gene_Name) {
  val_chimp <- bhlh_data$Chimp_dNdS[bhlh_data$Gene_Name == "NEUROG2"]
  val_mouse <- bhlh_data$Mouse_dNdS[bhlh_data$Gene_Name == "NEUROG2"]
  val_cow   <- bhlh_data$Cow_dNdS[bhlh_data$Gene_Name == "NEUROG2"]
  
  cat("NEUROG2 genome-wide percentile (Human - Chimpanzee):",
      round(mean(bhlh_data$Chimp_dNdS <= val_chimp) * 100, 2), "%\n")
  cat("NEUROG2 genome-wide percentile (Human - Mouse):",
      round(mean(bhlh_data$Mouse_dNdS <= val_mouse) * 100, 2), "%\n")
  cat("NEUROG2 genome-wide percentile (Human - Cow):",
      round(mean(bhlh_data$Cow_dNdS   <= val_cow)   * 100, 2), "%\n")
}

wilcox_bhlh_chimp <- wilcox.test(Chimp_dNdS ~ (Group != "Rest of Genome"), data = bhlh_data)
wilcox_bhlh_mouse <- wilcox.test(Mouse_dNdS ~ (Group != "Rest of Genome"), data = bhlh_data)
wilcox_bhlh_cow   <- wilcox.test(Cow_dNdS   ~ (Group != "Rest of Genome"), data = bhlh_data)

print(wilcox_bhlh_chimp)
print(wilcox_bhlh_mouse)
print(wilcox_bhlh_cow)

plot_bhlh_data <- bhlh_data %>%
  select(Gene_Name, Group, Chimp_dNdS, Mouse_dNdS, Cow_dNdS) %>%
  pivot_longer(
    cols = c(Chimp_dNdS, Mouse_dNdS, Cow_dNdS),
    names_to = "Comparison",
    values_to = "dNdS"
  ) %>%
  mutate(
    Comparison = factor(
      Comparison,
      levels = c("Chimp_dNdS", "Mouse_dNdS", "Cow_dNdS"),
      labels = c("Human - Chimpanzee", "Human - Mouse", "Human - Cow")
    ),
    Box_Group = factor(
      ifelse(Group %in% c("NEUROG2", "bHLH Family"), "bHLH Family", "Rest of Genome"),
      levels = c("bHLH Family", "Rest of Genome")
    )
  )

ggplot(plot_bhlh_data, aes(x = Box_Group, y = dNdS, fill = Box_Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.55) +
  
  geom_point(
    data = filter(plot_bhlh_data, Gene_Name == "NEUROG2"),
    color = "#D62728",
    size = 2.2
  ) +
  
  geom_label(
    data = filter(plot_bhlh_data, Gene_Name == "NEUROG2"),
    aes(label = paste0("NEUROG2 (", round(dNdS, 3), ")")),
    nudge_x = 0.3,
    nudge_y = -0.02,
    fill = "white",
    color = "#D62728",
    fontface = "bold",
    size = 2.5,
    label.padding = unit(0.16, "lines"),
    label.size = 0.25
  ) +
  
  facet_wrap(~Comparison) +
  coord_cartesian(ylim = c(0, 1.05)) +
  labs(
    title = "Evolutionary Conservation of NEUROG2 and the bHLH Family",
    subtitle = "Comparison of purifying selection across primate, rodent, and ungulate lineages",
    x = "",
    y = "dN/dS Ratio"
  ) +
  scale_fill_manual(values = c("bHLH Family" = "#F48C84", "Rest of Genome" = "#4DC4C7")) +
  theme_minimal() +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, color = "gray30"),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(face = "bold", size = 9.5)
  )