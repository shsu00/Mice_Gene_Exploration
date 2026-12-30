
# Mouse Protein Expression Exploration ------------------------------------


# Setup -------------------------------------------------------------------

library(tidyverse)
library(readxl)
library(broom)

mice_df <- read_csv("Data_Cortex_Nuclear.csv")

glimpse(mice_df)

# 0: Plan --------------------------------------------------------------------

# Answer 3 Questions:

#1. Which proteins are associated with contextual learning in control (non-trisomic) mice?
#   Compare protein expression (DV) between C-S and S-C groups (IV). Get top 5 proteins of interest.
#   Population subset: saline treatment, non-trisomic mice. 

#2. Is there  a difference in how those proteins are expressed for control and trisomic mice?
#   Compare protein expression of 5 proteins of interest between control and trisomic groups (IV)
#   Population subset: mice with C-S, saline treatment (CV). 

#3. Does the drug make a difference in learning for trisomic mice?
#   Compare protein expression of the 5 proteins of interest (DV) between Saline and Memantine treatment mice (IV).
#   Population subset: Trisomic mice in C-S context (CV)
#   Note: Compare results to Graph in #2 to identify if the drug's effect helps move protein expression in trisomic mice closer to control values.


# 1: Discover Proteins Associated with Contextual Learning ----------------------------

# Clean the dataframe by collapsing the 15 samples of expression per protein per mouse into average expression for each protein per mouse
# and reformatting the table to have Protein and Protein Expression as side-by-side columns.
mice_clean <- mice_df %>% 
  mutate(MouseID = str_extract(MouseID, "^[^_]+")) %>%
  summarize(across(where(is.numeric), ~mean(.x, na.rm = TRUE)), .by = c(MouseID, Genotype, Treatment, Behavior, class)) %>%
  relocate(Genotype, Treatment, Behavior, class, .after = last_col()) %>%
  pivot_longer(cols = ends_with("_N"), names_to = "Protein", values_to = "Protein_Expression") %>%
  relocate(Genotype, Treatment, Behavior, class, .after = last_col())

# Select for the control mice in the saline treatment. 
saline_control_mice <- mice_clean %>%
  filter(class == "c-CS-s" | class == "c-SC-s")

# Calculate Mean Difference and Log2 Fold Change for expression of each protein.
saline_control_calculations <- saline_control_mice %>%
  summarize(Mean_Expression = mean(Protein_Expression, na.rm = TRUE), .by = c(Protein, Behavior)) %>%
  pivot_wider(names_from = Behavior, values_from = Mean_Expression) %>%
  rename("Mean_Expression_CS" = "C/S", "Mean_Expression_SC" = "S/C") %>%
  mutate(
    Abs_Mean_Difference = abs(Mean_Expression_CS - Mean_Expression_SC), 
    Abs_Log2FC = abs(log2(Mean_Expression_CS/Mean_Expression_SC))
  ) %>%
  arrange(desc(Abs_Mean_Difference))

# Filter for proteins in 80th percentile of both mean difference in expression and log2 fold change in expression.
proteins_of_interest <- saline_control_calculations %>%
  filter(
    Abs_Mean_Difference >= quantile(Abs_Mean_Difference, 0.8),
    Abs_Log2FC >= quantile(Abs_Log2FC, 0.8)
  )

# Graph

# Select the raw data for proteins of interest.
plot_part1_data <- saline_control_mice %>%
  semi_join(proteins_of_interest, by = "Protein")

plot_part1_data %>% 
  ggplot(aes(x = Behavior, y = Protein_Expression, fill = Behavior)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.35) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 2) +
  geom_jitter(aes(color = Behavior)) +
  facet_wrap(~Protein, scales = "free_y", nrow = 2) +
  labs(title = "Expression of Top 10 Learning-Associated Proteins in Control Saline Mice",
       subtitle = "Individual mouse expression (dots), median/IQR (box), and group mean (black diamond)",
       x = "Condition (C/S = Context-Shock Learning, S/C = Shock-Context Control)",
       y = "Normalized Protein Expression",
       caption = "Data from UC Irvine Machine Learning Repository (2015)"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
  ) +
  scale_fill_brewer(palette = 'Dark2') +
  scale_color_brewer(palette = 'Dark2')

ggsave("figures/01_control_learning_proteins.png")

# 2: Discover Difference in Protein Expression Between Control and Trisomic Mice ---

saline_learning_mice <- mice_clean %>% 
  filter(Behavior == "C/S" & Treatment == "Saline")

protein_tests <- saline_learning_mice %>%
  semi_join(proteins_of_interest, by = "Protein") %>%
  group_by(Protein) %>%
  reframe(tidy(t.test(Protein_Expression ~ Genotype))) %>%
  mutate(
    Diff_Ts65Dn_vs_Control = estimate2 - estimate1,
    Log2FC = log2(estimate2 / estimate1),
    p_adj = p.adjust(p.value, method = "BH")
  ) %>%
  arrange(p.value)

# protein_tests shows that we cannot reject the null hypothesis
# Null hypothesis = there is no difference in expression of these 10 learning-associated proteins between control and trisomic mice
# The learning deficit in trisomic mice does not appear to be driven by reduced levels
# of these 10 proteins during context-shock, suggesting other pathways or proteins are responsible.


# 3: Discover Effect of Memantine on Trisomic Mice ------------------------

# Filter for trisomic mice in learning condition
trisomic_learning_mice <- mice_clean %>%
  filter(
    Genotype == "Ts65Dn",
    Behavior == "C/S"   
  )

# Conduct t test to see if mean expression per protein differs in memantine vs saline conditions for trisomic mice
drug_results <- trisomic_learning_mice %>%
  group_by(Protein) %>%
  reframe(tidy(t.test(Protein_Expression ~ Treatment))) %>%
  mutate(p_adj = p.adjust(p.value, method = "BH")) %>%
  arrange(p.value)

# View the top proteins shifted by memantine
# Memantine changes protein expression of proteins that are not the top 10 proteins found in part 1,
# indicating that the drug supports learning through boosting a different pathway
top_memantine_proteins <- drug_results %>% filter(p.value < 0.05)

# Baseline for comparison: conduct t test to see if mean expression per protein differs in memantine vs saline conditions for control mice 
control_drug_check <- mice_clean %>%
  filter(
    Genotype == "Control",
    Behavior == "C/S"
  ) %>%
  group_by(Protein) %>%
  reframe(tidy(t.test(Protein_Expression ~ Treatment)))

# Upon viewing, we see memantine impacts different proteins in control mice 
control_drug_check %>% filter(p.value < 0.05)

# Graph
trisomic_learning_mice %>%
  inner_join(top_memantine_proteins %>% select(Protein, p.value), by = "Protein") %>%
  mutate(Protein = fct_reorder(Protein, p.value)) %>%
  ggplot(aes(x = Treatment, y = Protein_Expression, fill = Treatment)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.35) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 2) +
  geom_jitter(aes(color = Treatment)) +
  facet_wrap(~Protein, scales = "free_y") +
  labs(title = "Memantine Shifts Expression of Five Proteins in Trisomic Context-Shock Mice",
       subtitle = "Displayed proteins demonstrated statistically significant change in protein expression under drug condition",
       caption = "Data from UC Irvine Machine Learning Repository (2015)",
       x = "Treatment",
       y = "Protein Expression",
       ) +
  scale_fill_brewer(palette = 'Dark2') +
  theme_minimal() +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
  ) +
  scale_color_brewer(palette = 'Dark2')

ggsave("figures/02_memantine_top5_boxplots.png")

# 1. Add Log2FC and direction categories to 77-protein t-test results
volcano_data <- drug_results %>%
  mutate(
    Log2FC = log2(estimate1 / estimate2),
    neg_log10_p = -log10(p.value),
    Direction = case_when(
      p.value < 0.05 & Log2FC > 0 ~ "Increased with Memantine",
      p.value < 0.05 & Log2FC < 0 ~ "Decreased with Memantine",
      TRUE ~ "Not Significant"
    ),
    label = if_else(p.value < 0.05, Protein, NA_character_)
  )

# 2. Plot all 77 proteins
ggplot(volcano_data, aes(x = Log2FC, y = neg_log10_p, color = Direction)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray40") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "gray60") +
  geom_text(aes(label = label), size = 3.5, fontface = "bold", show.legend = FALSE, nudge_y = 0.15) +
  scale_color_manual(
    values = c(
      "Decreased with Memantine" = RColorBrewer::brewer.pal(3, "Dark2")[1],
      "Increased with Memantine" = RColorBrewer::brewer.pal(3, "Dark2")[2],
      "Not Significant" = "grey75"
    )
  ) +
  labs(
    title = "Memantine Significantly Alters Five Proteins Across the Trisomic Proteome",
    subtitle = "All 77 proteins in Ts65Dn + C/S mice (Memantine vs. Saline; dashed line = raw p < 0.05)",
    x = "Log2 Fold Change (Memantine / Saline)",
    y = "-Log10(p-value)",
    color = NULL,
    caption = "Data from UC Irvine Machine Learning Repository (2015)"
  ) +
  theme_minimal() +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )
ggsave("figures/03_memantine_volcano_plot.png")
