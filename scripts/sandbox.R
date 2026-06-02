
# Halling scores ----------------------------------------------------------
library(tidyverse)
library(here)
root_path <- here()
projects_path <- str_remove(root_path, "/[A-z]+$")

cons_scores <- readxl::read_xlsx(here(projects_path, "ukbb","data", "conservation_scores", "pnas.1600385113.sd02_modified.xlsx"))
cons_scores_tidy <- cons_scores %>% 
  pivot_longer(-"residue", names_to = "position", values_to = "frequency") %>% 
  mutate(pos = as.numeric(position)+1) %>% 
  arrange(pos) %>% 
  select(-position)

cons_scores_tidy %>% 
  filter(frequency != 0) %>% 
  distinct(frequency) %>% 
  slice_min(frequency, n = 5)
1/0.00476 
# with a reciprocal value of 210, it is possible that data include data from 210 species. 
# 251 Lines in S1 incl headers and spaces

# Anastacia data
# position_12_ef_hands <- c(32, 68, 105, 141) # provided by MTO
# cons_scores_tidy %>% 
#   filter(pos %in% position_12_ef_hands) %>% 
#   filter(residue %in% c("E", "A", "K"))
# 
# cons_scores_tidy %>% 
#   filter(pos %in% position_12_ef_hands) %>% 
#   group_by(pos) %>% 
#   slice_max(frequency, n = 3)

# run visualisation_mutations
cons_scores_tidy <- left_join(
  cons_scores_tidy, 
  icalmv2_updated %>% 
    select(affected_aa, amino_acid_change, pos, substituted_aa),
  by = c("pos", "residue" = "affected_aa"))

# labels <- cons_scores_tidy %>% 
#   distinct()
#   na.omit()


# mean by EF hand
# mean mutation rates by EF hand

EF1 <- c(21:32)
EF2 <- c(57:68)
EF3 <- c(94:105)
EF4 <- c(130:141)
EF_vec <- c(EF1, EF2, EF3, EF4)
# fixme LOOOPS
# FIX STRUCTURE. USE CASE_WHEN
cons_scores_tidy <- cons_scores_tidy %>% 
  mutate(structure = 
           if_else(pos %in% EF1, "EF1", 
                   if_else(pos %in% EF2, "EF2",
                           if_else(pos %in% EF3, "EF3",
                                   if_else(pos %in% EF4, "EF4",NA)))))


# most frequent aa per position
most_freq_per_pos <- cons_scores_tidy %>% 
  group_by(pos) %>% 
  slice_max(frequency, n = 1) %>% 
  ungroup

ef_limits <- most_freq_per_pos %>% 
  na.omit() %>% 
  group_by(structure) %>% 
  reframe(limits = range(pos)) %>% 
  pull()

# most_freq_per_pos <- most_freq_per_pos %>% 
#   left_join(.,
#             icalmv2_updated %>% 
#               select(affected_aa, pos) %>% 
#               distinct() %>% 
#               mutate(obs_status = "icalm"),
#             by = c("pos", "residue" = "affected_aa")) 

# dot + line
most_freq_per_pos %>% 
  ggplot(aes(x = pos, y = frequency)) + 
  geom_point(data = most_freq_per_pos, aes(color = structure)) + 
  geom_line(alpha = 0.2) +
  scale_y_continuous(limits = c(0,1)) + 
  scale_x_continuous(breaks = c(1, ef_limits, 149),
                     labels = c(1, ef_limits, 149))
# repeat with registry labels and vline to EF hands - highlight cardiac variants compared to evolutionary conservation

most_freq_per_pos %>% 
  ggplot(aes(x = pos, y = frequency)) + 
  geom_point(data = most_freq_per_pos, aes(color = obs_status)) + 
  geom_line(alpha = 0.2) +
  scale_y_continuous(limits = c(0,1)) + 
  scale_x_continuous(breaks = c(1, ef_limits, 149),
                     labels = c(1, ef_limits, 149)) + 
  geom_vline(xintercept = ef_limits)
  

# boxplots
most_freq_per_pos %>% 
  ggplot(aes(x = structure, y = frequency, color = structure)) + 
  geom_boxplot(outlier.shape = NA) + 
  geom_point(alpha = 0.5, position = position_jitterdodge(dodge.width = 0.80)) +
  scale_y_continuous(limits = c(0,1))

most_freq_per_pos_EF <- most_freq_per_pos %>% 
  na.omit()

kruskal.test(frequency ~ structure, data = most_freq_per_pos)

most_freq_per_pos %>% 
  ggplot(aes(x = structure, y = frequency)) + 
  geom_boxplot(outlier.shape = NA) + 
  geom_point(data = most_freq_per_pos, aes(color = obs_status), 
             alpha = 0.5, position = position_jitterdodge(dodge.width = 0.80)) +
  scale_y_continuous(limits = c(0,1))


# no significant difference among groups. Conservation of preferred is similar among EF hands
# what about UKB variants? located in C-term inside or outside EF hands?


### Same data as in Fig 2 (HALLING) but represented differently - fix only if necessary!
#niceto: compositional data analysis per residue in EF hands to HIGHLIGHT - to few data points? Only four compositions to compare
cons_scores_tidy %>% 
  filter(structure %in% c("EF1", "EF2", "EF3", "EF4")) %>%
  ggplot(aes(x = pos, y = residue, fill = frequency)) + 
  geom_tile(color = "white",
            lwd = 1.5,
            linetype = 1) +
  scale_x_continuous(labels = EF_vec, breaks = EF_vec) + 
  facet_wrap(~structure, ncol = 1, scales = "free_x") + 
  scale_fill_gradient(low = "white", high = "#084594")

cons_scores_tidy %>% 
  na.omit() %>% 
  # filter(structure == "EF1") %>% 
  ggplot(aes(x = pos, y = residue, fill = frequency)) + 
  geom_tile(color = "white",
            lwd = 1.5,
            linetype = 1) +
  scale_x_continuous(labels = EF_vec, breaks = EF_vec) + 
  facet_wrap(~structure, ncol = 1, scales = "free_x") + 
  scale_fill_gradient(low = "white", high = "#084594")



# mutation rates ----------------------------------------------------------

# CDS_SNVs <- CDS_SNVs %>% 
#   mutate(structure = 
#            if_else(protein_position %in% EF1, "EF1", 
#                    if_else(protein_position %in% EF2, "EF2",
#                            if_else(protein_position %in% EF3, "EF3",
#                                    if_else(protein_position %in% EF4, "EF4", "Remaining residues")))))
# 
# CDS_SNVs %>% 
#   filter(str_detect(consequence, "missense_variant")) %>% 
#   ggplot(aes(x = structure, y = erv_rel_rate , color = structure)) + 
#   geom_boxplot(outlier.shape = NA) + 
#   geom_point(alpha = 0.5, position = position_jitterdodge(dodge.width = 0.80)) +
#   scale_y_continuous(trans = "log10") +
#   labs(y = "Frequency", 
#        x = "Structure",
#        color = "Structure")
# 
# CDS_SNVs %>% 
#   filter(str_detect(consequence, "missense_variant")) %>% 
#   group_by(structure, gene_name) %>% 
#   slice_max(erv_rel_rate, n = 1) %>% 
#   arrange(structure, gene_name) %>%
#   select(gene_name, mutation_type, cpg_status, aa_change)



# Poisson  ----------------------------------------------------------------
# Example data
df <- data.frame(
  observed = c(0,1,4,7,2,10),
  expected = c(0.2,0.5,3,2,1.8,3)
)

# Pearson residuals
df$residual <- (df$observed - df$expected) /
  sqrt(df$expected)

# Exact upper-tail Poisson p-values
df$p_value <- 1 - ppois(df$observed - 1,
                        lambda = df$expected)

# Multiple-testing correction
df$p_adj <- p.adjust(df$p_value,
                     method = "BH")

# Rank most abnormal
df <- df[order(df$p_adj), ]

print(df)





# splitted rates ----------------------------------------------------------



    


# N98_sequence_long <- N98_sequence %>% 
#   mutate(pattern = thirteen_mer) %>% 
#   pivot_longer(cols = central_nt:pattern)
# 
# selected_kmers <- N98_sequence_long$value %>% unique %>% sort
# 
# 
# N98_sequence_long


# A2G_kmer_filt_long <- readRDS(here(processed_path, "A2G_kmer_filt_long.rds"))
# 
# 
# A2G_kmer_filt_long %>% 
#   count(name)
#   
# A2G_kmer_filt_long %>% 
#   filter(!name %in% c("central_nt", "central_3mer"))
# 
# A2G_kmer_filt_long %>% 
#   filter(central_3mer == "AAT")


# pattern_mut_rates <- N98_sequence_long %>% 
#   select(name, value) %>% 
#   distinct() %>% 
#   left_join(., A2G_kmer_filt_long,
#             by = c("name", "value"))

pattern_mut_rates <- N98_sequence_long %>% 
  select(name, value) %>% 
  distinct() %>% 
  left_join(., A2G_kmer_filt_long,
            by = c("value"))

# mean_mut_rates <- pattern_mut_rates %>% 
#   group_by(value) %>% 
#   reframe(n = n(), 
#           mean = mean(scaled_rate))

# A2G_mean_rate <- mean_mut_rates %>% 
#   filter(value == "A") %>% 
#   pull(mean)

# mean_mut_rates <- mean_mut_rates %>% 
#   mutate(relative_mutation_rate = mean/A2G_mean_rate) # normalised earlier for CI

# kmer_levels <- c("Central 3mer", "Central 5mer", "Central 7mer", 
#                  "Central 9mer", "Central 11mer", "Central 13mer")

# pattern_mut_rates
# 
# 
# N98_sequence_long <- N98_sequence_long %>% 
#   left_join(mean_mut_rates) %>% 
#   filter(value != "A") %>% 
#   mutate(name = str_replace_all(name, c("pattern" = "central_13mer",
#                                         "central_" = "Central ")),
#          name = factor(name, levels = kmer_levels),
#          gene_name = factor(gene_name, levels = cam_genes)) 

# N98_sequence_long %>%
#   ggplot(aes(x = value, y = relative_mutation_rate, color = gene_name)) +
#   geom_point(size = 2.5,
#              position = position_dodge(width = 0.5)) +
#   facet_wrap(~name, scales = "free_x", ncol = 6) +
#   labs(
#     x = "",
#     y = "Mutation rate normalised to mean A>G rate",
#     color = "Gene name") +
#   scale_color_manual(values = selected_colors$gene_name)
# 
# N98_sequence_long_fc <- left_join(
#   N98_sequence_long %>% 
#     filter(gene_name == "CALM3") %>% 
#     select(gene_name, name, mean), 
#   N98_sequence_long %>%
#     select(name, mean, gene_name) %>% 
#     pivot_wider(values_from = mean, names_from = gene_name), 
#   by = "name") %>%
#   mutate(CALM1_fc = CALM1/mean,
#          CALM2_fc = CALM2/mean,
#          CALM3_fc = CALM3/mean) %>% 
#   select(name, ends_with("fc")) %>% 
#   pivot_longer(cols = -c(name), names_to = "comparison", values_to = "fold_change_to_CALM3") %>% 
#   mutate(gene_name = comparison %>% str_remove(., "_fc"))
# 
# 
# p1 <- left_join(N98_sequence_long, N98_sequence_long_fc,
#                 by = c("name", "gene_name")) %>%
#   ggplot(aes(x = value, y = fold_change_to_CALM3, color = gene_name)) +
#   geom_point(size = 2.5,
#              position = position_dodge(width = 0.5)) +
#   facet_wrap(~name, scales = "free_x", ncol = 6) +
#   labs(
#     x = "",
#     y = bquote("Mutation rate normalised to "~italic("CALM3")),
#     color = "Gene name") +
#   scale_color_manual(values = selected_colors$gene_name) +
#   theme(axis.text.x = element_text(size = 14),
#         axis.text.y = element_text(size = 14),
#         axis.title.x = element_text(size = 16),
#         axis.title.y = element_text(size = 16),
#         strip.text = element_text(size = 14),
#         legend.title = element_text(size = 16),
#         legend.text = element_text(size = 14, face = "italic"))
