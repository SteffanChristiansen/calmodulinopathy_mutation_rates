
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




# highest mutation rates in EF --------------------------------------------

CDS_SNVs %>% 
  filter(str_detect(consequence, "missense_variant")) %>% 
  filter(erv_rel_rate > 0.02) %>% 
  # group_by(structure, gene_name) %>% 
  # slice_max(erv_rel_rate, n = 1) %>% 
  # arrange(structure, gene_name) %>%
  count(cpg_status)

CDS_SNVs %>% 
  filter(str_detect(consequence, "missense_variant")) %>% 
  filter(erv_rel_rate > 0.03) %>% 
  filter(cpg_status == "no") %>% 
  select(gene_name, mutation_type, cpg_status, aa_change) 

# I64T and N54S are unobserved. N54I in Nyegaard 2012. I64T in UKB. 




# E140V -------------------------------------------------------------------
cons_scores_tidy %>% filter(pos == 140)
CDS_SNVs %>% filter(aa_change == "E140V") %>% print(width = Inf)



# ukb mutations in ef -----------------------------------------------------



atlas_path <- "C:/Users/QJ17ZB/OneDrive - Aalborg Universitet/Calmodulin Atlas/01-atlas"
atlas_v24 <- readxl::read_xlsx(here(atlas_path, "Calmodulin-Atlas_v24.xlsx"), sheet = 2, n_max = 368) %>% 
  s_names()

atlas_v24 <- atlas_v24 %>%
  mutate(pos = str_extract(genomic.position.grch38, "[0-9]+_[0-9]+") %>% 
           str_remove("^[0-9]+_") %>% 
           as.numeric,
         ref = str_extract(genomic.position.grch38, "[0-9]+_[0-9]+_[A-Z]") %>% 
           str_remove("[0-9]+_[0-9]+_"),
         alt = str_extract(genomic.position.grch38, "[A-Z]$"))

known_variants <- atlas_v24 %>% 
  select(gene, genomic.position.grch38, repository, aa.change, aa.residue, pos, ref, alt) %>% 
  distinct()

icalm2_variants <- known_variants %>% 
  filter(repository == "iCalmR")

# needs to be updated to latest UKB version
UKB_variants <- known_variants %>% 
  filter(repository == "UKB")


UKB_variants <- UKB_variants %>% 
  mutate(structure = 
         if_else(aa.residue %in% EF1, "EF1", 
                 if_else(aa.residue %in% EF2, "EF2",
                         if_else(aa.residue %in% EF3, "EF3",
                                 if_else(aa.residue %in% EF4, "EF4", "Remaining residues")))))

UKB_variants %>% count(structure)

# check halling scores of UKB and iCalm variants





# Expected mutational burden per structure 2026.08.04 -----------------------------------------------------------
# 
# # Calculate observed per EF hand. 
# # Chi square obs/expected. Possible when N is missing?
# # biomial test?
# 
# # https://www.youtube.com/watch?v=_DSs9dgf8Qc
# binom.test(5, 30, 1/6)
# binom.test(18, 30, 1/6) # two-tailed (as in example with dices)
# # prob of sucess seems to be 18/30
# 
# 
# binom.test(18, 30, 1/6)
# binom.test(6, 10, 1/6) 
# # CI and p-value affected by x and n
# 
# 
# ### Test for usage for de novo variants in EF hands
# binom.test(18, 30, 1/6)
# binom.test(6, 10, 1/6) 
# 
# 
# ## chat gpt example "Statistical Test Proposal R" --------------------------------------------------------
# # Expected probabilities for 10 observations
# p <- c(0.1, 0.3, 0.8, 0.2, 0.6, 0.5, 0.9, 0.4, 0.7, 0.2)
# 
# # Observed outcomes (1 = event, 0 = no event)
# obs <- c(0, 1, 1, 0, 1, 0, 1, 1, 1, 0)
# 
# # The expected number of events is
# E <- sum(p)
# 
# # The variance is
# V <- sum(p * (1 - p))
# 
# # The observed number of events is 
# O <- sum(obs)
# 
# # Compute a z-score:
# z <- (O - E) / sqrt(V)
# z
# 
# # Two-sided
# 2 * pnorm(-abs(z))
# 
# # More events than expected
# pnorm(z, lower.tail = FALSE)
# 
# # Fewer events than expected
# pnorm(z)
# 
# 
# ## MOnte carlo Sim
# 
# set.seed(123)
# 
# B <- 100000
# 
# sim_counts <- replicate(B, sum(rbinom(length(p), size = 1, prob = p)))
# 
# # One-sided (more events than observed)
# mean(sim_counts >= O)
# 
# # Two-sided
# mean(abs(sim_counts - E) >= abs(O - E))
# 
# 
# # chi square option -------------------------------------------------------
# 
# observed <- c(10, 50, 40)
# expected.p <- c(0.1, 0.1, 0.8)
# 
# chisq.test(
#   x = observed,
#   p = expected.p
# )
# 
# observed <- c(10, 50, 40)*0.1
# expected.p <- c(0.1, 0.1, 0.8)
# 
# chisq.test(
#   x = observed,
#   p = expected.p
# )
# # p-values are reduced with reduced counts 





## option 2 ----------------------------------------------------------------
# splitted by gene, model and domain

exp_per_domain <- CDS_SNVs %>% 
  filter(str_detect(consequence, "missense_variant")) %>% 
  pivot_longer(cols = c(scaled_rate_bethune, scaled_rate_oroperv, erv_rel_rate),
               names_to = "model", 
               values_to = "rate") %>%
  group_by(gene_name, model, domain) %>% 
  reframe(sum_by_domain = sum(rate)) 

exp_all <- exp_per_domain %>% 
  group_by(gene_name, model) %>% 
  reframe(exp_all = sum(sum_by_domain)) 

exp_per_domain <- left_join(exp_per_domain, exp_all) %>% 
  mutate(exp_mut_by_domain = sum_by_domain/exp_all)

obs_per_domain <- de_novo_events %>% 
  select(gene_name, aa_change) %>% 
  mutate(protein_position = str_extract(aa_change, "[0-9]+") %>% 
           as.numeric(),
         domain = 
           if_else(protein_position %in% EF1, "EF1", 
                   if_else(protein_position %in% EF2, "EF2",
                           if_else(protein_position %in% EF3, "EF3",
                                   if_else(protein_position %in% EF4, "EF4", "Remaining residues")))),
         domain = factor(domain)) %>% 
  count(gene_name, domain, .drop = FALSE, name = "n_obs") %>% 
  left_join(., de_novo_per_gene)

obs_exp_per_strucure <- left_join(obs_per_domain, exp_per_domain)

# A
df <- obs_exp_per_strucure %>% 
  filter(model == "scaled_rate_bethune" & gene_name == "CALM1")
df

# Monte-carlo approach should be able to fix challenge of low counts in cells



test <- chisq.test(
  x = df$n_obs, 
  p = df$exp_mut_by_domain, # a vector of probabilities of the same length as x. 
  simulate.p.value = TRUE, # a logical indicating whether to compute p-values by Monte Carlo simulation.
  B = 10000 # N replicates affects lower limit for resulting p-value
)

test$residuals

test2 <- fisher.test(
  x = df$n_obs, 
  p = df$exp_mut_by_domain, # a vector of probabilities of the same length as x. 
)
test2$residuals





# TeaTasting <-
#   matrix(c(3, 1, 1, 3),
#          nrow = 2,
#          dimnames = list(Guess = c("Milk", "Tea"),
#                          Truth = c("Milk", "Tea")))
# fisher.test(TeaTasting, alternative = "greater")
# 
# 
# mat1 <- matrix(c(df$n_obs, df$exp_mut_by_domain), nrow = 5)
# # mat2 <- matrix(c(df$n_obs, df$exp_mut_by_domain), nrow = 2)
# fisher.test(mat1, alternative = "two.sided", simulate.p.value = TRUE, B = 2000)
# # fisher.test(mat2, alternative = "two.sided")
# chisq.test(mat1, simulate.p.value = TRUE)
# # chisq.test(mat2, simulate.p.value = TRUE)
# 
# test2 <- fisher.test(mat1, alternative = "two.sided")





library(broom)


results <- df %>%
  nest(data = -group) %>%
  mutate(
    test = map(data, ~ chisq.test(.x$obs, p = .x$exp)),
    statistic = map_dbl(test, ~ unname(.x$statistic)),
    p.value = map_dbl(test, "p.value"),
    residuals = map2(
      data,
      test,
      ~ mutate(.x, residual = .y$residuals)
    )
  ) %>%
  select(-test)

chi_nested <- obs_exp_per_strucure %>% 
  nest(data = -c(gene_name, model)) %>% 
  mutate(
    test = map(data, ~ chisq.test(
      .x$n_obs, 
      p = .x$exp_mut_by_domain, 
      simulate.p.value = TRUE,
      B = 100000)
    ),
    statistic = map_dbl(test, ~ unname(.x$statistic)),
    p.value = map_dbl(test, "p.value"),
    residuals = map2(
      data,
      test,
      ~ mutate(.x, residual = .y$residuals)
    )
  )
  
chi_nested %>% 
  unnest(residuals) %>% 
  select(gene_name, model, domain, n_obs, exp_mut_by_domain, residual) %>% 
  arrange(gene_name, domain, model) %>% print(n = Inf)  

chi_nested %>% 
  unnest(residuals) %>% 
  ggplot(aes(x = domain, y = residual, color = gene_name, shape = model)) + 
  geom_point(alpha = 0.75, size = 2, position = position_jitterdodge(dodge.width = 0.40)) + 
  scale_y_continuous(limits = c(-10,10)) + 
  scale_color_manual(values = selected_colors$gene_name) +
  labs(y = "Chi-squared residuals", 
       shape = "Model",
       color = "Gene name")

chi_nested %>% 
  unnest(residuals) %>% 
  ggplot(aes(x = domain, y = residual, color = model)) + 
  geom_point(alpha = 0.75, size = 2, position = position_j itterdodge(dodge.width = 0.40)) + 
  scale_y_continuous(limits = c(-10,10)) + 
  # scale_color_manual(values = selected_colors$gene_name) +
  facet_wrap(~gene_name, ncol = 3) + 
  labs(y = "Chi-squared residuals", 
       shape = "Model",
       color = "Gene name")

# questions
# 0 cell issues - fixed by monte carlo?









# 2026.09.17 --------------------------------------------------------------
# EF_mut_rates <- CDS_long |> 
#   filter(str_detect(domain, "EF")) |>
#   group_by(gene_name, domain, model) |> 
#   reframe(sum_mut_rate = sum(rate)) |> 
#   group_by(model, gene_name) |> 
#   # mutate(z_score = (sum_mut_rate-mean(sum_mut_rate))/sd(sum_mut_rate)) |> 
#   ungroup()

# option 1
# EF_mut_rates |> 
#   ggplot(aes(x = gene_name, y = sum_mut_rate, fill = domain, group = domain)) + 
#   geom_bar(stat = "identity", position="dodge") +
#   facet_wrap(~model + gene_name, scales = "free") + 
#   selected_theme +
#   theme(
#     # axis.text.x = element_text(face = "italic", angle = 0, hjust = 0.5),
#     axis.text.x = element_blank()
#   ) +
#   scale_y_continuous(labels = scales::label_scientific()) +
#   scale_fill_manual(values = selected_colors$domain) +
#   labs(y = "Mutation rate", 
#        x = "",
#        fill = "Domain")


# option 2
t1 <- EF_mut_rates |> 
  group_by(model, domain) |> 
  reframe(mean_sum = mean(sum_mut_rate)) |> 
  group_by(model) |> 
  mutate(rank_mean = rank(-mean_sum),
         domain_numeric = str_extract(domain, "[0-9]") |> 
           as.numeric()) |> 
  ungroup()

# t1 <- EF_mut_rates |> 
#   group_by(model, domain) |> 
#   reframe(mean_sum = mean(sum_mut_rate)) |> 
#   # group_by(model) |> 
#   mutate(
#     x = as.numeric(model) +
#       (as.numeric(domain) - 2.5) * 0.8 / 4
#     # rank_mean = rank(-mean_sum),
#     #      domain_numeric = str_extract(domain, "[0-9]") |> 
#     #        as.numeric()
#     ) |> 
#   ungroup()

# means <- EF_mut_rates %>%
#   group_by(model, domain) %>%
#   summarise(mean_sum = mean(sum_mut_rate, na.rm = TRUE), .groups = "drop") %>%
#   mutate(
#     
#   )

EF_mut_rates |> 
  ggplot(aes(x = domain, y = sum_mut_rate, color = gene_name, group = gene_name)) + 
  geom_point(position = position_dodge(width = 0.2),
             size = 2) + 
  
  facet_grid(rows = vars(model), 
             scales = "free_y") + 
  selected_theme +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.text = element_text(size = 12, face = "italic")
  ) +
  scale_y_continuous(labels = scales::label_scientific()) +
  scale_color_manual(values = selected_colors$gene_name) +
  labs(y = "Sum of mutation rates", 
       x = "",
       color = "Gene")
  

# Calculate FC between






# High variability in Calm3
# Higher mean? check? in CALM3. Add discussion but include EP pbs. 
# EF

## Too confusing?

# EF_mut_rates |> 
#   group_by(model, gene_name) |> 
#   reframe(mean_sum = mean(sum_mut_rate)) |> 
#   group_by(model) |> 
#   mutate(rank_mean = rank(-mean_sum))

# EF_mut_rates |> 
#   ggplot(aes(x = domain, y = z_score, color = model)) + 
#   geom_point(position = position_dodge(width = 0.2),
#              size = 2) +
#   facet_wrap(~gene_name, scales = "free", ncol = 1) +
#   selected_theme +
#   theme(
#     axis.text.x = element_text(face = "italic", angle = 0, hjust = 0.5),
#     # axis.text.x = element_blank()
#   ) +
#   scale_y_continuous(limits = c(-2.2, 2.2)) +
#   scale_color_manual(values = model_colors$model) +
#   labs(y = "Z-scores of mutational burden", 
#        x = "Domain",
#        color = "Model")


## summaries ---------------------------------------------------------------






# fixme: cor between burden and rates

## cor mut rates and de novo - USEFULL ?----------------------------------------------





# fixme: both rmds needs to be loaded 


# cons_scores <- readxl::read_xlsx(
#   here(projects_path, "ukbb","data", "conservation_scores", "pnas.1600385113.sd02_modified.xlsx"))
# 
# cons_scores_tidy <- cons_scores %>% 
#   pivot_longer(-"residue", names_to = "position", values_to = "frequency") %>% 
#   mutate(pos = as.numeric(position)+1) %>% 
#   arrange(pos) %>% 
#   select(-position)
# 
# EF1 <- c(21:32)
# EF2 <- c(57:68)
# EF3 <- c(94:105)
# EF4 <- c(130:141)
# EF_vec <- c(EF1, EF2, EF3, EF4)
# 
# cons_scores_tidy <- cons_scores_tidy %>% 
#   mutate(domain = 
#            if_else(pos %in% EF1, "EF1", 
#                    if_else(pos %in% EF2, "EF2",
#                            if_else(pos %in% EF3, "EF3",
#                                    if_else(pos %in% EF4, "EF4", "Remaining residues")))))

# -----------

# EF_mut_rates <- left_join(
#   EF_mut_rates,
#   de_novo_event_per_domain |> 
#     count(domain, gene_name, .drop = FALSE)
# ) 
# 
# EF_mut_rates |> 
#   count(domain)
# 
# # option 1: raw
# EF_mut_rates |> 
#   ggplot(aes(x = n, y = sum_mut_rate, color = domain)) + 
#   geom_point() +
#   scale_y_continuous(transform = "log10") +
#   facet_wrap(~model, scales = "free_y", ncol = 1) 
#   
# 
# 
# EF_mut_rates |> 
#   filter(model == "Carlson model") |> 
#   reframe(cor_sum_mut = cor.test(.$n, .$sum_mut_rate))
# # usefull??
# 
# ##
# # df <- data.frame(gene_a = c("CALM1", "CALM1", "CALM2"),
# #                  gene_b = c("CALM2", "CALM3", "CALM3"))
# # 
# # return_cor_p <- function(gene_a, gene_b) {
# #   cor.test(te_wide[[gene_a]], te_wide[[gene_b]], method = cor_method)$p.value
# # }
# ##




# 2026.09.22 --------------------------------------------------------------

## Option 1 ----------------------------------------------------------------
plot_rate <- function(selected_model, selected_aa_change) {
  CDS_SNVs |> 
    filter(aa_change == selected_aa_change) |> 
    select(gene_name, erv_rel_rate, scaled_rate_bethune, scaled_rate_oroperv) |> 
    pivot_longer(cols = -gene_name, names_to = "model") |> 
    filter(model == selected_model) |> 
    mutate(model = str_replace_all(model, c("erv_rel_rate" = "Carlson",
                                            "scaled_rate_bethune" = "Bethune",
                                            "scaled_rate_oroperv" = "Oroperv")),
           model = factor(model, levels = c("Carlson", "Bethune", "Oroperv"))) |> 
    ggplot(aes(x = gene_name, y = model)) +
    geom_tile(
      aes(fill = value),
      colour = "white",
      linewidth = 0
    ) +
    geom_text(
      aes(label = scales::label_scientific(
        digits = 2, accuracy = 0.1)(value)),
      size = 5, color = "black"
    ) + 
    theme_minimal() +
    theme(
      axis.text.y = element_text(size = 14),
      axis.text.x = element_text(size = 14, face = "italic"),
      axis.title.y = element_text(size = 16),
      axis.title.x = element_text(size = 16)) +
    
    labs(x = "", y = "Model")
}

p1 <- plot_rate("erv_rel_rate", "N98S") + 
  scale_fill_gradient(low = "#DEEBF7", high = "#2171B5", labels = scales::label_scientific())
p2 <- plot_rate("scaled_rate_bethune", "N98S") + 
  scale_fill_gradient(low = "#EFEDF5", high = "#6A51A3", labels = scales::label_scientific())
p3 <- plot_rate("scaled_rate_oroperv", "N98S") + 
  scale_fill_gradient(low = "#FEE0D2", high = "#CB181D", labels = scales::label_scientific())



plot_rate_EF <- function(selected_model, selected_gene) {
  EF_mut_rates |> 
    filter(gene_name == selected_gene) |> 
    ggplot(aes(x = domain, y = model)) +
    geom_tile(
      aes(fill = sum_mut_rate),
      colour = "white",
      linewidth = 0
    ) +
    # geom_text(
    #   aes(label = scales::label_scientific(
    #     digits = 2, accuracy = 0.1)(value)),
    #   size = 5, color = "black"
    # ) + 
    theme_minimal() +
    theme(
      axis.text.y = element_text(size = 14),
      axis.text.x = element_text(size = 14, face = "italic"),
      axis.title.y = element_text(size = 16),
      axis.title.x = element_text(size = 16)) +
    
    labs(x = "", y = "Model")
}

plot_rate_EF("Carlson model", "CALM1")
#fixme: adopt approach from all variants




# 2026.10.08 --------------------------------------------------------------
EF_mut_rates |> 
  ggplot(aes(x = domain, y = sum_mut_rate, color = gene_name)) + 
  geom_point(position = position_dodge(width = 0.4),
             size = 3, 
             alpha = 0.75) +
  facet_grid(rows = vars(model),
             cols = vars(gene_name),
             scales = "free_y") + 
  ggh4x::facetted_pos_scales(
    y = list(
      model == "Carlson model" ~ scale_y_continuous(
        limits = c(1*10^-1, 1*10^-0),
        breaks = c(2*10^-1, 5*10^-1, 8*10^-1), 
        labels = scales::label_scientific()),
      model == "Bethune model" ~ scale_y_continuous(
        limits = c(1*10^-7, 1*10^-6),
        breaks = c(2*10^-7, 5*10^-7, 8*10^-7),
        labels = scales::label_scientific()),
      model == "Oroperv model" ~ scale_y_continuous(
        limits = c(1*10^-7, 1*10^-6),
        breaks = c(2*10^-7, 5*10^-7, 8*10^-7),
        labels = scales::label_scientific())
      )
    ) + 
  selected_theme +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.text = element_text(size = 12, face = "italic"),
    strip.text.x = element_text(size = 12, face = "italic")
  ) +
  scale_y_continuous(labels = scales::label_scientific()) +
  scale_color_manual(values = selected_colors$gene_name) + 
  labs(y = "Cumulative mutation rates",
       x = "",
       color = "Gene")




N98S_rates <- de_novo_mut_rates %>% 
  filter(aa_change == "N98S") %>% 
  pivot_longer(cols = erv_rel_rate:scaled_rate_oroperv,
               names_to = "model", values_to = "rate") %>%
  group_by(model) %>%
  reframe(max_rate = max(rate),
          median_rate = median(rate),
          min_rate = min(rate))

remain_mut_rates <- de_novo_mut_rates %>% 
  filter(aa_change != "N98S") %>% 
  pivot_longer(cols = erv_rel_rate:scaled_rate_oroperv,
               names_to = "model", values_to = "rate") %>%
  group_by(model, aa_change, gene_name) %>%
  reframe(n = n(),
          sum_rate = sum(rate))

# remain_mut_rates |> 
#   filter(n >= 2) |> 
#   distinct(gene_name, aa_change, n) |> 
#   arrange(desc(n))

remain_sum_mut_rates <- remain_mut_rates %>%
  group_by(model) %>%
  reframe(max_rate = max(sum_rate),
          median_rate = median(sum_rate),
          min_rate = min(sum_rate))


combined_rates <- full_join(
  N98S_rates, 
  remain_sum_mut_rates, 
  by = "model", 
  suffix = c("_N98S", "_remain_sum")
)

combined_rates %>% 
  mutate(
    fc_of_min = min_rate_N98S/min_rate_remain_sum,
    fc_of_median = median_rate_N98S/median_rate_remain_sum,
    fc_of_max = max_rate_N98S/max_rate_remain_sum 
) %>% 
  select(model, contains("fc")) %>% 
  s_table()


# fixme. Represents sum of observed... Should it represent sum of possible mutations?





# 2026.10.13 --------------------------------------------------------------

# fixme: are primary identical to human at all positions?

# n54 vs n98
cons_scores_tidy |> 
  filter(pos %in% c(54, 98)) |> 
  group_by(pos) |> 
  slice_max(frequency, n = 5 )
# N98S seems to be more tolerable than the unidentified N54S




# 2026.11.26 --------------------------------------------------------------
test_df <- data.frame(rate = c(0.1, 0.2, 0.3, 0.1, 0.2, 0.3),
                      model = rep(c("a", "b", "c"), 2))
# expected products: 0.01, 0.04, 0.09
test_df |> 
  group_by(model) |> 
  reframe(sum_mut_rate = sum(rate),
          prod_mut_rate = prod(rate))

# EF_mut_rates <- CDS_long |>
#   filter(str_detect(domain, "EF")) |>
#   group_by(gene_name, domain, model) |>
#   reframe(sum_mut_rate = sum(rate)) |>
#   group_by(model, gene_name) |>
#   ungroup()

EF_mut_rates <- CDS_long |>
  filter(str_detect(domain, "EF")) |>
  select(gene_name, chr, pos, mutation_type, domain, model, rate) |> 
  mutate(one_minus_rate = 1-rate) |> 
  group_by(gene_name, domain, model) |>
  reframe(sum_mut_rate = sum(rate),
          prod_mut_rate = prod(one_minus_rate)) |>
  group_by(model, gene_name) |>
  ungroup() |> 
  mutate(one_minus_prod_mut_rate = 1 - prod_mut_rate)

EF_mut_rates |> 
  ggplot(aes(x = sum_mut_rate, y = one_minus_prod_mut_rate, color = model)) + 
  geom_point() + 
  facet_wrap(~model, ncol = 3, scales = "free")



## vizzz -------------------------------------------------------------------
EF_mut_rates |> 
  ggplot(aes(x = domain, y = sum_mut_rate, color = gene_name)) + 
  geom_point(position = position_dodge(width = 0.4),
             size = 3, 
             alpha = 0.75) +
  facet_grid(rows = vars(model),
             cols = vars(gene_name),
             scales = "free_y") + 
  ggh4x::facetted_pos_scales(
    y = list(
      model == "Carlson model" ~ scale_y_continuous(
        limits = c(1*10^-1, 1*10^-0),
        breaks = c(2*10^-1, 5*10^-1, 8*10^-1), 
        labels = scales::label_scientific()),
      model == "Bethune model" ~ scale_y_continuous(
        limits = c(1*10^-7, 1*10^-6),
        breaks = c(2*10^-7, 5*10^-7, 8*10^-7),
        labels = scales::label_scientific()),
      model == "Oroperv model" ~ scale_y_continuous(
        limits = c(1*10^-7, 1*10^-6),
        breaks = c(2*10^-7, 5*10^-7, 8*10^-7),
        labels = scales::label_scientific())
    )
  ) + 
  selected_theme +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.text = element_text(size = 12, face = "italic"),
    strip.text.x = element_text(size = 12, face = "italic")
  ) +
  scale_y_continuous(labels = scales::label_scientific()) +
  scale_color_manual(values = selected_colors$gene_name) + 
  labs(y = "Sum of mutation rates",
       x = "",
       color = "Gene")


