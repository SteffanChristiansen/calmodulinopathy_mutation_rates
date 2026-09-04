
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








# 2026.09.04 --------------------------------------------------------------
CDS_long |> 
  filter(str_detect(domain, "EF")) |>
  group_by(gene_name, domain, model) |> 
  reframe(sum_mut_rate = sum(rate))

# 
# pairwise <- df %>%
#   group_by(gene, model) %>%
#   {
#     expand_grid(
#       region_1 = unique(.$region),
#       region_2 = unique(.$region)
#     ) %>%
#       left_join(select(., region, value_1 = value),
#                 by = c("region_1" = "region")) %>%
#       left_join(select(., region, value_2 = value),
#                 by = c("region_2" = "region"))
#   } %>%
#   filter(region_1 < region_2) %>%
#   mutate(
#     relative_difference = (value_1 - value_2) / value_2 * 100
#   )

# Fixme
# Table with de novo per EF
# Heatmap


t1 <- CDS_SNVs %>%
  filter(aa_change == "N98S") %>% 
  arrange(gene_name) %>% 
  select(gene_name, thirteen_mer, erv_rel_rate, scaled_rate_bethune, scaled_rate_oroperv)

# colnames(t1) <- c("Gene", "Sequence", "Carlson model", "Bethune model", "Oroperv model" )


selected_aa_change = "N98S"
selected_model = "erv_rel_rate"

plot_rate <- function(selected_model, selected_aa_change) {
  CDS_SNVs |> 
    filter(aa_change == selected_aa_change) |> 
    select(gene_name, erv_rel_rate, scaled_rate_bethune, scaled_rate_oroperv) |> 
    pivot_longer(cols = -gene_name, names_to = "model") |> 
    mutate(gene_name = factor(gene_name, levels = rev(cam_genes))) |> 
    filter(model == selected_model) |> 
    mutate(model = str_replace_all(model, c("erv_rel_rate" = "Carlson model",
                                            "scaled_rate_bethune" = "Bethune model",
                                            "scaled_rate_oroperv" = "Oroperv model")),
           model = factor(model, levels = c("Carlson model", "Bethune model", "Oroperv model"))) |> 
    ggplot(aes(x = model, y = gene_name)) +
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
    theme(axis.text.x = element_text(size = 14),
          axis.text.y = element_text(size = 14, face = "italic"),
          axis.title.x = element_text(size = 16),
          axis.title.y = element_text(size = 16)) +
    theme(legend.position = "bottom") +
    labs(x = "", y = "")
}

p1 <- plot_rate("erv_rel_rate", "N98S") + scale_fill_gradient(low = "#DEEBF7", high = "#2171B5")
p2 <- plot_rate("scaled_rate_bethune", "N98S") + scale_fill_gradient(low = "#EFEDF5", high = "#6A51A3")
p3 <- plot_rate("scaled_rate_oroperv", "N98S") + scale_fill_gradient(low = "#FEE0D2", high = "#A50F15")
p1 + p2 + p3 + plot_layout(ncol = 3, axes = "collect") 
# p1 + p2 + p3 + plot_layout(ncol = 3, axes = "collect", guides = "collect") 
# & 
#   theme(legend.position = "none")


# 
# RColorBrewer::brewer.pal(n = 10, "Blues")
# RColorBrewer::brewer.pal(n = 10, "Reds")
# RColorBrewer::brewer.pal(n = 10, "Yellows")


# +
#   facet_wrap(~ model, nrow = 1) +
#   scale_fill_gradient(
#     low = "white",
#     high = "steelblue",
#     name = "Relative value"
#   ) +
#   coord_fixed() +
#   theme_minimal(base_size = 12) +
#   theme(
#     panel.grid = element_blank(),
#     strip.text = element_text(face = "bold"),
#     axis.title = element_blank()
#   )




