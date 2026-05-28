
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

most_freq_per_pos <- most_freq_per_pos %>% 
  left_join(.,
            icalmv2_updated %>% 
              select(affected_aa, pos) %>% 
              distinct() %>% 
              mutate(obs_status = "icalm"),
            by = c("pos", "residue" = "affected_aa")) 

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
  geom_boxplot() + 
  geom_point(alpha = 0.5, position = position_jitterdodge(dodge.width = 0.80)) +
  scale_y_continuous(limits = c(0,1))

most_freq_per_pos_EF <- most_freq_per_pos %>% 
  na.omit()

kruskal.test(frequency ~ structure, data = most_freq_per_pos)

most_freq_per_pos %>% 
  ggplot(aes(x = structure, y = frequency)) + 
  geom_boxplot() + 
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


# cpg methylation slidinwindows
sliding_windows_thirteen_mer <- sliding_windows_thirteen_mer %>% 
  mutate(cpg_status = if_else(str_sub(thirteen_mer, start = 7, end = 8) == "CG", "yes", "no"))

# sliding_windows_thirteen_mer %>% 
#   filter(anno == "CDS") %>% 
#   count(gene_name, cpg_status)

# expected of cytosines affected by CpG methylation. Two affected cytosines per dinucleotide
bethune_sliding_window %>% 
  mutate(cpg_status = if_else(str_sub(pattern, start = 5, end = 6) == "CG", "yes", "no")) %>% 
  filter(anno == "CDS") %>% 
  distinct(gene_name, pos, cpg_status) %>% 
  count(gene_name, cpg_status)

bethune_sliding_window %>%
  mutate(cpg_status = if_else(str_sub(pattern, start = 5, end = 6) == "CG", "yes", "no")) %>%
  filter(anno == "CDS") %>%
  filter(cpg_status == "yes") %>%
  distinct(gene_name, pos, pattern, thirteen_mer, central_three_mer) %>%
  group_by(gene_name) %>%
  dplyr::slice(1:4)


bethune_sliding_window %>%
  mutate(cpg_status = if_else(str_sub(pattern, start = 5, end = 6) == "CG", "yes", "no")) %>%
  # filter(anno == "CDS") %>%
  filter(cpg_status == "yes") %>%
  distinct(gene_name, pos, thirteen_mer, central_three_mer) %>%
  count(gene_name, central_three_mer)



bethune_sliding_window %>%
  mutate(cpg_status = if_else(str_sub(pattern, start = 5, end = 6) == "CG", "yes", "no")) %>%
  distinct(gene_name, pos, thirteen_mer, central_three_mer, cpg_status) %>%
  filter(cpg_status == "yes") %>%
  count(gene_name, central_three_mer)
# %>% 
#   count(central_three_mer)

sliding_windows_thirteen_mer <- sliding_windows_thirteen_mer %>% 
  mutate(
    cpg_status = case_when(str_sub(thirteen_mer, start = 7, end = 8) == "CG", "yes",
                         if_else(str_sub(thirteen_mer, start = 7, end = 8) == "CG", "yes", "no"))
