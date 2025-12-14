# The goal of this script is to curate defense islands in the ecoli dataset

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/variables.R")
source("/Users/paolil/Pasteur/Projects/RNA-seq/scripts/ecoli/resources/functions.R")

ecoli_mge_annotations = googlesheets4::read_sheet(ss = "1GcYLZgxK6yh4ogQWaq1KlHZ4RKP5-CURbXft8M1M4VQ", sheet = "Contig overview") %>% dplyr::rename(reference = strain, Chr = contig)

ecoli_defenses = get_ecoli_defense()
ecoli_annotations = get_bakta_annotations_from_gff()

# Position defense systems -----

defenses_position = ecoli_defenses %>%
  left_join(ecoli_annotations) %>%
  group_by(reference, Chr, defense_system) %>%
  summarize(Start = min(c(Start, End)),
            End = max(c(Start, End)),
            Position = round(mean(c(Start, End))/10**3)) %>%
  ungroup() %>%
  arrange(reference, Chr, Start) %>%
  left_join(ecoli_mge_annotations) %>%
  mutate(length = round(length / 10**3)) %>%
  group_by(reference, Chr) %>%
  mutate(dist_behind = Position - lag(Position),
         dist_ahead = lead(Position) - Position) %>%
  mutate(dist_behind = ifelse(is.na(dist_behind), Position + length - max(Position), dist_behind),
         dist_ahead = ifelse(is.na(dist_ahead), length - Position + min(Position), dist_ahead)) %>%
  ungroup()

defenses_position %>%
  mutate(dist_ahead = ifelse(dist_ahead > 100, 100, dist_ahead)) %>%
  mutate(binned_dist = floor(dist_ahead/5)*5) %>%
  ggplot() +
  geom_bar(aes(x = binned_dist), position = ggpp::position_stacknudge(x = 2.5)) +
  scale_x_continuous(breaks = seq(0, 100, 10)) +
  xlab("Distance to next defense system") +
  ylab("Number of defense systems") +
  theme_minimal()

candidate_islands = defenses_position %>%
  mutate(island_flag = dist_ahead < 30 | dist_behind < 30,
         island_break = island_flag & dist_ahead > 30, 
         stretch_id = cumsum(island_flag != lag(island_flag, default = dplyr::first(island_flag))) + cumsum(island_flag & lag(island_break))) %>%
  group_by(reference, Chr) %>%
  mutate(island_id = ifelse(island_flag, stretch_id, NA),
         island_id = match(island_id, unique(island_id[!is.na(island_id)]))) %>%
  ungroup() %>%
  mutate(island_name = ifelse(island_flag, paste0(reference, '-', Chr, '-cantidate_island_', island_id), NA))

candidate_islands_annotations = candidate_islands %>%
  group_by(reference, Chr, length, genomad, island_name) %>%
  summarize(island_start = min(Start),
            island_end = max(End)) %>%
  ungroup() %>%
  left_join(ecoli_annotations) %>%
  filter(!is.na(island_name),
         Start > (island_start - 10**4),
         End < (island_end + 10**4)) %>%
  left_join(ecoli_defenses) %>%
  mutate(gene_type = case_when(
    Start < island_start ~ "leading",
    End > island_end ~ "trailing",
    Start > island_start & End < island_end & is.na(defense_system) ~ "embedded",
    .default = "defense"
  ))

candidate_islands_annotations %>% googlesheets4::write_sheet(ss = "1I9_On3kbqvMyo2RMmi2Gg1i2X5_xqIA4t9g96xmRmyg", sheet = "E. coli raw")
