# The goal of this script is to show which physiological axis carries the defense system signal (competing proxies; the
# figure opening the H-NS vignette; 0-prep-proxies.R), Picard-T runs, raw CLR:
#   a: the proxies are correlated with each other (median r across strains, each pair once)
#   b: per proxy, the variance of each defense system it explains alone (r2, left) and once the other proxies are known
#      (unique R2, right); points: defense systems; grey: non-defense genes; labels: median r of the systems (alone),
#      median percentile of the systems among the genes of their strain and BH-adjusted p (Wilcoxon signed-rank against 50)
#   c: number of defense systems for which the proxy has the largest unique R2
#
# Output: 06-at-rich-silencing/hns-knockouts/panels-proxies.rds (00-utilities/figure-panels.R draws the supplementary panel)

remove(list = ls())

# Libraries -----

library(tidyverse)
library(patchwork)

# Functions & variables -----

source(here::here("00-utilities/utilities.R"))   # shared paths, dictionaries and functions

proxies_file = paste0(tables_dir, "suppl-11-proxies.xlsx")   # 0-prep-proxies.R

# Load input data -----

proxy_systems = read_result_table(proxies_file, "proxy_systems")
proxy_background = read_result_table(proxies_file, "proxy_background")
proxy_correlations = read_result_table(proxies_file, "proxy_correlations")
proxy_summary = read_result_table(proxies_file, "proxy_summary")
proxy_levels = proxy_summary$proxy   # in the order of 0-prep-proxies.R
print(proxy_summary, width = 250)

# Generate the plots -----

text_theme = theme_minimal() +
  theme(text = element_text(size = 6), plot.title = element_text(size = 6, face = "bold"), panel.grid.minor = element_blank(),
        legend.key.size = unit(3, "mm"))

p_a = proxy_correlations %>%
  group_by(proxy_1, proxy_2) %>% summarize(r = median(r), .groups = "drop") %>%
  filter(match(proxy_2, proxy_levels) > match(proxy_1, proxy_levels)) %>%   # lower triangle, without the diagonal
  mutate(proxy_1 = factor(proxy_1, levels = proxy_levels), proxy_2 = factor(proxy_2, levels = rev(proxy_levels)),
         label = str_replace(sprintf("%.2f", r), "^(-?)0\\.", "\\1.")) %>%   # -0.57 as -.57
  ggplot(aes(x = proxy_1, y = proxy_2, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = label), size = 4 / .pt) +
  coord_fixed() +
  scale_fill_gradient2(low = "#2166AC", high = "#B2182B", limits = c(-1, 1), name = "median r") +
  ggtitle("a. Proxies across runs (median r, strains)") + xlab(NULL) + ylab(NULL) +
  text_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major = element_blank())

long = function(x) x %>% select(proxy, r2, unique_r2) %>%
  pivot_longer(c(r2, unique_r2), names_to = "measure", values_to = "value") %>%
  mutate(measure = recode(measure, r2 = "alone (r2)", unique_r2 = "given the other proxies (unique R2)"),
         proxy = factor(proxy, levels = rev(proxy_levels)))
labels = proxy_summary %>%
  transmute(proxy, `alone (r2)` = sprintf("median r %.2f; percentile %.0f (p %s)", median_r, median_r2_percentile, format.pval(p_r2_adjusted, digits = 1)),
            `given the other proxies (unique R2)` = sprintf("percentile %.0f (p %s)", median_unique_r2_percentile, format.pval(p_unique_r2_adjusted, digits = 1))) %>%
  pivot_longer(-proxy, names_to = "measure", values_to = "label") %>% mutate(proxy = factor(proxy, levels = rev(proxy_levels)))
p_b = ggplot(mapping = aes(x = value, y = proxy)) +
  geom_violin(fill = "grey90", colour = NA, scale = "width", width = 0.7, data = long(proxy_background)) +
  geom_jitter(height = 0.15, width = 0, size = 0.4, alpha = 0.6, colour = "#0F3C5F", data = long(proxy_systems)) +
  geom_text(aes(x = Inf, y = proxy, label = label), hjust = 1, vjust = -0.9, size = 4 / .pt, colour = "grey30", inherit.aes = FALSE, data = labels) +
  facet_wrap(~ measure, scales = "free_x") +
  ggtitle("b. Variance explained (points: defense systems; grey: genes)") + xlab("R2") + ylab(NULL) +
  text_theme

p_c = proxy_summary %>%
  mutate(proxy = factor(proxy, levels = rev(proxy_levels))) %>%
  ggplot(aes(x = n_systems_top, y = proxy)) +
  geom_col(fill = "#0F3C5F", width = 0.7) +
  ggtitle("c. Top proxy") + xlab("Defense systems") + ylab(NULL) +
  text_theme + theme(axis.text.y = element_blank())

panel_proxies = (p_a | p_b | p_c) + plot_layout(widths = c(1, 2.6, 0.5))
panel_proxies

# Save the panel for 00-utilities/figure-panels.R (Suppl. Figure 11) -----

saveRDS(list(proxies = panel_proxies), paste0(panels_dir, "panels-proxies.rds"))
