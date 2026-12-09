# Genome annotations (Bakta CDS, geNomad elements) and the candidate local regulators of Figure 4c and the iModulons
# supplement: windows, rules, pair correlations and the margins scatter. Sourced by utilities.R.

# Genomes -----

read_bakta_cds = function(gff_path){
  # CDS of a Bakta GFF3 (Chr, Start, End, Strand, Geneid, gene_name, product), in contig order
  read_bakta_features(gff_path) %>% filter(feature == "CDS") %>% select(-feature)
}

read_genomad = function(summary_dir, prefix){
  # geNomad provirus and plasmid genes (contig, element, stop coordinate, strand, annotations); provirus coordinates from
  # the provirus name (contig|provirus_start_end); gene coordinates taken as relative to the provirus when they fall
  # before its start. Read by 05-marker-vignettes/mge (elements and their marker genes) and 04-imodulons (Figure 1F: the defense
  # systems carried by a prophage)
  empty = tibble(gene = character(), start = character(), end = character(), strand = character(), annotation_conjscan = character(), annotation_description = character())
  read_genes = function(f) if (file.exists(f)) read_tsv(f, col_types = cols(.default = "c"), quote = "") else empty   # no plasmid (or provirus) found
  virus = read_genes(file.path(summary_dir, paste0(prefix, "_virus_genes.tsv"))) %>% filter(str_detect(gene, "\\|provirus_"))
  plasmid = read_genes(file.path(summary_dir, paste0(prefix, "_plasmid_genes.tsv")))
  bind_rows(virus %>% mutate(element_class = "prophage"), plasmid %>% mutate(element_class = "plasmid")) %>%
    mutate(element = str_remove(gene, "_[0-9]+$"),
           contig = str_remove(element, "\\|provirus_.*"),
           element_start = ifelse(element_class == "prophage", as.numeric(str_match(element, "provirus_([0-9]+)_[0-9]+$")[, 2]), NA),
           element_end = ifelse(element_class == "prophage", as.numeric(str_match(element, "provirus_[0-9]+_([0-9]+)$")[, 2]), NA),
           offset = ifelse(element_class == "prophage" & as.numeric(end) < element_start, element_start - 1, 0),
           strand = c("1" = "+", "-1" = "-")[as.character(as.integer(strand))],
           stop = ifelse(strand == "+", as.numeric(end), as.numeric(start)) + offset) %>%
    select(element_class, element, contig, element_start, element_end, strand, stop, annotation_conjscan, annotation_description)
}

read_bakta_features = function(gff_path){
  # Features of a Bakta GFF3 with a locus tag (Chr, feature: CDS, rRNA, tRNA, tmRNA, ncRNA, ...; Start, End, Strand,
  # Geneid, gene_name, product), without the "gene" lines that duplicate them, in contig order
  lines = readLines(gff_path, warn = FALSE)
  fasta = which(str_starts(lines, "##FASTA"))
  if (length(fasta) > 0) lines = lines[seq_len(fasta[1] - 1)]
  tibble(line = lines) %>%
    filter(!str_starts(line, "#"), str_count(line, "\t") == 8) %>%
    separate(line, into = c("Chr", "source", "feature", "Start", "End", "score", "Strand", "frame", "attributes"), sep = "\t") %>%
    filter(feature != "gene", str_detect(attributes, "locus_tag=")) %>%
    transmute(Chr, feature, Start = as.integer(Start), End = as.integer(End), Strand,
              Geneid = str_match(attributes, "locus_tag=([^;]+)")[, 2],
              gene_name = na_if(replace_na(str_match(attributes, "(?:^|;)gene=([^;]+)")[, 2], ""), ""),
              product = str_replace_all(replace_na(str_match(attributes, "product=([^;]+)")[, 2], ""), c("%2C" = ",", "%3B" = ";"))) %>%
    arrange(Chr, Start)
}

# Candidate local regulators (Figure 4c, iModulons) -----

# The same rules for Picard-T (07-local-regulation/0-prep-islands.R) and the iModulons species (04-imodulons/0-prep-imodulons.R):
# (1) a CDS within regulator_window_bp of an island core or a lone system (of each part: a system with a gene more than
# two windows from the others gets a window around each part, not the span between them); (2) a product naming a transcription factor family
# or domain; (3) dropped if a gene of its dedicated operon lies in the same window (a gene name xxxR, not a y-gene, with
# another gene of the same prefix that is not itself a TF, e.g. lrpA and lrpB, nor a paralogue of the same name); plus the genes noted regulator_indirect_notes
# in the islands Sheet (regulators without a DNA-binding domain), reported as indirect.
regulator_window_bp = 10000          # flanking genes and candidate regulators: within 10 kb of an island core or a lone system
regulator_tf_pattern = paste("transcriptional (regulator|repressor|activator)|transcription factor|helix-turn-helix",
                             "ribbon-helix-helix|AlpA|repressor",
                             "phage( [A-Za-z0-9-]+)? regulatory protein", sep = "|")   # case-insensitive; one word may
                             # sit between the two halves of the last one ("Prophage CP4-57 regulatory protein")
regulator_tf_names = "\\bcI\\b|\\bCro\\b|\\bHTH\\b|\\bWYL\\b"   # the same, case-sensitive: phage repressors, the HTH
# domain (not "naphthoate"), and the WYL domain of BrxR (BREX) and CapW (CBASS), repressors of the system they adjoin
regulator_dedicated_name = "^[a-xz][a-z]{2}[A-Z]"   # gene names of a dedicated operon's regulator (xxxR), not y-genes
regulator_indirect_notes = c("indirect_regulator", "response_receiver")   # islands Sheet notes: no DNA-binding domain
regulator_n_random_sets = 200        # random gene sets of the system's size per regulator and system

# Known regulators of the iModulonDB TRNs (04-imodulons): the TRN of a compendium is a curated regulon table, dominated
# by the global transcription factors of that species (CRP, Fur, ArcA, H-NS, LexA...), so a system with a known
# regulator is not a locally regulated system. A TRN row gives the regulators of one gene as a combination
# ("RpoD;Crp;LeuO;SlyA;H-NS;StpA"); 04-imodulons splits them, so that a regulon is every gene its regulator appears in
# and not every gene with exactly that combination, and a system has one row per individual regulator of its genes.
# Each known regulator x system pair is then classified by the size of the regulon, by how much of it lies at the
# system's locus, and by where the regulator itself is encoded:
#   local    : the entry is the system's own locus (it names no gene of the annotation and its genes form a single block
#              of at most element_span_bp holding the system: a prophage region used as a regulator in some TRNs), or
#              the regulator is encoded within
#              regulator_window_bp of the system (as the candidate regulators), or its regulon is concentrated there
#   global   : not the locus itself, and a regulon of global_regulon_genes target genes or more, spread over the genome
#              (less than local_component_share of it within regulator_window_bp of the system)
#   specific : neither: a smaller regulon, elsewhere
# Size alone would make a global regulator of anything large, including the prophage regions that some TRNs use as
# regulators, whose genes all sit at one locus; proximity alone would make a global regulator local whenever its gene
# happens to be a neighbour of the system (Nac beside an RM system in E. coli).
# The iModulons of a system follow the same rule, without the position of a regulator (a component has none): a narrow
# component, or one that is the system's own locus (a prophage or defense iModulon), is local evidence, and a large
# component spread over the genome is global.
# A system is locally regulated when it has a local known regulator, a candidate regulator or a local iModulon; globally
# regulated when it is in a global iModulon or has a global known regulator.
global_regulon_genes = 50            # genes of a global regulon or iModulon (the LexA regulon of E. coli has about 50)
local_component_share = 0.5          # share of a regulon or component at the system's locus for it to be local, not global
element_span_bp = 250000             # a "regulon" that fits in one block of this size and holds most of its genes
element_gene_share = 0.8             # (element_gene_share) is an element, a prophage region and not a regulator: wide
                                     # enough for a large island, and a real regulon picks scattered targets over the
                                     # megabases of the genome rather than a run of neighbours

# The evidence of a system summarized: is_local, is_global, its category, and the stratum it is drawn under on each axis
# of the Sankey, by decreasing strength of the evidence (a known regulator, a named mechanism, before an iModulon,
# measured co-expression, before a candidate, the annotation rules). 0-prep-imodulons.R derives them when it writes the
# regulation table and figure-imodulons-global-local.R derives them again from the table it reads, curated or not, so
# that the two can never disagree and a curated table only has to be right about its six evidence columns.
regulation_strata = function(x){
  x %>% mutate(is_local = known_local | im_local | candidate, is_global = known_global | im_global,
               category = case_when(is_global & is_local ~ "Global and local regulation", is_global ~ "Global regulation only",
                                    is_local ~ "Local regulation only", known_specific | im_specific ~ "Specific regulation only",
                                    .default = "None"),
               local_stratum = case_when(known_local ~ "Known TF, local", im_local ~ "Local iModulon",
                                         candidate ~ "Candidate TF", .default = "No local regulator"),
               global_stratum = case_when(known_global ~ "Known TF, global", im_global ~ "Global iModulon",
                                          .default = "No global regulation"))
}

regulator_windows = function(gene_pos, core, defense){
  # Windows of regulator_window_bp around each island core and each lone system (a system outside the cores), and their
  # genes. gene_pos: reference, Chr, Geneid, Start, End, gene_name, product (every gene of the genomes); core: reference,
  # Geneid, island, defense_system (the bona fide genes, each island its own); defense: reference, Geneid, defense_system.
  in_island_systems = core %>% filter(!is.na(defense_system)) %>% distinct(island, defense_system)
  windows = bind_rows(
    core %>% distinct(reference, Geneid, window = island) %>% mutate(context = "Island"),
    defense %>% filter(!defense_system %in% in_island_systems$defense_system) %>% distinct(reference, Geneid, window = defense_system) %>%
      mutate(context = "Lone system")) %>%
    inner_join(gene_pos %>% select(Geneid, Chr, Start, End), by = "Geneid") %>%
    arrange(window, Chr, Start) %>%
    group_by(window) %>%   # parts: a new part on another contig or after a gap of more than two windows
    mutate(part = cumsum(c(TRUE, Chr[-1] != Chr[-n()] | Start[-1] - cummax(End)[-n()] > 2 * regulator_window_bp))) %>%
    group_by(context, reference, Chr, window, part) %>% summarize(from = min(Start), to = max(End), .groups = "drop")
  split = unique(windows$window[windows$part > 1])
  if (length(split) > 0) {   # a core or a system on two contigs, or with a gene far from the others: a window around each part
    message("Island cores or lone systems in several parts (a window around each part, not the span): ", paste(split, collapse = ", "))
  }
  window_genes = windows %>%
    mutate(lo = from - regulator_window_bp, hi = to + regulator_window_bp) %>%
    inner_join(gene_pos, by = join_by(reference, Chr, lo <= End, hi >= Start), relationship = "many-to-many") %>%
    mutate(distance_bp = pmax(0, from - End, Start - to)) %>%
    group_by(context, reference, window, Geneid, gene_name, product) %>%
    summarize(distance_bp = min(distance_bp), .groups = "drop")
  window_systems = bind_rows(in_island_systems %>% transmute(window = island, defense_system),
                             windows %>% filter(context == "Lone system") %>% distinct(window) %>% transmute(window, defense_system = window))
  list(windows = windows, window_genes = window_genes, window_systems = window_systems)
}

regulator_review = function(window_genes, defense_ids, sheet_notes){
  # Every regulator-like or flagged gene of the windows with the rule that keeps or drops it. sheet_notes: Geneid,
  # sheet_note (the notes of the islands Sheet, ";"-separated).
  is_tf = function(product) grepl(regulator_tf_pattern, product, ignore.case = TRUE) | grepl(regulator_tf_names, product)
  dedicated = window_genes %>% filter(!is.na(gene_name), !is_tf(product)) %>%   # genes of the same prefix in the same window, not TFs
    transmute(window, prefix = tolower(substr(gene_name, 1, 3)), target_id = Geneid, target = gene_name)
  window_genes %>%
    filter(!Geneid %in% defense_ids) %>%
    left_join(sheet_notes, by = "Geneid") %>%
    mutate(tf = is_tf(product),
           indirect = map_lgl(str_split(replace_na(sheet_note, ""), ";"), ~ any(.x %in% regulator_indirect_notes)),
           flagged = grepl("candidate_regulator", replace_na(sheet_note, "")),
           prefix = ifelse(!is.na(gene_name) & grepl(regulator_dedicated_name, gene_name), tolower(substr(gene_name, 1, 3)), NA_character_)) %>%
    filter(tf | indirect | flagged) %>%
    left_join(dedicated, by = c("window", "prefix"), relationship = "many-to-many") %>%
    mutate(target = ifelse(!is.na(target_id) & (target_id == Geneid | tolower(target) == tolower(gene_name)),
                           NA_character_, target)) %>%   # neither the gene itself nor a paralogue of the same name (two alpA) is its target
    group_by(across(c(context, reference, window, Geneid, gene_name, product, distance_bp, sheet_note, tf, indirect, flagged))) %>%
    summarize(dedicated_targets = if (all(is.na(target))) NA_character_ else paste(sort(unique(na.omit(target))), collapse = ","), .groups = "drop") %>%
    mutate(candidate = indirect | (tf & is.na(dedicated_targets)),
           kind = case_when(indirect ~ "indirect", candidate ~ "TF", .default = NA_character_),
           reason = case_when(indirect ~ "indirect regulator (Sheet note)",
                              tf & !is.na(dedicated_targets) ~ paste("TF of a dedicated operon in the window:", dedicated_targets),
                              tf ~ "transcription factor",
                              .default = "flagged in the Sheet, no TF family or domain in the product")) %>%
    arrange(reference, context, window, distance_bp)
}

regulator_pair_correlations = function(mat, g, systems, flanking, random_sets, method){
  # |r| of regulator g with each system (median CLR of its genes), with its flanking genes (median CLR) and the median
  # |r| with random gene sets of each system's size (random_sets: one list of sets per system), in one matrix
  r_system = cor(mat[, g], profiles(mat, systems), method = method)[1, ]
  r_flanking = if (length(flanking) > 0) cor(mat[, g], profiles(mat, list(flanking))[, 1], method = method) else NA_real_
  tibble(defense_system = names(systems), n_system_genes = lengths(systems), abs_r_system = abs(r_system), sign_system = sign(r_system),
         abs_r_flanking = abs(r_flanking), n_flanking_genes = length(flanking),
         abs_r_random = map_dbl(random_sets, ~ median(abs(cor(mat[, g], profiles(mat, .x), method = method)[1, ]))))
}

plot_regulator_margins = function(pairs, symbol, adjustment, subtitle){
  # Candidate regulators, one point per regulator x system pair: |r| with the system minus |r| with the flanking genes
  # (x) and minus |r| with the random sets (y); top right, above both (expected positive); fill: signed r with the system.
  # pairs: margin_flanking, margin_random, r_system, marker ("Island, TF", "Lone system, indirect"...), highlight
  # (larger, outlined, labelled) and label. Columns only, so that the panel draws in a fresh session.
  lim = ceiling(10 * max(abs(c(pairs$margin_flanking, pairs$margin_random)), 0.1, na.rm = TRUE)) / 10
  corner = function(x, y, label, h, v) annotate("text", x = x, y = y, label = label, hjust = h, vjust = v, size = 1.7, colour = "grey40")
  fill = if (requireNamespace("scico", quietly = TRUE)) scico::scale_fill_scico(palette = "vik", limits = c(-1, 1), name = paste(symbol, "with\nits system")) else
    scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c05621", limits = c(-1, 1), name = paste(symbol, "with\nits system"))   # as Figure 4b
  pairs %>%
    ggplot(aes(x = margin_flanking, y = margin_random)) +
    annotate("rect", xmin = 0, xmax = lim, ymin = 0, ymax = lim, fill = "grey95") +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey50", linetype = "dashed") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey50", linetype = "dashed") +
    corner(lim, lim, "above both\n(expected positive)", 1, 1) + corner(-lim, -lim, "below both", 0, 0) +
    corner(-lim, lim, "below its\nflanking genes", 0, 1) + corner(lim, -lim, "below random\ngene sets", 1, 0) +
    geom_point(aes(shape = marker, fill = r_system), size = 1, stroke = 0.15, colour = "grey40", data = . %>% filter(!highlight)) +
    geom_point(aes(shape = marker, fill = r_system), size = 2, stroke = 0.6, colour = "black", data = . %>% filter(highlight)) +
    ggrepel::geom_text_repel(aes(label = label), size = 1.5, segment.size = 0.15, segment.colour = "grey40", max.overlaps = Inf,
                             force = 3, min.segment.length = 0, box.padding = 0.2, seed = 1, data = . %>% filter(highlight)) +
    scale_shape_manual(values = c("Island, TF" = 21, "Lone system, TF" = 24, "Island, indirect" = 22, "Lone system, indirect" = 23),
                       labels = c("Island, TF" = "Island", "Lone system, TF" = "Lone system", "Island, indirect" = "Island, indirect*",
                                  "Lone system, indirect" = "Lone system, indirect*"), name = "* no DNA-binding domain", drop = TRUE) +
    fill +
    scale_x_continuous(limits = c(-lim, lim), expand = expansion(0)) +
    scale_y_continuous(limits = c(-lim, lim), expand = expansion(0)) +
    coord_equal(clip = "off") +
    labs(x = paste0("|", symbol, "| with its system minus with its flanking genes (", adjustment, ")"),
         y = paste0("|", symbol, "| with its system\nminus with random gene sets"), subtitle = subtitle) +
    guides(shape = guide_legend(ncol = 2, order = 2, override.aes = list(fill = "grey80")),
           fill = guide_colourbar(order = 1, direction = "horizontal", title.position = "top", barwidth = unit(18, "mm"), barheight = unit(1.5, "mm"))) +
    theme_minimal() +
    theme(text = element_text(size = 6), plot.subtitle = element_text(size = 5.5), legend.position = "bottom", legend.box = "vertical",
          legend.key.size = unit(2, "mm"), legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0, "mm"), panel.grid.minor = element_blank())
}
