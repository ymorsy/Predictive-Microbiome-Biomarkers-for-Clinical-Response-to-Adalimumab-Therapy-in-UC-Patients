# # load the packges ----
pacman::p_load(tidyverse, magrittr, ggsci, rio, phyloseq)

# Import phyloseq object from input file
physeq <- rio::import(snakemake@input$phyloseq_obj)

# Aggregate taxonomic information at a specified taxonomic rank
ab <- tax_glom(physeq, taxrank = snakemake@params$taxrank)

# Calculate relative abundance by normalizing sample counts
rel_ab <- transform_sample_counts(ab, function(x) x / sum(x))

# Convert relative abundance data to a tibble and arrange by OTU
rel_ab_df <- psmelt(rel_ab) %>%
    as_tibble() %>%
    mutate(OTU = as_factor(OTU)) %>%
    arrange(OTU)
# Convert relative abundance data to wide format
rel_ab_df_wide <- rel_ab_df %>%
    ungroup() %>%
    pivot_wider(id_cols = OTU, names_from = Sample, values_from = Abundance)
# Export relative abundance data to output file
rio::export(rel_ab_df, snakemake@output$taxa_count_rel)
rio::export(rel_ab_df_wide, snakemake@output$taxa_count_rel_xlsx)

# Convert absolute abundance data to a tibble and export to output file
abs_ab_df <- psmelt(ab)
# Convert absolute abundance data to wide format
abs_ab_df_wide <- abs_ab_df %>%
    ungroup() %>%
    pivot_wider(id_cols = OTU, names_from = Sample, values_from = Abundance)

# Export absolute abundance data to output file
rio::export(abs_ab_df, snakemake@output$taxa_count_abs)
rio::export(abs_ab_df_wide, snakemake@output$taxa_count_abs_xlsx)