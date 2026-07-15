pacman::p_load(tidyverse, magrittr, rio, ggpubr, broom, lme4)
source("./workflow/stat_functions.R")

# Import metadata
metadata <- rio::import(snakemake@input$metadata)%>%
    as_tibble() %>%
    dplyr::rename(sample_name = 1)
# Import tax data
tx <- rio::import(snakemake@input$df_rel) %>%
    as_tibble() %>%
    dplyr::rename(sample_name = Sample) %>%
    select(sample_name, !!sym(snakemake@params$taxrank), !!sym("Abundance")) %>%
    left_join(metadata, by = "sample_name")

# Get the test to run
exp <- snakemake@params$exp
test <- snakemake@config[["analysis_test"]][[exp]]
test
snakemake@output$taxa_stat
snakemake@output$taxa_stat_sig
# Run the stat test based on the type of test to run
if (test == "t_test") {
    df_stat <- ym_run_t_test(
        rel_abundance = tx,
        test_subject = snakemake@params$taxrank,
        analysis_fct = snakemake@config[["analysis_fct"]][[exp]]
    )
} else if (test == "one_way_anova") {
    df_stat <- ym_run_one_way_anova(
        rel_abundance = tx,
        test_subject = snakemake@params$taxrank,
        analysis_fct = snakemake@config[["analysis_fct"]][[exp]]
    )
} else if (test == "two_way_anova") {
    df_stat <- ym_run_two_way_anova(
        rel_abundance = tx,
        test_subject = snakemake@params$taxrank,
        analysis_fct = snakemake@config[["analysis_fct"]][[exp]],
        analysis_fct2 = snakemake@config[["analysis_fct2"]][[exp]]
    )
} else if (test == "two_way_anova_mixed") {
    df_stat <- ym_run_two_way_anova_mixed(
        rel_abundance = tx,
        test_subject = snakemake@params$taxrank,
        analysis_fct = snakemake@config[["analysis_fct"]][[exp]],
        analysis_fct2 = snakemake@config[["analysis_fct2"]][[exp]],
        random_effect = snakemake@config[["random_effect"]][[exp]]
    )
}
df_stat
# Export the stat test
rio::export(df_stat, snakemake@output$taxa_stat)
rio::export(df_stat %>% filter(adj.p.value < 0.05), snakemake@output$taxa_stat_sig)
