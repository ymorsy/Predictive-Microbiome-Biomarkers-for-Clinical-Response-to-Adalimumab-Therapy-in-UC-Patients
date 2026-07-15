pacman::p_load(
    tidyverse, magrittr, ggsci, rio, phyloseq,
    qiime2R, Biostrings, microbiome, ggpubr,
    broom, pheatmap, RColorBrewer, patchwork,
    broom, lme4
)
source("./workflow/plot_functions.R")
source("./workflow/stat_functions.R")
# Prepare the params for the plots
exp <- snakemake@params$exp

# Define color palettes
palettes <- list(
    "jco" = pal_jco()(length(snakemake@config[["meta_fct_levels"]][[exp]])),
    "aaas" = pal_aaas()(length(snakemake@config[["meta_fct_levels"]][[exp]])),
    "d3" = pal_d3("category20")(length(snakemake@config[["meta_fct_levels"]][[exp]])),
    "npg" = rev(pal_npg()(length(snakemake@config[["meta_fct_levels"]][[exp]])))
)

# Select the appropriate palette
if (is.null(snakemake@config[["meta_fct_colors"]][[exp]])) {
    palette <- palettes[[snakemake@params$palette]]
} else {
    palette <- snakemake@config[["meta_fct_colors"]][[exp]]
}

# Define shape vector
if (is.null(snakemake@config[["meta_shapes_vec"]][[exp]])) {
    shapes_vec <- 19
} else {
    shapes_vec <- snakemake@config[["meta_shapes_vec"]][[exp]]
}


# Define the width of the plot
w <- if (is.null(snakemake@config[["meta_facet_fcts"]][[exp]])) {
    if (length(snakemake@config[["meta_fct_levels"]][[exp]]) > 2) {
        length(snakemake@config[["meta_fct_levels"]][[exp]]) + 6
    } else {
        7
    }
} else {
    if (length(snakemake@config[["meta_fct_levels"]][[exp]]) > 2) {
        length(snakemake@config[["meta_fct_levels"]][[exp]]) + 9
    } else {
        10
    }
}

# Import metadata
metadata <- rio::import(snakemake@input$metadata) %>%
    dplyr::rename(
        "sample_name" = 1
    )
# Import tax data
physeq_rar <- rio::import(snakemake@input$phyloseq_obj_rar)


# claculate the alpha metrics
tryCatch(
    {
        alpha_metrics <- microbiome::alpha(physeq_rar, index = "all", ) %>%
            rownames_to_column("sample_name") %>%
            left_join(metadata, by = "sample_name")
    },
    error = function(e) {
        message("An Error Occurred")
    },
    {
        alpha_metrics <- microbiome::alpha(physeq_rar, c(
            "observed", "chao1", "diversity_inverse_simpson",
            "diversity_gini_simpson", "diversity_shannon",
            "diversity_coverage", "evenness_camargo",
            "evenness_pielou", "evenness_simpson",
            "evenness_evar", "evenness_bulla",
            "dominance_dbp", "dominance_dmn", "dominance_absolute",
            "dominance_relative", "dominance_simpson",
            "dominance_core_abundance", "dominance_gini",
            "rarity_log_modulo_skewness", "rarity_low_abundance",
            "rarity_rare_abundance"
        )) %>%
            rownames_to_column("sample_name") %>%
            left_join(metadata, by = "sample_name")
    }
)
palette

rio::export(alpha_metrics, snakemake@output$alpha_diversity_m)

pdf(snakemake@output$alpha_diversity, width = w, height = 6)
for (alpha_m in colnames(alpha_metrics)[2:23]) {
    print(
        if (is.null(snakemake@config[["meta_shapes_fct"]][[exp]])) {
            ym_boxplot_color(
                df = alpha_metrics,
                x = snakemake@config[["meta_fct"]][[exp]],
                y = alpha_m,
                color_fct = snakemake@config[["meta_fct"]][[exp]],
                color_vec = palette,
                facet_fct1 = snakemake@config[["meta_facet_fcts"]][[exp]][1],
                plot_title = str_glue("{alpha_m} alpha diversity metric")
            )
        } else {
            ym_boxplot_shape(
                df = alpha_metrics,
                x = snakemake@config[["meta_fct"]][[exp]],
                y = alpha_m,
                color_fct = snakemake@config[["meta_fct"]][[exp]],
                color_vec = palette,
                shape_fct = snakemake@config[["meta_shapes_fct"]][[exp]],
                shape_vec = shapes_vec,
                facet_fct1 = snakemake@config[["meta_facet_fcts"]][[exp]][1],
                plot_title = str_glue("{alpha_m} alpha diversity metric")
            )
        }
    )
}
dev.off()

# run statistics
# Get the test to run
exp <- snakemake@params$exp
test <- snakemake@config[["analysis_test"]][[exp]]
test

selection_vector <- c(
    "sample_name",
    snakemake@config[["random_effect"]][[exp]],
    snakemake@config[["analysis_fct"]][[exp]],
    snakemake@config[["analysis_fct2"]][[exp]]
)
selection_vector
colnames(alpha_metrics)[2:23]

alpha_metrics_stat_df <- alpha_metrics %>%
    select(all_of(c(
        selection_vector,
        colnames(alpha_metrics)[2:23]
    ))) %>%
    pivot_longer(
        !all_of(selection_vector),
        names_to = "alpha_indices",
        values_to = "Abundance"
    )

alpha_metrics_stat_df
# Run the stat test based on the type of test to run
if (test == "t_test") {
    df_stat <- ym_run_t_test(
        rel_abundance = alpha_metrics_stat_df,
        test_subject = "alpha_indices",
        analysis_fct = snakemake@config[["analysis_fct"]][[exp]]
    )
} else if (test == "one_way_anova") {
    df_stat <- ym_run_one_way_anova(
        rel_abundance = alpha_metrics_stat_df,
        test_subject = "alpha_indices",
        analysis_fct = snakemake@config[["analysis_fct"]][[exp]]
    )
} else if (test == "two_way_anova") {
    df_stat <- ym_run_two_way_anova(
        rel_abundance = alpha_metrics_stat_df,
        test_subject = "alpha_indices",
        analysis_fct = snakemake@config[["analysis_fct"]][[exp]],
        analysis_fct2 = snakemake@config[["analysis_fct2"]][[exp]]
    )
} else if (test == "two_way_anova_mixed") {
    df_stat <- ym_run_two_way_anova_mixed(
        rel_abundance = alpha_metrics_stat_df,
        test_subject = "alpha_indices",
        analysis_fct = snakemake@config[["analysis_fct"]][[exp]],
        analysis_fct2 = snakemake@config[["analysis_fct2"]][[exp]],
        random_effect = snakemake@config[["random_effect"]][[exp]]
    )
}
df_stat
# Export the stat test
rio::export(df_stat, snakemake@output$alpha_dis_stat)
