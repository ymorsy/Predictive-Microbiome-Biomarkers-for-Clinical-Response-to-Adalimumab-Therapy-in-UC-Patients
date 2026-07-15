pacman::p_load(tidyverse, magrittr, ggsci, rio, patchwork, gridExtra)
source("./workflow/plot_functions.R")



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
if (is.null(snakemake@config[["meta_fct"]][[exp]])) {
    palette <- palettes[[snakemake@params$palette]]
} else {
    palette <- snakemake@config[["meta_fct_colors"]][[exp]]
}
palette
# Define shape vector
if (is.null(snakemake@config[["meta_shapes_vec"]][[exp]])) {
    shapes_vec <- rep(19, length(snakemake@config[["meta_fct_levels"]][[exp]]))
} else {
    shapes_vec <- snakemake@config[["meta_shapes_vec"]][[exp]]
}
shapes_vec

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
    as_tibble() %>%
    dplyr::rename(sample_name = 1)

# Import and process significant taxa
signf_taxon <- rio::import(snakemake@input$df_rel_stats_sig) %>%
    as_tibble() %>%
    dplyr::rename(taxon = 1) %>%
    distinct(taxon) %>%
    pull()

# Import tax data
tx <- rio::import(snakemake@input$df_rel) %>%
    as_tibble() %>%
    dplyr::filter(!!sym(snakemake@params$taxrank) %in% signf_taxon) %>%
    dplyr::rename(sample_name = Sample) %>%
    select(sample_name, !!sym(snakemake@params$taxrank), !!sym("Abundance"), OTU) %>%
    left_join(metadata, by = "sample_name")

# Get unique taxonomic levels
ls <- tx %>%
    distinct(OTU) %>%
    droplevels() %>%
    pull(OTU)


# Set up PDF output
pdf(snakemake@output$taxa_plots, width = w, height = 7)
if (length(signf_taxon) < 1) {
    plot.new()

    text(x = 0.5, y = 0.5, labels = "No significant DAT found")
    # plot the heatmap
} else {
    # Iterate over each taxonomic level
    for (asv in ls) {
        df_plot <- tx %>%
            filter(OTU == asv)

        asv <- df_plot %>%
            distinct(!!sym(snakemake@params$taxrank)) %>%
            pull(!!sym(snakemake@params$taxrank))

        p <- str_glue(".+?\\|.__{asv}")

        taxon <- df_plot %>%
            distinct(OTU) %>%
            pull(OTU) %>%
            str_extract(p)

        print(
            ym_boxplot_shape(
                df = df_plot,
                x = snakemake@config[["meta_fct"]][[exp]],
                y = "Abundance",
                color_fct = snakemake@config[["meta_fct"]][[exp]],
                color_vec = palette,
                shape_fct = snakemake@config[["meta_fct"]][[exp]],
                shape_vec = shapes_vec,
                facet_fct1 = snakemake@config[["meta_facet_fcts"]][[exp]][1],
                plot_title = str_wrap(asv, 60)
            ) + labs(caption = str_wrap(taxon, 80)) +
                theme(
                    plot.caption.position = "plot",
                    plot.caption = element_text(hjust = 0, size = 12)
                )
        )
    }
}
# Close PDF output
dev.off()

# Set up PDF output
pdf(snakemake@output$taxa_plots_2, width = w, height = 7)
if (length(signf_taxon) < 1) {
    plot.new()

    text(x = 0.5, y = 0.5, labels = "No significant DAT found")
    # plot the heatmap
} else {
    # Iterate over each taxonomic level
    for (asv in ls) {
        df_plot <- tx %>%
            filter(OTU == asv)

        asv <- df_plot %>%
            distinct(!!sym(snakemake@params$taxrank)) %>%
            pull(!!sym(snakemake@params$taxrank))

        p <- str_glue(".+?\\|.__{asv}")

        taxon <- df_plot %>%
            distinct(OTU) %>%
            pull(OTU) %>%
            str_extract(p)
        print(
            ym_boxplot_without_outlier(
                df = df_plot,
                x = snakemake@config[["meta_fct"]][[exp]],
                y = "Abundance",
                color_fct = snakemake@config[["meta_fct"]][[exp]],
                color_vec = palette,
                shape_fct = snakemake@config[["meta_fct"]][[exp]],
                shape_vec = shapes_vec,
                facet_fct1 = snakemake@config[["meta_facet_fcts"]][[exp]][1],
                plot_title = str_wrap(asv, 60)
            )
            + labs(caption = str_wrap(taxon, 80)) +
                theme(
                    plot.caption.position = "plot",
                    plot.caption = element_text(hjust = 0, size = 12)
                )
        )
    }
}
# Close PDF output
dev.off()
