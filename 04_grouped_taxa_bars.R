# load the packges ----
pacman::p_load(
    rio, tidyverse, magrittr,
    doParallel, foreach,
    phyloseq, microbiome, vegan, pairwiseAdonis,
    RColorBrewer, pheatmap,
    ggsci, ggalluvial
)

# load the Phyloseq object and define the params -----
phyloseq_obj <- rio::import(snakemake@input$phyloseq_obj)
phyloseq_obj

# palette <- rio::import(snakemake@input$clrs)

source("./workflow/plot_functions.R")

exp <- snakemake@params$exp
exp


snakemake@config[["grouped_taxa_bars_params"]][[exp]][1]
snakemake@config[["grouped_taxa_bars_params"]][[exp]][2]
snakemake@config[["grouped_taxa_bars_params"]][[exp]][3]


pdf(snakemake@output$grouped_taxa_bars_plot,
    width = 15, height = 9
)

for (l in snakemake@params$taxrank) {
    rel_ab_df <- stacked_bar_prep(phyloseq_obj,
        tax_level = l,
        cutoff = snakemake@config[["grouped_taxa_bars_params"]][[exp]][1],
        meta_fct = snakemake@config[["grouped_taxa_bars_params"]][[exp]][2],
        meta_fct2 = snakemake@config[["grouped_taxa_bars_params"]][[exp]][3]
    )

    no_l <- length(levels(rel_ab_df$ASV))
    ifelse(no_l <= 10,
        palette <- c(pal_aaas()(no_l - 1), "gray20"),
        palette <- c(pal_d3("category20")(no_l - 1), "gray20")
    )

    if (is.null(snakemake@config[["grouped_taxa_bars_params"]][[exp]][3]) || is.na(snakemake@config[["grouped_taxa_bars_params"]][[exp]][3])) {
        plot_df <- rel_ab_df %>%
            group_by(!!as.symbol(snakemake@config[["grouped_taxa_bars_params"]][[exp]][2]), ASV) %>%
            summarise(mean_rel_abund = sum(mean_rel_abund)) %T>%
            export(str_glue("{str_remove(snakemake@output$grouped_taxa_bars_plot, '.pdf')}_{l}.xlsx"))
        print(
            plot_stacked_bar(
                df = plot_df,
                x = snakemake@config[["grouped_taxa_bars_params"]][[exp]][2],
                y = "mean_rel_abund",
                fill = "ASV",
                palette = palette,
                l = l
            )
        )
        print(
            plot_stacked_bar_flow(
                df = plot_df,
                x = snakemake@config[["grouped_taxa_bars_params"]][[exp]][2],
                y = "mean_rel_abund",
                fill = "ASV",
                palette = palette,
                l = l
            )
        )
    } else {
        plot_df <- rel_ab_df %>%
            group_by(
                !!sym(snakemake@config[["grouped_taxa_bars_params"]][[exp]][2]),
                !!sym(snakemake@config[["grouped_taxa_bars_params"]][[exp]][3]),
                ASV
            ) %>%
            summarise(mean_rel_abund = sum(mean_rel_abund)) %T>%
            export(str_glue("{str_remove(snakemake@output$grouped_taxa_bars_plot, '.pdf')}_{l}.xlsx"))
        print(
            plot_stacked_bar(
                df = plot_df,
                x = snakemake@config[["grouped_taxa_bars_params"]][[exp]][2],
                y = "mean_rel_abund",
                fill = "ASV",
                palette = palette,
                l = l
            ) +
                facet_wrap(as.formula(str_glue(" ~ {snakemake@config[['grouped_taxa_bars_params']][[exp]][3]}")),
                    scales = "free"
                )
        )
        print(
            plot_stacked_bar_flow(
                df = plot_df,
                x = snakemake@config[["grouped_taxa_bars_params"]][[exp]][2],
                y = "mean_rel_abund",
                fill = "ASV",
                palette = palette,
                l = l
            ) +
                facet_wrap(as.formula(str_glue(" ~ {snakemake@config[['grouped_taxa_bars_params']][[exp]][3]}")),
                    scales = "free"
                )
        )
    }
}
dev.off()
