# Load required packages
pacman::p_load(tidyverse, magrittr, ggsci, rio, ComplexHeatmap, RColorBrewer, circlize, patchwork)

# Import the params
exp <- snakemake@params$exp
# Import and process metadata
# Define metadata selection vector
meta_selection_vector <- c(
    exp,
    snakemake@config[["meta_fct"]][[exp]],
    snakemake@config[["meta_fct2"]][[exp]],
    snakemake@config[["meta_fct3"]][[exp]]
)

conditionally_arrange <- function(df, column_name) {
    if (is.null(column_name)) {
        return(NULL)
    }
    return(df[[column_name]])
}


hm_meta <- rio::import(snakemake@input$metadata) %>%
    as_tibble() %>%
    dplyr::select(sample_name = 1, all_of(meta_selection_vector)) %>%
    arrange(
        conditionally_arrange(., snakemake@config[["meta_fct3"]][[exp]]),
        conditionally_arrange(., snakemake@config[["meta_fct2"]][[exp]]),
        conditionally_arrange(., snakemake@config[["meta_fct1"]][[exp]])
    ) %>%
    column_to_rownames("sample_name")

# hm_meta
# Import and process significant taxa
signf_taxon <- rio::import(snakemake@input$df_rel_stats_sig) %>%
    as_tibble() %>%
    dplyr::rename(taxon = 1) %>%
    distinct(taxon) %>%
    pull()
signf_taxon

tryCatch(
    {
        # Import and process relative abundance data
        hm_mtx <- rio::import(snakemake@input$df_rel) %>%
            as_tibble() %>%
            dplyr::filter(!!sym(snakemake@params$taxrank) %in% signf_taxon) %>%
            ungroup() %>%
            pivot_wider(id_cols = !!sym(snakemake@params$taxrank), names_from = Sample, values_from = Abundance) %>%
            dplyr::rename(taxon = 1) %>%
            dplyr::select(taxon, all_of(rownames(hm_meta))) %>%
            column_to_rownames("taxon") %>%
            as.matrix()
        hm_mtx
        # newnames <- rownames(rel_ab_df %>% select(-sum) %>% slice(1:30)) %>%
        #     lapply(., function(x) bquote(italic(.(x))))


        # Calculate the prevalence of each taxon
        taxon_prevalence <- rowSums(hm_mtx > 0) / ncol(hm_mtx)
        prevalence_annotation <- rowAnnotation(prev = anno_barplot(taxon_prevalence))


        # get the colors from the config file
        palette1 <- snakemake@config[["meta_fct_colors"]][[exp]]
        names(palette1) <- snakemake@config[["meta_fct_levels"]][[exp]]
        palette1
        palette2 <- snakemake@config[["meta_fct2_colors"]][[exp]]
        names(palette2) <- snakemake@config[["meta_fct2_levels"]][[exp]]
        palette2
        # Create column annotation based on metadata

        if (identical(colnames(hm_mtx), rownames(hm_meta))) {
            if (!is.null(palette2)) {
                col_annotation <- HeatmapAnnotation(
                    Condition1 = hm_meta[[snakemake@config[["meta_fct"]][[exp]]]],
                    Condition2 = hm_meta[[snakemake@config[["meta_fct2"]][[exp]]]],
                    col = list(
                        Condition1 = palette1,
                        Condition2 = palette2
                    )
                )
            } else {
                col_annotation <- HeatmapAnnotation(
                    Condition1 = hm_meta[[snakemake@config[["meta_fct"]][[exp]]]],
                    col = list(
                        Condition1 = palette1
                    )
                )
            }
        } else {
            col_annotation <- NULL
        }

        #         mat_scaled <- t(scale(t(hm_mtx)))
        #         mat_scaled2 <- mat_scaled[, rownames(hm_meta)]
        # mat_scaled
        col_annotation



        # Create the heatmap
        ht <- Heatmap(hm_mtx,
            col = colorRampPalette(rev(brewer.pal(n = 10, name = "PuOr")))(256),
            # col = colorRamp2(c(min(hm_mtx), 0, max(hm_mtx)), c("#6E6E6E", "white", "#31B404"))
            left_annotation = prevalence_annotation,
            show_column_names = F,
            cluster_columns = FALSE,
            cluster_rows = FALSE,
            top_annotation = col_annotation,
            width = ncol(hm_mtx) * unit(2, "mm"),
            height = nrow(hm_mtx) * unit(5, "mm"),
            border = TRUE,
            heatmap_legend_param = list(title = "Relative abundance")
        )
        ht
        # creat a statistics hm matrix
        hm_stat <- rio::import(snakemake@input$df_rel_stats) %>%
            as_tibble() %>%
            dplyr::rename(taxon = 1) %>%
            dplyr::filter(taxon %in% signf_taxon) %>%
            select(taxon, contrast, adj.p.value) %>%
            pivot_wider(id_cols = taxon, names_from = "contrast", values_from = "adj.p.value") %>%
            column_to_rownames("taxon") %>%
            as.matrix()

        hm_stat[hm_stat <= 0.05] <- 1
        hm_stat[hm_stat < 1] <- 0

        hm_stat
        ht2 <- Heatmap(hm_stat,
            col = colorRamp2(breaks = c(0, 1), colors = c("white", "black")),
            # col = c("white", "black"),
            show_column_names = T,
            cluster_columns = FALSE,
            cluster_rows = FALSE,
            width = ncol(hm_stat) * unit(5, "mm"),
            height = nrow(hm_stat) * unit(5, "mm"),
            border = TRUE
        )

        ht2

        # Function to calculate the size of the heatmap
        calc_ht_size <- function(ht, unit = "inch") {
            pdf(NULL)
            ht <- draw(ht)
            w <- ComplexHeatmap:::width(ht)
            w <- convertX(w, unit, valueOnly = TRUE)
            h <- ComplexHeatmap:::height(ht)
            h <- convertY(h, unit, valueOnly = TRUE)
            dev.off()
            c(w, h)
        }

        # Calculate the size of the heatmap
        hm_size1 <- calc_ht_size(ht)
        hm_size2 <- calc_ht_size(ht2)
        hm_size <- hm_size1 + hm_size2
        hm_size
    },
    error = function(e) {
        print(paste("An error occurred:", e))
    }
)
# exists("hm_size")
# Save the heatmap as a PDF file
if (!exists("hm_size")) {
    hm_size <- c(6, 3)
}
pdf(snakemake@output$hm_rel, width = hm_size[1], height = hm_size[2])
if (length(signf_taxon) < 1) {
    plot.new()

    text(x = 0.5, y = 0.5, labels = "No significant DAT found")
    # plot the heatmap
} else {
    print(ht + ht2)
}
dev.off()
