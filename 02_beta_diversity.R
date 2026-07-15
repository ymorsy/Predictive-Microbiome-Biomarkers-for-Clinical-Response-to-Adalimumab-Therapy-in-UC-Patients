pacman::p_load(
    tidyverse, magrittr, ggsci, rio, phyloseq, ape,
    qiime2R, Biostrings, microbiome, ggpubr,
    PCAtools, scatterplot3d,
    broom, pheatmap, RColorBrewer, patchwork,
    vegan, pairwiseAdonis
)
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
if (is.null(snakemake@config[["meta_fct_colors"]][[exp]])) {
    palette <- palettes[[snakemake@params$palette]]
} else {
    palette <- snakemake@config[["meta_fct_colors"]][[exp]]
}

# Define shape vector
if (is.null(snakemake@config[["meta_fct_shapes"]][[exp]])) {
    shapes_vec <- 19
} else {
    shapes_vec <- snakemake@config[["meta_fct_shapes"]][[exp]]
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
random_tree <- rtree(ntaxa(physeq_rar), rooted = TRUE, tip.label = taxa_names(physeq_rar))
physeq_rar <- merge_phyloseq(physeq_rar, random_tree)


# claculate the beta metrics
betas_distances <- c("bray", "jaccard", "Unweighted_Unifrac", "weighted_Unifrac")

betas <- betas_distances %>%
    purrr::set_names() %>%
    purrr::map(~ ordinate(physeq_rar, "PCoA", .))


pdf(snakemake@output$beta_diversity, width = w * 2, height = 8)
if (is.null(snakemake@config[["meta_facet_fcts"]][[exp]])) {
    for (i in seq_along(betas)) {
        p1 <- plot_ordination(physeq_rar, betas[[i]], color = snakemake@config[["meta_fct"]][[exp]])
        p1 <- p1 +
            geom_point(size = 3.5) +
            ggtitle(names(betas[i])) +
            theme_classic() +
            scale_color_manual(values = palette) +
            scale_fill_manual(values = palette) +
            theme(
                legend.position = "right",
                legend.key.size = unit(14, "pt"),
                legend.title = element_blank(),
                legend.text = element_text(size = rel(2)),
                axis.text = element_text(size = rel(1.6)),
                axis.title = element_text(size = rel(1.8)),
            )
        p2 <- plot_ordination(physeq_rar, betas[[i]], color = snakemake@config[["meta_fct"]][[exp]])
        p2 <- p2 +
            geom_point(size = 3.5) +
            ggtitle(names(betas[i])) +
            theme_classic() +
            stat_ellipse(
                geom = "polygon",
                level = 0.7,
                alpha = 0.3,
                aes(fill = !!sym(snakemake@config[["meta_fct"]][[exp]]))
            ) +
            scale_color_manual(values = palette) +
            scale_fill_manual(values = palette) +
            theme(
                legend.position = "none",
                # legend.key.size = unit(14, "pt"),
                # legend.title = element_blank(),
                # legend.text = element_text(size = rel(2)),
                # axis.text = element_text(size = rel(1.6)),
                # axis.title = element_text(size = rel(1.8, family = "mono")),
            )
        print(p1 + p2) + plot_layout(ncol = 2)
    }
} else {
    for (i in seq_along(betas)) {
        p1 <- plot_ordination(physeq_rar,
            betas[[i]],
            color = snakemake@config[["meta_fct"]][[exp]]
            # shape = snakemake@config[["meta_facet_fcts"]][[exp]]
        )
        p1 <- p1 +
            geom_point(size = 3.5) +
            ggtitle(names(betas[i])) +
            theme_classic() +
            scale_color_manual(values = palette) +
            scale_fill_manual(values = palette) +
            theme(
                legend.position = "right",
                legend.key.size = unit(14, "pt"),
                legend.title = element_blank(),
                legend.text = element_text(size = rel(2)),
                axis.text = element_text(size = rel(1.6)),
                axis.title = element_text(size = rel(1.8)),
            ) +
            facet_wrap(as.formula(paste("~", snakemake@config[["meta_facet_fcts"]][[exp]])))
        p2 <- plot_ordination(physeq_rar,
            betas[[i]],
            color = snakemake@config[["meta_fct"]][[exp]]
            # shape = snakemake@config[["meta_facet_fcts"]][[exp]]
        )
        p2 <- p2 +
            geom_point(size = 3.5) +
            ggtitle(names(betas[i])) +
            theme_classic() +
            stat_ellipse(
                geom = "polygon",
                level = 0.7,
                alpha = 0.3,
                aes(fill = !!sym(snakemake@config[["meta_fct"]][[exp]]))
            ) +
            scale_color_manual(values = palette) +
            scale_fill_manual(values = palette) +
            theme(
                legend.position = "none",
                # legend.key.size = unit(14, "pt"),
                # legend.title = element_blank(),
                # legend.text = element_text(size = rel(2)),
                # axis.text = element_text(size = rel(1.6)),
                # axis.title = element_text(size = rel(1.8)),
            ) +
            facet_wrap(as.formula(paste("~", snakemake@config[["meta_facet_fcts"]][[exp]])))
        print(p1 + p2) + plot_layout(ncol = 2)
    }
    for (i in seq_along(betas)) {
        p3 <- plot_ordination(physeq_rar,
            betas[[i]],
            color = snakemake@config[["meta_fct"]][[exp]],
            shape = snakemake@config[["meta_facet_fcts"]][[exp]]
        )
        p3 <- p3 +
            geom_point(size = 3.5) +
            ggtitle(names(betas[i])) +
            theme_classic() +
            scale_color_manual(values = palette) +
            scale_fill_manual(values = palette) +
            theme(
                legend.position = "right",
                legend.key.size = unit(14, "pt"),
                legend.title = element_blank(),
                legend.text = element_text(size = rel(2)),
                axis.text = element_text(size = rel(1.6)),
                axis.title = element_text(size = rel(1.8)),
            )
        p4 <- plot_ordination(physeq_rar,
            betas[[i]],
            color = snakemake@config[["meta_fct"]][[exp]],
            shape = snakemake@config[["meta_facet_fcts"]][[exp]]
        )
        p4 <- p4 +
            geom_point(size = 3.5) +
            ggtitle(names(betas[i])) +
            theme_classic() +
            stat_ellipse(
                geom = "polygon",
                level = 0.7,
                alpha = 0.3,
                aes(fill = !!sym(snakemake@config[["meta_fct"]][[exp]]))
            ) +
            scale_color_manual(values = palette) +
            scale_fill_manual(values = palette) +
            theme(
                legend.position = "none",
                # legend.key.size = unit(14, "pt"),
                # legend.title = element_blank(),
                # legend.text = element_text(size = rel(2)),
                # axis.text = element_text(size = rel(1.6)),
                # axis.title = element_text(size = rel(1.8)),
            )
        print(p3 + p4) + plot_layout(ncol = 2)
    }
    for (i in seq_along(betas)) {
        p5 <- plot_ordination(physeq_rar,
            betas[[i]],
            color = snakemake@config[["meta_fct"]][[exp]]
        )
        p5 <- p5 +
            geom_point(size = 3.5) +
            ggtitle(names(betas[i])) +
            theme_classic() +
            scale_color_manual(values = palette) +
            scale_fill_manual(values = palette) +
            theme(
                legend.position = "right",
                legend.key.size = unit(14, "pt"),
                legend.title = element_blank(),
                legend.text = element_text(size = rel(2)),
                axis.text = element_text(size = rel(1.6)),
                axis.title = element_text(size = rel(1.8)),
            )
        p6 <- plot_ordination(physeq_rar,
            betas[[i]],
            color = snakemake@config[["meta_fct"]][[exp]]
        )
        p6 <- p6 +
            geom_point(size = 3.5) +
            ggtitle(names(betas[i])) +
            theme_classic() +
            stat_ellipse(
                geom = "polygon",
                level = 0.7,
                alpha = 0.3,
                aes(fill = !!sym(snakemake@config[["meta_fct"]][[exp]]))
            ) +
            scale_color_manual(values = palette) +
            scale_fill_manual(values = palette) +
            theme(
                legend.position = "none",
                # legend.key.size = unit(14, "pt"),
                # legend.title = element_blank(),
                # legend.text = element_text(size = rel(2)),
                # axis.text = element_text(size = rel(1.6)),
                # axis.title = element_text(size = rel(1.8)),
            )
        print(p5 + p6) + plot_layout(ncol = 2)
    }
}
dev.off()

clrs <- palette
names(clrs) <- snakemake@config[["meta_fct_levels"]][[exp]]

m <- meta(physeq_rar)
clrs2 <- clrs[match(
    pull(m, !!sym(snakemake@config[["meta_fct"]][[exp]])),
    snakemake@config[["meta_fct_levels"]][[exp]]
)]


pdf(snakemake@output$beta3d_diversity1, width = 9, height = 9)
if (is.null(snakemake@config[["meta_facet_fct"]][[exp]])) {
    for (bm in betas_distances) {
        # 1 Scatter3d

        scatterplot3d(
            x = betas[[bm]]$vectors[, 1],
            y = betas[[bm]]$vectors[, 3],
            z = betas[[bm]]$vectors[, 2],
            xlab = str_glue("Axis 1 {round(betas[[{bm}]]$values[1, 'Relative_eig'], 3) *100} %"),
            ylab = str_glue("Axis 3 {round(betas[[{bm}]]$values[3, 'Relative_eig'], 3) *100} %"),
            zlab = str_glue("Axis 2 {round(betas[[{bm}]]$values[2, 'Relative_eig'], 3) *100} %"),
            pch = 19, main = str_glue("PCoA {bm}"), grid = TRUE, box = FALSE, color = clrs2
        )

        # 2 Add grids
        addgrids3d(betas[[bm]]$vectors[, c(1, 3, 2)], grid = c("xy", "xz", "yz"), col = "gray90", lty = 1)

        # 3 add legand
        legend(
            legend = snakemake@config[["meta_fct_levels"]][[exp]],
            "topright",
            pch = 19,
            col = clrs,
            inset = c(-0.2, 0),
            bg = "white"
        )
    }
} else {

}
dev.off()


pdf(snakemake@output$beta3d_diversity2, width = 9, height = 9)
if (is.null(snakemake@config[["meta_facet_fct"]][[exp]])) {
    for (bm in betas_distances) {
        # 1 Scatter3d

        scatterplot3d(
            x = betas[[bm]]$vectors[, 1],
            y = betas[[bm]]$vectors[, 3],
            z = betas[[bm]]$vectors[, 2],
            xlab = str_glue("Axis 1 {round(betas[[{bm}]]$values[1, 'Relative_eig'], 3) *100} %"),
            ylab = str_glue("Axis 3 {round(betas[[{bm}]]$values[3, 'Relative_eig'], 3) *100} %"),
            zlab = str_glue("Axis 2 {round(betas[[{bm}]]$values[2, 'Relative_eig'], 3) *100} %"),
            pch = 19, main = str_glue("PCoA {bm}"), grid = TRUE, box = FALSE, color = clrs2,
            type = "h", lwd = 0.5
        )

        # 2 Add grids
        addgrids3d(betas[[bm]]$vectors[, c(1, 3, 2)], grid = c("xy", "xz", "yz"), col = "gray90", lty = 1)

        # 3 add legend
        legend(
            legend = snakemake@config[["meta_fct_levels"]][[exp]],
            "topright",
            pch = 19,
            col = clrs,
            inset = c(-0.2, 0),
            bg = "white"
        )
    }
} else {

}
dev.off()

# statistics
meta_selection_vector <- c(
    snakemake@config[["meta_fct"]][[exp]],
    snakemake@config[["meta_fct2"]][[exp]],
    snakemake@config[["meta_fct3"]][[exp]]
)


# Function to calculate beta diversity statistics
calc_beta_diversity_stats <- function(dist) {
    dist_matrix <- phyloseq::distance(physeq_rar, method = dist)

    # Convert sample data to data frame and add condition column
    df <- as(sample_data(physeq_rar), "data.frame") %>%
        rowwise() %>%
        mutate(condition = str_c(!!!syms(meta_selection_vector), sep = "_"))

    # Perform pairwise adonis analysis
    pairwise_results <- pairwise.adonis2(
        dist_matrix ~ condition,
        df
    )

    # Convert pairwise results to tidy format
    zl <- list()
    for (i in seq_along(pairwise_results)[-1]) {
        tbl <- tibble(contrast = names(pairwise_results[i]), broom::tidy(pairwise_results[[i]]))
        zl[[i]] <- tbl
    }

    # Combine pairwise results into a single data frame
    pairwise_results_df <- purrr::reduce(zl, bind_rows) %>%
        mutate(distance = dist) %>%
        relocate(distance, .before = contrast)

    return(pairwise_results_df)
}

# Calculate beta diversity statistics for each distance metric
pairwise_results_df_all <- map_df(betas_distances, calc_beta_diversity_stats)
rio::export(pairwise_results_df_all, snakemake@output$betas_dis_stat)
