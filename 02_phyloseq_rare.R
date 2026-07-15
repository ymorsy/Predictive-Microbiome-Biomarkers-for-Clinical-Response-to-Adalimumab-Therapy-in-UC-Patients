pacman::p_load(tidyverse, magrittr, ggsci, rio, phyloseq)


exp <- snakemake@params$exp
exp
phyloseq_obj <- rio::import(snakemake@input$phyloseq_obj)
sample_sums(phyloseq_obj)
# depth_max <- max(sample_sums(phyloseq_obj))
# depth_max

sort(sample_sums(phyloseq_obj))[Position(function(x) x > snakemake@config[["rare_depth"]][[exp]], sort(sample_sums(phyloseq_obj)))]

rare_depth <- sort(sample_sums(phyloseq_obj))[Position(function(x) x > snakemake@config[["rare_depth"]][[exp]], sort(sample_sums(phyloseq_obj)))]
rare_depth
set.seed(snakemake@config[["seed"]])


phyloseq_obj_rar <- rarefy_even_depth(phyloseq_obj, sample.size = rare_depth)

rio::export(phyloseq_obj_rar, snakemake@output$phyloseq_obj_rar)
