# load the packges ----
pacman::p_load(rio, tidyverse, magrittr, phyloseq)

# Phyloseq object -----
# function to convert the metaphylan to phyloseq object
source("./workflow/metaphlanToPhyloseq.R")

# parameters
exp <- snakemake@params$exp
exp

# Helper function to conditionally convert to factor if not NULL
conditionally_factor <- function(data, column_name, levels) {
    if (!is.null(column_name)) {
        data <- data %>%
            mutate(!!sym(column_name) := factor(!!sym(column_name), levels = levels))
    }
    return(data)
}
conditionally_arrange <- function(df, column_name) {
    if (is.null(column_name)) {
        return(NULL)
    }
    return(df[[column_name]])
}



# Main data processing
df_meta <- rio::import(snakemake@input$meta) %>%
    dplyr::rename(sample_name = 1) %>%
    filter(!!sym(snakemake@params$exp) == "Yes") %>%
    {
        conditionally_factor(., snakemake@config[["meta_fct"]][[exp]], snakemake@config[["meta_fct_levels"]][[exp]])
    } %>%
    {
        conditionally_factor(., snakemake@config[["meta_fct2"]][[exp]], snakemake@config[["meta_fct2_levels"]][[exp]])
    } %>%
    {
        conditionally_factor(., snakemake@config[["meta_fct3"]][[exp]], snakemake@config[["meta_fct3_levels"]][[exp]])
    } %>%
    {
        conditionally_factor(., snakemake@config[["meta_fct_time"]][[exp]], snakemake@config[["meta_fct_time_levels"]][[exp]])
    } %>%
    {
        conditionally_factor(., snakemake@config[["meta_shapes_fct"]][[exp]], snakemake@config[["meta_shapes_fct_levels"]][[exp]])
    } %>%
    arrange(
        conditionally_arrange(., snakemake@config[["meta_fct"]][[exp]]),
        conditionally_arrange(., snakemake@config[["meta_fct2"]][[exp]]),
        conditionally_arrange(., snakemake@config[["meta_fct3"]][[exp]])
    ) %>%
    column_to_rownames("sample_name")

# load the contaminations list
contamination_black_list <- rio::import("./workflow/contamination_black_list.txt") %>%
    pull(reagent_contaminated_genera)

full_df <- rio::import(snakemake@input$df) %>%
    rename(Taxa = 1) %>%
    filter(!str_detect(Taxa, str_flatten(contamination_black_list, collapse = "|"))) %>%
    rename_all(~ str_remove_all(., "_S.+")) %>%
    select("Taxa", all_of(rownames(df_meta))) %>%
    filter(str_detect(Taxa, "d__Bacteria")) %>%
    column_to_rownames("Taxa")


# check the data match
rownames(full_df)[duplicated(rownames(full_df))]
table(duplicated(rownames(full_df)))
all(colnames(full_df) == rownames(df_meta))


# build and export the phyl_obj object
phyl_obj <- metaphlanToPhyloseq(full_df, df_meta, simplenames = F)
phyl_obj

# export the data
export(phyl_obj, file = snakemake@output$phyloseq_obj)
export(df_meta %>% rownames_to_column("Sample_name"), file = snakemake@output$metadata)
export(df_meta %>% rownames_to_column("Sample_name"), file = snakemake@output$metadata_rds)
