# add function to run t-test
ym_run_t_test <- function(rel_abundance, test_subject, analysis_fct) {
    df_stat_t_test <- rel_abundance %>%
        as_tibble() %>%
        group_by(!!sym(test_subject)) %>%
        nest() %>%
        mutate(
            Exp_test = map(
                .x = data,
                ~ pairwise.wilcox.test(x = .x[["Abundance"]], g = .x[[analysis_fct]]) %>%
                    broom::tidy()
            )
        ) %>%
        unnest(Exp_test) %>%
        mutate(
            adj.p.value = p.adjust(p.value, method = "fdr", n = length(.))
        ) %>%
        select(-data)

    return(df_stat_t_test)
}

# add function to run anova
ym_run_one_way_anova <- function(rel_abundance, test_subject, analysis_fct) {
    df_stat_anova <- rel_abundance %>%
        as_tibble() %>%
        group_by(!!sym(test_subject)) %>%
        nest() %>%
        mutate(
            Exp_test = map(
                .x = data,
                ~ aov(Abundance ~ !!sym(analysis_fct), data = .x) %>%
                    TukeyHSD() %>%
                    broom::tidy()
            )
        ) %>%
        unnest(Exp_test) %>%
        select(-data)

    return(df_stat_anova)
}
# add function to run two way anova
ym_run_two_way_anova <- function(rel_abundance, test_subject, analysis_fct, analysis_fct2) {
    df_stat_anova <- rel_abundance %>%
        as_tibble() %>%
        group_by(!!sym(test_subject)) %>%
        nest() %>%
        mutate(
            Exp_test = map(
                .x = data,
                ~ aov(Abundance ~ !!sym(analysis_fct) * !!sym(analysis_fct2), data = .x) %>%
                    TukeyHSD() %>%
                    broom::tidy()
            )
        ) %>%
        unnest(Exp_test) %>%
        select(-data)

    return(df_stat_anova)
}

ym_run_two_way_anova_mixed <- function(rel_abundance, test_subject, analysis_fct, analysis_fct2, random_effect) {
    df_stat_anova <- rel_abundance %>%
        as_tibble() %>%
        group_by(!!sym(test_subject)) %>%
        nest() %>%
        mutate(
            Exp_test = map(
                .x = data,
                ~ {
                    result <- try(
                        {
                            lmer(
                                Abundance ~
                                    !!sym(analysis_fct) * !!sym(analysis_fct2) + (1 | !!sym(random_effect)),
                                data = .x
                            ) %>%
                                emmeans::emmeans(specs = pairwise ~ !!sym(analysis_fct):!!sym(analysis_fct2)) %>%
                                emmeans::contrast(method = "tukey") %>%
                                broom::tidy()
                        },
                        silent = TRUE
                    )

                    if (inherits(result, "try-error")) {
                        return(tibble())
                    } else {
                        return(result)
                    }
                }
            )
        ) %>%
        unnest(Exp_test) %>%
        select(-data)

    return(df_stat_anova)
}
