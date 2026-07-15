configfile: "workflow/config/abb_sc_config.yaml"

rule targets:
    input: 
        expand("{exp}/{exp}_phyloseq_obj.rds", exp=config["Exp_filters"]),
        expand("{exp}/{exp}_metadata.rds", exp=config["Exp_filters"]),
        expand("{exp}/{exp}_phyloseq_obj_rar.rds", exp=config["Exp_filters"]),
        expand("{exp}/02_Diversity/01_Alpha_diversity_{exp}.pdf", exp=config["Exp_filters"]),
        expand("{exp}/02_Diversity/02_Beta_diversity_{exp}.pdf", exp=config["Exp_filters"]),
        expand("{exp}/01_Taxa/{exp}_rel_abundance_level_{l}.xlsx", exp=config["Exp_filters"], l=config["lev_tax"]),
        expand("{exp}/03_Statistical_analysis/02_Taxa/{exp}_stat_rel_sig_{l}.xlsx", exp=config["Exp_filters"], l=config["lev_tax"][1:]),
        expand("{exp}/04_Heatmaps/{exp}_significant_abund_rel_{l}.pdf", exp=config["Exp_filters"], l=config["lev_tax"][1:]),
        expand("{exp}/05_plots/relative_abundance_{l}.pdf", exp=config["Exp_filters"], l=config["lev_tax"][1:]),
        expand("{exp}/06_Taxa_bar_grouped/{exp}_grouped_taxa_bars.pdf", exp=config["Exp_filters"]),
        expand("{exp}/08_Read_norm_Deseq_{l}", exp=config["Exp_filters"], l=config["lev_tax"][6]),
        expand("{exp}/07_lefse/02_output/{exp}_lefse_{l}.in", exp=config["Exp_filters"], l=config["lev_tax"][1:]),

rule create_phyloseq_obj:
    input:
        df=config["df"],
        metadata=config["metadata"],
    params:
        exp="{exp}",
    output:
        phyloseq_obj="{exp}/{exp}_phyloseq_obj.rds",
        metadata="{exp}/{exp}_metadata.xlsx",
        metadata_rds="{exp}/{exp}_metadata.rds",
    script:
        "01_create_phyloseq_obj.R"

rule phyloseq_rare:
    input:
        phyloseq_obj="{exp}/{exp}_phyloseq_obj.rds",
    params:
        exp="{exp}",
    output:
        phyloseq_obj_rar="{exp}/{exp}_phyloseq_obj_rar.rds",
    script:
        "02_phyloseq_rare.R"

rule alpha_diversity:
    input:
        phyloseq_obj_rar="{exp}/{exp}_phyloseq_obj_rar.rds",
        metadata="{exp}/{exp}_metadata.rds",
    output:
        alpha_diversity="{exp}/02_Diversity/01_Alpha_diversity_{exp}.pdf",
        alpha_diversity_m="{exp}/02_Diversity/01_Alpha_diversity_{exp}.xlsx",
        alpha_dis_stat="{exp}/03_Statistical_analysis/01_Diversity/{exp}_alpha_stat.xlsx",
    params:
        exp="{exp}",
    script:
        "02_alpha_diversity.R"

rule beta_diversity:
    input:
        phyloseq_obj_rar="{exp}/{exp}_phyloseq_obj_rar.rds",
        metadata="{exp}/{exp}_metadata.rds",
    output:
        beta_diversity="{exp}/02_Diversity/02_Beta_diversity_{exp}.pdf",
        beta3d_diversity1="{exp}/02_Diversity/02_3D_Beta_diversity_{exp}_1.pdf",
        beta3d_diversity2="{exp}/02_Diversity/02_3D_Beta_diversity_{exp}_2.pdf",
        betas_dis_stat="{exp}/03_Statistical_analysis/01_Diversity/{exp}_beta_stat_perm.xlsx",
    params:
        exp="{exp}",
    script:
        "02_beta_diversity.R"

rule taxa_count:
    input:
        phyloseq_obj="{exp}/{exp}_phyloseq_obj.rds",
    output:
        taxa_count_abs="{exp}/01_Taxa/00_R_input_long_format/{exp}_abs_abundance_level_{l}.rds",
        taxa_count_rel="{exp}/01_Taxa/00_R_input_long_format/{exp}_rel_abundance_level_{l}.rds",
        taxa_count_abs_xlsx="{exp}/01_Taxa/{exp}_abs_abundance_level_{l}.xlsx",
        taxa_count_rel_xlsx="{exp}/01_Taxa/{exp}_rel_abundance_level_{l}.xlsx",
    params:
        taxrank="{l}",
    script:
        "03_taxa_count_export.R"

rule grouped_taxa_bars:
    input:
        phyloseq_obj="{exp}/{exp}_phyloseq_obj.rds",
    output:
        grouped_taxa_bars_plot="{exp}/06_Taxa_bar_grouped/{exp}_grouped_taxa_bars.pdf",
    params:
        exp="{exp}",
        taxrank=config["lev_tax"],
        # cutoff=config["grouped_taxa_bars_params"][0]["cutoff"],
        # meta_fct=config["grouped_taxa_bars_params"][1]["meta_fct"],
    script:
        "04_grouped_taxa_bars.R"

rule stat:
    input:
        expand("{exp}/01_Taxa/{exp}_rel_abundance_level_{l}.xlsx", exp=config["Exp_filters"], l=config["lev_tax"]),
        metadata="{exp}/{exp}_metadata.rds",
        df_rel=rules.taxa_count.output["taxa_count_rel"],
    output:
        taxa_stat="{exp}/03_Statistical_analysis/02_Taxa/{exp}_stat_rel_{l}.xlsx",
        taxa_stat_sig="{exp}/03_Statistical_analysis/02_Taxa/{exp}_stat_rel_sig_{l}.xlsx",
    params:
        taxrank="{l}",
        exp="{exp}",
    script:
        "04_statistical_analysis.R"

rule heatmpas:
    input:
        expand("{exp}/03_Statistical_analysis/02_Taxa/{exp}_stat_rel_sig_{l}.xlsx", exp=config["Exp_filters"], l=config["lev_tax"][1:]),
        df_rel=rules.taxa_count.output["taxa_count_rel"],
        df_rel_stats=rules.stat.output["taxa_stat"],
        df_rel_stats_sig=rules.stat.output["taxa_stat_sig"],
        metadata="{exp}/{exp}_metadata.rds",
    output:
        hm_rel="{exp}/04_Heatmaps/{exp}_significant_abund_rel_{l}.pdf",
    params:
        taxrank="{l}",
        exp="{exp}",
    script:
        "05_heatmap.R"

rule plot_all_taxa:
    input:
        df_rel_stats_sig=rules.stat.output["taxa_stat_sig"],
        metadata="{exp}/{exp}_metadata.rds",
        df_rel=rules.taxa_count.output["taxa_count_rel"],
    params:
        taxrank="{l}",
        exp="{exp}",
        # palette="{palette}",
    output:
        taxa_plots="{exp}/05_plots/relative_abundance_{l}.pdf",
        taxa_plots_2="{exp}/05_plots/relative_abundance_without_outlier_{l}.pdf",
    script:
        "06_plot_taxa.R"

rule prepare_lefse_input:
    input:
        expand("{exp}/01_Taxa/{exp}_rel_abundance_level_{l}.xlsx", exp=config["Exp_filters"], l=config["lev_tax"]),
        expand("{exp}/01_Taxa/{exp}_abs_abundance_level_{l}.xlsx", exp=config["Exp_filters"], l=config["lev_tax"]),
        taxa_count_rel=rules.taxa_count.output["taxa_count_rel"],
        k2_mpa_map=config["k2_mpa_map"],
        metadata="{exp}/{exp}_metadata.rds",
        # clrs="{exp}/{exp}_clrs.rds",
    output:
        lefse_df="{exp}/07_lefse/01_input/{exp}_lefse_input_{l}.txt",
    params:
        taxrank="{l}",
        exp="{exp}",
        # meta_fct=config["grouped_taxa_bars_params"][1]["meta_fct"],
    script:
        "07_prepare_lefse_input.R"

rule lefse:
    input:
        lefse_df="{exp}/07_lefse/01_input/{exp}_lefse_input_{l}.txt",
    output:
        lefse_in="{exp}/07_lefse/02_output/{exp}_lefse_{l}.in",
    conda:
        "envs/lefse.yaml",
    params:
        taxrank="{l}",
        exp="{exp}",
        # length_class=lambda w: config["lefse_params"][0]["{}".format(w.exp)],
        length_class=len(config["lefse_params"][0]["class"]),
        lefse_res="{exp}/07_lefse/02_output/{exp}_lefse_{l}.res",
        lefse_pdf="{exp}/07_lefse/02_output/{exp}_lefse_{l}.pdf",
        lefse_zip="{exp}/07_lefse/02_output/{exp}_lefse_{l}.zip",
        lefse_clad="{exp}/07_lefse/02_output/{exp}_lefse_{l}_cladogram.pdf",
    shell:
        """
        echo {params.length_class}
        a={params.length_class}
        b=2
        # echo $a
        # echo $b
        if (( a < b )); then
            echo "a is less than b"
            lefse_format_input.py {input.lefse_df} {output.lefse_in} -f c -c 2 -u 1 -o 1000000
        else
            echo "a is greater than b"
            lefse_format_input.py {input.lefse_df} {output.lefse_in} -f c -c 2 -u 1 -s 3 -o 1000000
        fi
        # lefse_format_input.py {input.lefse_df} {output.lefse_in} -f c -c 2 -u 1 -o 1000000
        lefse_run.py {output.lefse_in} {params.lefse_res}
        lefse_plot_res.py {params.lefse_res} {params.lefse_pdf} --format pdf --dpi 1200 --width 20
        lefse_plot_cladogram.py {params.lefse_res} {params.lefse_clad} --format pdf --dpi 1200 
        lefse_plot_features.py {output.lefse_in} {params.lefse_res} {params.lefse_zip} --format pdf --dpi 1200 --archive zip
        """

rule Deseq_taxa:
    input:
        taxa_count_abs_in="{exp}/01_Taxa/{exp}_abs_abundance_level_{l}.xlsx",
        metadata="{exp}/{exp}_metadata.rds",
    output:
        DAT_dir=directory("{exp}/08_Read_norm_Deseq_{l}/"),
    params:
        exp="{exp}",
        taxrank="{l}",
    script:
        "08_Deseq_taxa.R"