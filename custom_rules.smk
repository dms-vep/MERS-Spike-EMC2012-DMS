"""Custom rules used in the ``snakemake`` pipeline.

This file is included by the pipeline ``Snakefile``.

"""


# Configure dms-viz JSONs ---------------------------------------------------------------

# read configuration for `configure_dms_viz`
with open("data/dms_viz_config.yaml") as f:
    dms_viz_config = yaml.YAML(typ="safe", pure=True).load(f)

rule configure_dms_viz:
    """Configure a JSON for `dms-viz`."""
    input:
        data_csv=lambda wc: dms_viz_config[wc.viz_name]["data_csv"],
        sitemap_csv=lambda wc: dms_viz_config[wc.viz_name]["sitemap_csv"],
        nb="notebooks/configure_dms_viz.ipynb",
    output:
        dms_viz_json="results/dms-viz/{viz_name}/{viz_name}.json",
        pdb_file="results/dms-viz/{viz_name}/{viz_name}.pdb",
        input_data_csv="results/dms-viz/{viz_name}/{viz_name}_data.csv",
        input_sitemap_csv="results/dms-viz/{viz_name}/{viz_name}_sitemap.csv",
        nb="results/notebooks/configure_dms_viz_{viz_name}.ipynb",
    params:
        params_yaml=lambda wc: yaml_str(
            {
                key: dms_viz_config[wc.viz_name][key]
                for key in [
                    "pdb_id",
                    "pdb_type",
                    "name",
                    "melt_condition_metric_cols",
                    "metric",
                    "opt_params",
                ]
            }
        ),
    conda:
        "envs/dms-viz.yml"
    log:
        "results/logs/configure_dms_viz_{viz_name}.txt",
    shell:
        """
        papermill {input.nb} {output.nb} \
            -p data_csv {input.data_csv} \
            -p sitemap_csv {input.sitemap_csv} \
            -p dms_viz_json {output.dms_viz_json} \
            -p pdb_file {output.pdb_file} \
            -p input_data_csv {output.input_data_csv} \
            -p input_sitemap_csv {output.input_sitemap_csv} \
            -y "{params.params_yaml}" \
            &> {log}
        """

docs["dms-viz visualizations"] = {
    "dms-viz JSON files": {
        viz_name: rules.configure_dms_viz.output.dms_viz_json.format(viz_name=viz_name)
        for viz_name in dms_viz_config
    },
    "Notebooks prepping dms-viz JSONs": {
        viz_name: rules.configure_dms_viz.output.nb.format(viz_name=viz_name)
        for viz_name in dms_viz_config
    },
}


# Make row-wrapped heatmaps --------------------------------------------------------------

# read configuration for wrapped heatmaps
with open("data/wrapped_heatmap_config.yaml") as f:
    wrapped_heatmap_config = yaml.YAML(typ="safe", pure=True).load(f)


rule wrapped_heatmap:
    """Make row-wrapped heatmaps."""
    input:
        data_csv=lambda wc: wrapped_heatmap_config[wc.wrapped_hm]["data_csv"],
    output:
        chart_html="results/wrapped_heatmaps/{wrapped_hm}_wrapped_heatmap.html",
    params:
        params_dict=lambda wc: wrapped_heatmap_config[wc.wrapped_hm],
    log:
        notebook="results/notebooks/wrapped_heatmap_{wrapped_hm}.ipynb",
    conda:
        os.path.join(config["pipeline_path"], "environment.yml"),
    notebook:
        "notebooks/wrapped_heatmap.py.ipynb"

docs["Row-wrapped heatmaps"] = {
    "Heatmap HTMLs": {
        wrapped_hm: rules.wrapped_heatmap.output.chart_html.format(wrapped_hm=wrapped_hm)
        for wrapped_hm in wrapped_heatmap_config
    }
}


# Compare escape and binding  -----------------------------------------------------------

rule compare_escape_and_binding:
    """Compare mutation effects on escape and binding."""
    input:
        csv="results/summaries/sera_escape_and_DPP4_binding.csv",
        receptor_distances_csv="results/dpp4_rbd_structural_proximity/nearest_dist.csv",
    output:
        scatter_all_html="results/compare_escape_and_binding/compare_escape_and_binding.html",
        scatter_binding_vs_escape="results/compare_escape_and_binding/binding_vs_escape.html",
    params:
        phenotypes={
            "RBD-I53-50 sera escape": "anti-RBD sera escape",
            "camel DPP4 binding escape": "camel DPP4 binding",
        },
        initial_cell_entry_slider=-1.5,
        rbd_proximal_cutoff=15,  # define RBD site as DPP4 proximal if within this distance of recepto
    conda:
        os.path.join(config["pipeline_path"], "environment.yml"),
    log:
        "results/logs/compare_escape_and_binding.txt",
    script:
        "scripts/compare_escape_and_binding.py"

docs["Compare escape and binding"] = {
    "Plots": {
        "Binding vs escape by region": rules.compare_escape_and_binding.output.scatter_binding_vs_escape,
        "Scatter plot comparing all escape and binding values": rules.compare_escape_and_binding.output.scatter_all_html,
    },
}


# RBD up/down motion  -------------------------------------------------------------------

rule dpp4_rbd_structural_proximity:
    """Get proximity of RBD sites to DPP4 in structure."""
    params:
        pdb_id="4KR0",
    output:
        csv="results/dpp4_rbd_structural_proximity/nearest_dist.csv",
    log:
        "results/logs/dpp4_rbd_structural_proximity.txt",
    conda:
        os.path.join(config["pipeline_path"], "environment.yml"),
    script:
        "scripts/dpp4_rbd_structural_proximity.py"

docs["Distance from RBD to DPP4 in structure"] = {
    "CSV of distances": rules.dpp4_rbd_structural_proximity.output.csv,
}


rule rbd_up_down:
    """Effects on RBD up-down motion inferred from RBD serum escape and DPP4 binding."""
    input:
        dms_csv="results/summaries/sera_escape_and_DPP4_binding.csv",
        nb="notebooks/rbd_up_down.ipynb",
    output:
        logoplotdir=directory("results/rbd_up_down/logoplots"),
        up_down_csv="results/rbd_up_down/site_up_down_effect_scores.csv",
        up_down_chart_html="results/rbd_up_down/site_effects_on_rbd_up_down.html",
        nb="results/notebooks/rbd_up_down.ipynb",
    params:
        params_yaml=lambda _, input, output: yaml_str(
            {
                # input
                "dms_csv": input.dms_csv,
                # output
                "logoplotdir": output.logoplotdir,
                "up_down_csv": output.up_down_csv,
                "up_down_chart_html": output.up_down_chart_html,
                # parameters
                "min_cell_entry": -1.5,  # filter mutations w cell entry worse than this
                "min_mutations_at_site": 4,  # require this many mutations on site to estimate effect
            }
        ),
    conda:
        os.path.join(config["pipeline_path"], "environment.yml"),
    log:
        "results/logs/rbd_up_down.txt",
    shell:
        'papermill {input.nb} {output.nb} -y "{params.params_yaml}" &> {log}'


docs["Effects of mutations on RBD up/down"] = {
    "Notebook": {
        "Notebook performing analysis": rules.rbd_up_down.output.nb,
    },
    "Plots": {
        "Plot of site contributions to RBD up-down": rules.rbd_up_down.output.up_down_chart_html,
    },
    "CSV": {
        "File with estimated effects of mutations on RBD up-down": rules.rbd_up_down.output.up_down_csv,
    },
}


# Functional scores / effects with S1 and S2 merged into libraries A and B ---------------

with open("data/func_effects_config.yml") as f:
    _func_effects_cfg = yaml.YAML(typ="safe", pure=True).load(f)

# selections (and site ranges) used for the final camel DPP4 entry effects
merged_libs_selections = _func_effects_cfg["avg_func_effects"]["293T-camel-DPP4_entry"]["selections"]

rule analyze_func_scores_merged_libs:
    """Functional scores and replicate correlations after merging S1 and S2 into libraries A / B."""
    input:
        func_scores=expand(
            "results/func_scores/{sel}_func_scores.csv", sel=list(merged_libs_selections)
        ),
        func_effects=expand(
            "results/func_effects/by_selection/{sel}_func_effects.csv",
            sel=list(merged_libs_selections),
        ),
        codon_variants=config["codon_variants"],
        nb="notebooks/analyze_func_scores_merged_libs.ipynb",
    output:
        nb="results/notebooks/analyze_func_scores_merged_libs.ipynb",
        func_scores_chart="results/func_scores_merged_libs/func_scores_ridgeplot.html",
        rep_corr_chart="results/func_scores_merged_libs/func_effects_rep_corr.html",
        rep_corr_csv="results/func_scores_merged_libs/func_effects_rep_corr.csv",
        nmuts_chart="results/func_scores_merged_libs/n_mutations_per_variant.html",
    params:
        params_yaml=lambda _, output: yaml_str(
            {
                "selections": merged_libs_selections,
                "min_times_seen": 2,
                "func_scores_chart_html": output.func_scores_chart,
                "rep_corr_chart_html": output.rep_corr_chart,
                "rep_corr_csv": output.rep_corr_csv,
                "codon_variants_csv": config["codon_variants"],
                "nmuts_chart_html": output.nmuts_chart,
            }
        ),
    conda:
        os.path.join(config["pipeline_path"], "environment.yml"),
    log:
        "results/logs/analyze_func_scores_merged_libs.txt",
    shell:
        'papermill {input.nb} {output.nb} -y "{params.params_yaml}" &> {log}'

docs["Merged libraries A and B (camel DPP4 entry)"] = {
    "Plots": {
        "Number of mutations per variant": rules.analyze_func_scores_merged_libs.output.nmuts_chart,
        "Functional score distributions": rules.analyze_func_scores_merged_libs.output.func_scores_chart,
        "Replicate correlation of functional effects": rules.analyze_func_scores_merged_libs.output.rep_corr_chart,
    },
    "Notebook": {"Analysis notebook": rules.analyze_func_scores_merged_libs.output.nb},
    "Data": {"Replicate correlations": rules.analyze_func_scores_merged_libs.output.rep_corr_csv},
}
