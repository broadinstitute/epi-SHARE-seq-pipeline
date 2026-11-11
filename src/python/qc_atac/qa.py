import marimo

__generated_with = "0.12.0"
app = marimo.App(width="medium", layout_file="layouts/qa.grid.json")


@app.cell
def _():
    import marimo as mo
    return (mo,)


@app.cell
def _(mo):
    mo.md("""# Performing scATAC quality control using snapatac2""")
    return


@app.cell(hide_code=True)
def _():
    from collections import Counter
    from typing import List, Tuple
    import asyncio
    import altair as alt
    import numpy as np
    import pandas as pd
    import snapatac2 as snap
    return Counter, List, Tuple, alt, asyncio, np, pd, snap


@app.cell
def _(mo):
    mo.md(r"""## Importing into snapatac2""")
    return


@app.cell
def _(snap):
    input_gtf = snap.genome.GRCm39
    return (input_gtf,)


@app.cell
def _(mo):
    fragment_file_path = "src/python/qc_atac/data/IGVFDS0657NHTA.fragments.tsv.gz"
    chrom_size_path = "src/python/qc_atac/data/chrom"
    chrom_dict = {}
    with open(chrom_size_path) as _f:
        chrom_dict = {
            _key: int(_value)
            for _key, _value in (_line.strip().split("\t") for _line in _f)
        }
    mo.md(f"Loaded {len(chrom_dict.keys())} chromosomes.")
    return chrom_dict, chrom_size_path, fragment_file_path


@app.cell
def _(chrom_dict, fragment_file_path, mo, snap):
    with mo.status.spinner(title="Importing fragments...") as _spinner:
        adata = snap.pp.import_fragments(
            fragment_file=fragment_file_path,
            chrom_sizes=chrom_dict,
            shift_left=-4,
            shift_right=4,
            sorted_by_barcode=False,
            min_num_fragments=200    
        )
        _spinner.update("Done")

    adata.obs.index.name="barcode"
    adata.obs = adata.obs.reset_index()
    mo.vstack(
        [
            mo.md(f"Fragment file `{fragment_file_path}` successfully imported in snapatac2."),
            adata
        ]

    )
    return (adata,)


@app.cell
def _(mo):
    mo.md(
        r"""
        ## Compute QC metrics
        List or metrics computed:

         - Knee plot
         - TSS profile and enrichment at the library level.
         - TSS enrichment at the single-cell level.
         - Fragment size distribution
         - Chromosome-level statistics.
         - Nucleosome signal = $\frac{\#Mono-nucleosomal\ fragments}{\#Sub-nucleosomal\ fragments}$
         - Number of regions with more than 2 fragments overlapping. (Inspired by AMULET)
        """
    )
    return


@app.cell(hide_code=True)
def _(adata, mo):
    # Library statistics
    mo.stop(adata is None or adata.uns.get("library_tsse",None) is None or adata.uns.get("library_nucleosome_signal",None) is None or adata.uns.get("frac_overlap_TSS",None) is None)

    _card_format_dict = {
        "library_tsse" : ("TSS enrichment", ".2f"),
        "frac_overlap_TSS" : ("TSS overlap", ".1%"),
        "library_nucleosome_signal": ("Nucleosome signal", ".2f")

    }

    _cards = [
        mo.stat(
            label=formatting[0].title().replace("_", " "),
            value=f"{adata.uns[column]:{formatting[1]}}",
            bordered=True,
        )
        for column, formatting in _card_format_dict.items() if adata.uns.get(column,None)
    ]

    _barcode_stats=[mo.stat(
            label="Total number barcodes",
            value=adata.shape[0],
            bordered=True,    
    )]

    _mean_fragment_barcode = adata.obs["n_fragment"].sum() / adata.obs.shape[0],
    _fragment_stats=[mo.stat(
            label="Mean Fragments per barcode",
            value=adata.obs["n_fragment"].sum() / adata.obs.shape[0],
            bordered=True,    
    )]


    mo.hstack(_barcode_stats + _fragment_stats + _cards,  widths="equal", align="center")
    return


@app.cell(hide_code=True)
def _(adata, knee_plot, mo):
    _ = adata

    _knee_plot_chart = knee_plot(adata.obs)
    mo.vstack(
        [
            mo.md("### Knee Plot"),
            _knee_plot_chart
        ] 
    )
    return


@app.cell(hide_code=True)
def _(adata, input_gtf, mo, snap, tss_profile_plot):
    _ = adata

    with mo.status.spinner(title="Computing TSS enrichment...") as _spinner:
        snap.metrics.tsse(
            adata,
            gene_anno=input_gtf,
        )
        _spinner.update("Done")

    _tss_profile_chart = tss_profile_plot(adata.uns["TSS_profile"])

    mo.vstack(
        [
            mo.md("### TSS profile"),
            _tss_profile_chart
        ] 
    )
    return


@app.cell(hide_code=True)
def _(adata, fragment_size_plot, mo, snap):
    _ = adata

    with mo.status.spinner(title="Computing fragment size distribution...") as _spinner:
        snap.metrics.frag_size_distr(adata)
        _spinner.update("Done")

    _fragment_size_chart = fragment_size_plot(adata.uns["frag_size_distr"])

    mo.vstack(
        [
            mo.md("### Fragment size distribution"),
            _fragment_size_chart
        ] 
    )
    return


@app.cell
def _():
    ### Chromosome-level statistics
    return


@app.cell(hide_code=True)
def _(adata, mo, snap):
    _ = adata

    with mo.status.spinner(title="Computing chromosome-level metrics...") as _spinner:
        chromosome_level_statistics = snap.metrics.summary_by_chrom(adata)
        _spinner.update("Done")
    return (chromosome_level_statistics,)


@app.cell(hide_code=True)
def _(chromosome_level_statistics, mo):
    chromosome_select = mo.ui.dropdown(
        chromosome_level_statistics.keys(),
        label="Chromosome",
        value="chr1",

    )
    mo.hstack(
        [
            mo.md("::lucide:dna::"),
            chromosome_select,
        ]
    ).left()
    return (chromosome_select,)


@app.cell(hide_code=True)
def _(chromosome_level_statistics, chromosome_select, histogram_from_list):
    histogram_from_list(
        chromosome_level_statistics[chromosome_select.value],
        xlab="",
        title=f"Per barcode counts in {chromosome_select.value}",
        zoom=True
    )
    return


@app.cell(hide_code=True)
def _(adata, histogram_from_list, mo, np):
    _ = adata

    def _(data):
        csr_matrix = data.obsm["fragment_paired"]

        n_cells  = csr_matrix.shape[0]

        mono_counts = np.zeros(n_cells, dtype=np.uint32)
        subnucleo_counts = np.zeros(n_cells, dtype=np.uint32)

        for cell_idx in range(n_cells):
            lengths = csr_matrix[cell_idx,].data
            subnucleosomal = (lengths < 120).sum()
            #mononucleosomal = ((lengths >= 120) & (lengths < 180)).sum()
            mononucleosomal = ((lengths >= 120)).sum() # This returns more similar results to the amulet example

            subnucleo_counts[cell_idx] = subnucleosomal
            mono_counts[cell_idx] = mononucleosomal


        nucleosome_signal = np.divide(
            mono_counts, subnucleo_counts,
            out=np.zeros_like(subnucleo_counts, dtype=np.float32),
            where=subnucleo_counts != 0
        )

        library_nucleosome_signal = mono_counts.sum() / subnucleo_counts.sum() if subnucleo_counts.sum() >0 else 0

        data.obs["nucleosome_signal"] = nucleosome_signal
        data.obs["mononucleosome_counts"] = mono_counts
        data.obs["subnucleosomal_counts"] = subnucleo_counts
        data.uns["library_nucleosome_signal"] = library_nucleosome_signal

    with mo.status.spinner(title="Computing nucleosome-ratio...") as _spinner:
        _(adata)
        _spinner.update("Done")

    _nucleosome_signal_plot = histogram_from_list(
        adata.obs["nucleosome_signal"],
        xlab="Mono-nucleosome / Subnucleosome ratio",
        title="Nucleosome signal"
    )


    mo.vstack(
        [
            mo.md("### Nucleosome signal"),
            _nucleosome_signal_plot
        ] 
    )
    return


@app.cell(hide_code=True)
def _(adata, mo, np):
    _ = adata
    # Temporary CSR matrix for convenience
    _csr_matrix = adata.obsm["fragment_paired"]
    # Number of cells
    _n_cells  = _csr_matrix.shape[0]
    # Array to store the results
    _num_overlaps = np.zeros(_n_cells, dtype=np.uint32)

    # Number of regions with more than 2 fragments overlapping
    for _cell_idx in mo.status.progress_bar(range(_n_cells),
        title="Counting overlapping fragments...",
        subtitle="Please wait",
        show_eta=True,
        show_rate=False,
        remove_on_exit=True):
        # CSR row for the cell of interest
        row = _csr_matrix[_cell_idx, :]
        # Get all the genomics starts, ends, and fragment lengths
        _insertion_starts = row.indices
        _fragment_lengths = row.data
        _insertion_ends = _insertion_starts + _fragment_lengths
        # Total number of regions to analyze
        _num_insertions = len(_insertion_starts)
        # Insertion iterator
        _insertion_idx = 0
        # Suspicious overlaps counter
        _overlaps = 0
        # Iterate over insertions
        while _insertion_idx < (_num_insertions - 1):
            _temp_end = _insertion_ends[_insertion_idx]
            # Query iterator.
            _pos_query = _insertion_idx + 1
            # Check overlap.
            while (_pos_query < _num_insertions) and ( _temp_end >= _insertion_starts[_pos_query]):
                if _insertion_ends[_pos_query] >= _temp_end:
                    _temp_end = _insertion_ends[_pos_query]
                _pos_query += 1
                _overlaps += 1
            # Update outside iterator
            _insertion_idx = _pos_query
            # If 3 or more fragments overlap flag it.
            if _overlaps > 2:
                _num_overlaps[_cell_idx] += 1
            # Reset overlaps
            _overlaps = 0

    adata.obs["regions_supporting_doublets"] = _num_overlaps
    return (row,)


@app.cell(hide_code=True)
def _(adata, histogram_from_list, mo):
    mo.stop(adata.obs.get("regions_supporting_doublets",None) is None)

    _overlapping_regions_chart=histogram_from_list(
        adata.obs["regions_supporting_doublets"],
        xlab="Regions supporting doublets",
        title="Regions supporting doublets distribution",
        zoom=True
    )

    mo.vstack(
        [
            mo.md("### Overlapping fragments per barcode"),
            _overlapping_regions_chart
        ] 
    )
    return


@app.cell
def _(adata, mo):
    mo.ui.dataframe(adata.obs)
    return


@app.cell
def _(mo):
    mo.md("""## Static QC metrics""")
    return


@app.cell(hide_code=True)
def _(
    adata,
    fragment_size_plot,
    histogram_from_list,
    knee_plot,
    mo,
    tss_profile_plot,
):
    _knee_plot_chart = knee_plot(adata.obs)

    _tss_profile_chart = tss_profile_plot(adata.uns["TSS_profile"])

    _fragment_size_chart = fragment_size_plot(adata.uns["frag_size_distr"])

    _nucleosome_signal_plot = histogram_from_list(
        adata.obs["nucleosome_signal"],
        xlab="Mono-nucleosome / Subnucleosome ratio",
        title="Nucleosome signal"
    )

    _regions_supporting_doublets = histogram_from_list(
        adata.obs["regions_supporting_doublets"],
        xlab="Regions supporting doublets",
        title="Regions supporting doublets distribution",
        zoom=True
    )

    mo.ui.tabs(
        {
            "::lucide:chart-line:: Knee Plot": _knee_plot_chart,
            "::lucide:chart-spline:: Library TSS profile": _tss_profile_chart,
            "::lucide:chart-spline:: Fragment size distribution": _fragment_size_chart,
            "::lucide:chart-column:: Nucleosome signal": _nucleosome_signal_plot,
            "::lucide:equal-approximately:: Over-represented regions": _regions_supporting_doublets,
        },
        lazy=False
    )
    return


@app.cell
def _(mo):
    mo.md(r"""## Interactive QC metrics""")
    return


@app.cell(hide_code=True)
def _(adata, mo):
    mo.stop(True if adata.obs.get("tsse",None) is None else False)

    x_select = mo.ui.dropdown(
        adata.obs.columns,
        label="X-axis",
        value="n_fragment",

    )

    y_select = mo.ui.dropdown(
        adata.obs.columns,
        label="Y-axis",
        value="tsse",
    )

    log_x = mo.ui.checkbox(label="Log-scale", value=True)
    log_y = mo.ui.checkbox(label="Log-scale")

    _x_select_form = mo.hstack(
        [
            mo.md("::lucide:move-3d::"),
            x_select,
            log_x,
        ]
    )

    _y_select_form = mo.hstack(
        [
            mo.md("::lucide:move-3d::"),
            y_select,
            log_y,
        ]
    )

    # How many points to sample
    n_points_select = mo.ui.dropdown(
        [1000, 5000], label="Number of points", value=1000
    )

    # How many points to sample
    resolution = mo.ui.dropdown(
        [50, 100], label="Grid resolution", value=50
    )

    # Update button
    update_button = mo.ui.button(label="Update")
    # Create a grid layout
    mo.vstack(
        [
            mo.hstack(
                [
                    _x_select_form,
                    _y_select_form
                ]
            ).left(),
            mo.hstack(
                [
                    mo.md("::lucide:chart-scatter::"),
                    n_points_select,
                    mo.md("::lucide:grid-3x3::"),
                    resolution,

                ]
            ).left(),
            update_button
        ]
    ).left()
    return (
        log_x,
        log_y,
        n_points_select,
        resolution,
        update_button,
        x_select,
        y_select,
    )


@app.cell(hide_code=True)
def _(mo):
    interaction_switch = mo.ui.switch(label= "Change modes: `zoom` or `select`")
    return (interaction_switch,)


@app.cell(hide_code=True)
def _(interaction_switch, mo):
    _toggle_value = "::lucide:square-dashed-mouse-pointer:: **select** mode " if interaction_switch.value else "::lucide:scan-search:: **zoom** mode"

    mo.vstack([interaction_switch, mo.md(f"You are in: {_toggle_value}")])
    return


@app.cell(hide_code=True)
def _(
    adata,
    alt,
    grid_subsample,
    log_x,
    log_y,
    mo,
    n_points_select,
    resolution,
    update_button,
    x_select,
    y_select,
):
    alt.data_transformers.enable('default', max_rows=None)

    def sample_df(input_data, metric_x, metric_y, n: int, trigger: int, nbins: int, x_zoom, y_zoom):
        df = input_data.obs[[metric_x, metric_y]].dropna().reset_index()
        return grid_subsample(
            df,
            x=metric_x,
            y=metric_y,
            xmin=x_zoom[0],
            xmax=x_zoom[1],
            ymin=y_zoom[0],
            ymax=y_zoom[1],
            target_total=n,
            n_bins=nbins,
        )

    # Min and Max original dataset
    x_min, x_max = adata.obs[x_select.value].dropna().quantile([0.01, 0.99])
    y_min, y_max = adata.obs[y_select.value].dropna().quantile([0.01, 0.99])


    # Trigger re-sampling on button press
    df = sample_df(
        adata,
        x_select.value,
        y_select.value,
        n_points_select.value,
        update_button.value,
        resolution.value,
        [x_min, x_max],
        [y_min, y_max]
    )



    # Control the scales
    _x_scale = "log" if log_x.value else "linear"
    _y_scale = "log" if log_y.value else "linear"

    brush_sel = alt.selection_interval(encodings=["x", "y"], name="brush")

    _x_format_scale = ".2s"#axis_format(df[x_select.value].dropna().values)
    _y_format_scale = ".2s"#axis_format(df[y_select.value].dropna().values)

    # Main scatter plot
    _scatter_base = (
        alt.Chart(df)
        .mark_point(filled=True)
        .encode(
            x=alt.X(
                f"{x_select.value}:Q",
                title=x_select.value,
                axis=_x_format_scale,
                scale=alt.Scale(type=f"{_x_scale}"),
            ),
            y=alt.Y(
                f"{y_select.value}:Q",
                title=y_select.value,
                axis=_y_format_scale,
                scale=alt.Scale(type=f"{_y_scale}"),
            ),
            tooltip=[
                alt.Tooltip("index:N", title="Barcode"),
                x_select.value,
                y_select.value,
            ],
        )
        .add_params(brush_sel)
        .properties(width=600, height=300)
    )
    # X-axis marginal
    _hist_x_base = (
        alt.Chart(df)
        .mark_bar(opacity=0.3, binSpacing=0)
        .encode(
            x=alt.X(f"{x_select.value}:Q", bin=alt.Bin(maxbins=40), title=f"{x_select.value}"),
            y=alt.Y("count():Q", title=None),
        )
        .properties(width=600, height=60)
    )
    # Y-axis marginal
    _hist_y_base = (
        alt.Chart(df)
        .mark_bar(opacity=0.3, binSpacing=0)
        .encode(
            y=alt.X(f"{y_select.value}:Q", bin=alt.Bin(maxbins=40), title=f"{y_select.value}"),
            x=alt.Y("count():Q", title=None),
        )
        .properties(width=80, height=300)
    )

    chart_with_marginals = alt.vconcat(
        _hist_x_base,
        alt.hconcat(
            _scatter_base,
            _hist_y_base
        ).resolve_scale(y='shared')
    ).resolve_scale(x='shared')

    chart_with_marginals_selection = mo.ui.altair_chart(chart_with_marginals)
    #chart_with_marginals_selection
    _hist_x_base & (_scatter_base | _hist_y_base)
    return (
        brush_sel,
        chart_with_marginals,
        chart_with_marginals_selection,
        df,
        sample_df,
        x_max,
        x_min,
        y_max,
        y_min,
    )


@app.cell
def _(adata, snap):
    data_filtered = snap.pp.filter_cells(adata, min_counts=500, min_tsse=3, max_counts=10000)
    return (data_filtered,)


@app.cell
def _(adata, snap):
    snap.pp.add_tile_matrix(adata)
    return


@app.cell
def _(adata, snap):
    snap.pp.select_features(adata, n_features=250000)
    return


@app.cell
def _(adata):
    adata.var["selected"].value_counts()
    return


@app.cell
def _(adata, snap):
    snap.tl.spectral(adata)
    return


@app.cell
def _(adata, snap):
    snap.tl.umap(adata)
    return


@app.cell
def _(adata, snap):
    snap.pp.knn(adata)
    return


@app.cell
def _(adata, snap):
    snap.tl.leiden(adata)
    return


@app.cell(hide_code=True)
def _(adata, alt, mo, pd):
    alt.data_transformers.enable('default')
    filtered_df = adata[adata.obs["nucleosome_signal"] > 2,]
    # Create dataframe
    umap_df = pd.DataFrame(filtered_df.obsm["X_umap"], columns=["UMAP1", "UMAP2"])
    umap_df["leiden"] = filtered_df.obs["leiden"].values.astype(str)
    umap_df["barcode"] = filtered_df.obs["barcode"].values
    umap_df["n_fragment"] = filtered_df.obs["n_fragment"].values
    umap_df["nucleosome_signal"] = filtered_df.obs["nucleosome_signal"].values

    # Create a multi-select for leiden clusters
    interval = alt.selection_interval()

    # Selection for cluster filtering
    cluster_select = alt.selection_multi(
        fields=["leiden"],
        bind="legend",
        value=None
    )

    # Base chart with n_fragment color
    main_layer = alt.Chart(umap_df).mark_circle(size=20).encode(
        x=alt.X("UMAP1:Q", title="UMAP 1"),
        y=alt.Y("UMAP2:Q", title="UMAP 2"),
        color=alt.Color("n_fragment:Q", scale=alt.Scale(scheme="viridis")),
        tooltip=["barcode:N", "leiden:N", "n_fragment:Q"],
        opacity=alt.value(0.8)
    )

    # Dummy layer for legend display only
    legend_layer = alt.Chart(umap_df).mark_circle(opacity=0).encode(
        color=alt.Color("leiden:N", title="Leiden Cluster")
    ).add_params(
        cluster_select
    )

    # Combine both layers
    umap_plot = (main_layer).properties(
        width=600,
        height=500,
        title="UMAP Colored by n_fragment, Filtered by Leiden (Legend)"
    )

    # Show in Marimo
    umap_chart = mo.ui.altair_chart(
        umap_plot,
        chart_selection=True,
        legend_selection=True
    )
    umap_chart
    return (
        cluster_select,
        filtered_df,
        interval,
        legend_layer,
        main_layer,
        umap_chart,
        umap_df,
        umap_plot,
    )


@app.cell
def _(adata, alt, mo, pd, umap_chart):
    alt.data_transformers.disable_max_rows()
    _val = adata.obsp['distances'][umap_chart.value.index].data
    _nbr = adata.obsp['distances'][umap_chart.value.index].indices
    _labels = adata[_nbr,].obs["leiden"]
    _frag = adata[_nbr,].obs["n_fragment"]
    _df = pd.DataFrame({"distances": _val, "neighbor_id": _nbr, "leiden": _labels, "n_fragment": _frag})
    _chart = (
        alt.Chart(_df)
        .mark_line(opacity=0.7)
        .encode(
            x=alt.X("distances:Q", bin=alt.Bin(maxbins=40), title="KNN distances"),
            y=alt.Y("count():Q", stack=None, title="Count"),
            color=alt.Color("leiden:N", title="Leiden cluster"),
        )
        .properties(
            width=250,
            height=300,
            title="Histogram of KNN Distances"
        )
    )

    _chart_bar = (
        alt.Chart(_df)
        .mark_bar(opacity=0.7)
        .encode(
            x=alt.X("leiden:N", bin=alt.Bin(maxbins=40), title="Leiden cluster"),
            y=alt.Y("count():Q", title="Count"),
            color=alt.Color("leiden:N", title="Leiden cluster"),
        )
        .properties(
            width=250,
            height=300,
            title="Leiden cluster label in neighbors"
        )
    )
    _chart_frag = (
        alt.Chart(_df)
        .mark_line(opacity=0.7)
        .encode(
            x=alt.X("n_fragment:N", bin=alt.Bin(maxbins=40), title="Number of Fragments"),
            y=alt.Y("count():Q", stack=None, title="Count"),
            color=alt.Color("leiden:N", title="Leiden cluster"),
        )
        .properties(
            width=250,
            height=300,
            title="Number of fragments in neighbors"
        )
    )
    mo.ui.altair_chart(alt.hconcat(_chart, _chart_bar,_chart_frag))
    return


@app.cell
def _(adata, np):
    regions = adata.var["selected"]
    #regions = adata.var_names
    vec1 = np.asarray(adata[5, regions].X.todense()).flatten()
    vec2 = np.asarray(adata[100, regions].X.todense()).flatten()
    np.corrcoef(vec1, vec2, )[0,1]
    return regions, vec1, vec2


@app.cell
def _(vec1, vec2):
    ((vec1 == 1) & (vec2 == 0)).sum()
    return


@app.cell(hide_code=True)
def _(Counter, alt, mo, pd):
    # Plot histogram from list of values
    def histogram_from_list(values, xlab="X", title="", zoom=False):
        # Fast counting of exact insertion sizes
        counts = Counter(values)

        df = pd.DataFrame.from_dict(counts, orient='index').reset_index()
        df.columns = ['x', 'counts']

        _chart = (
            alt.Chart(df)
            .mark_bar()
            .encode(
                x=alt.X(
                    "x:Q",
                    title=f"{xlab}",
                ),
                y=alt.Y(
                    "counts:Q",
                    title="Counts",
                    axis=alt.Axis(
                        format='.2s',
                        gridDash=[0,0],
                    ),
                )
            )
            .properties(
                title=f"{title}",
            )
        )
        # Allow zoom if requested
        if zoom:
            _chart = _chart.add_params(alt.selection_interval(bind='scales'))

        return mo.ui.altair_chart(
            _chart,
            chart_selection=False,
            legend_selection=False,
        )
    return (histogram_from_list,)


@app.cell(hide_code=True)
def _(alt, mo, pd):
    # Function to produce the knee plot.
    def knee_plot(df):
        brush = alt.selection_interval(encodings=["x"])

        _chart = (
            alt.Chart(df)
            .mark_line()
            .transform_window(
                sort=[alt.SortField("n_fragment", order="descending")],
                index="rank()"
            )
            .encode(
                x=alt.X(
                    "index:Q",
                    title="Barcodes (sorted by number of fragments)",
                    scale=alt.Scale(type="log"),
                    axis=alt.Axis(
                        gridDash=[2, 2],
                    )
                ),
                y=alt.Y(
                    "n_fragment:Q",
                    title="Number of Fragments", 
                    scale=alt.Scale(type="log"),
                    axis=alt.Axis(
                        format='.2s',
                        gridDash=[2, 2],
                    ),
                ),
                tooltip=["index:Q", "n_fragment:Q"]
            )
            .add_params(brush)
        )

        # Add horizontal rule at 500
        _threshold_line = alt.Chart(pd.DataFrame({"y": [500]})).mark_rule(
            strokeDash=[4, 2],
            color="black"
        ).encode(y="y:Q") 

        return mo.ui.altair_chart(
            _chart + _threshold_line,
            chart_selection=False,
            legend_selection=False,
            label="Barcode ranked by number of Fragments",
        )
    return (knee_plot,)


@app.cell(hide_code=True)
def _(alt, mo, np, pd):
    # Function to produce the TSS profile
    def tss_profile_plot(profile):
        # Compute the average signal at the flanking regions(200bp in total)
        scaling_factor = np.mean(np.concatenate([profile[0:100], profile[-100:]]))
        # Rescale the profile
        normalized_profile = profile/scaling_factor

        # Create a dictionary
        tss_dict = {pos: signal for pos, signal in zip(range(-2000, 2001), normalized_profile)}

        # Convert it to a dataframe for plotting
        tss_df = pd.DataFrame.from_dict(tss_dict, orient='index', columns=['TSS_profile']).reset_index()
        tss_df.columns = ['position', 'TSS_profile']

        chart = (
            alt.Chart(tss_df)
            .mark_line()
            .encode(
                x=alt.X(
                    "position:Q",
                    title="Distance from TSS (bp)",
                    scale=alt.Scale(type="linear"),
                    axis=alt.Axis(gridDash=[0,0])
                ),
                y=alt.Y(
                    "TSS_profile:Q",
                    title="TSS Enrichment",
                    axis=alt.Axis(gridDash=[4, 4])
                )
            )
        )


        return mo.ui.altair_chart(
            chart,
            label="TSS Enrichment Profile"
        )
    return (tss_profile_plot,)


@app.cell(hide_code=True)
def _(alt, mo, pd):
    # Function to produce the fragment size plot
    def fragment_size_plot(profile):
        # Create a dictionary
        sizes_dict = {pos: signal for pos, signal in zip(range(1001), profile)}

        # Convert it to a dataframe for plotting
        sizes_dict = pd.DataFrame.from_dict(sizes_dict, orient='index', columns=['Counts']).reset_index()
        sizes_dict.columns = ['Fragment_size', 'Counts']

        chart = (
            alt.Chart(sizes_dict)
            .mark_line()
            .encode(
                x=alt.X(
                    "Fragment_size:Q",
                    title="Fragment size (bp)",
                    scale=alt.Scale(type="linear"),
                    axis=alt.Axis(gridDash=[0,0])
                ),
                y=alt.Y(
                    "Counts:Q",
                    title="Counts",
                    axis=alt.Axis(gridDash=[4, 4], format='.2s')
                )
            )
        )

        # Define reference fragment sizes
        ref_lines = pd.DataFrame({
            "label": ["Mono", "Di", "Tri"],
            "size": [147, 294, 441]
        })

        # Vertical rule marks
        nucleosome_lines = alt.Chart(ref_lines).mark_rule(color="gray", strokeDash=[4, 4]).encode(
            x=alt.X("size:Q"),
            tooltip=["label:N", "size:Q"]
        )

        # Optional labels
        labels = alt.Chart(ref_lines).mark_text(align="left", dx=5, dy=-5, color="gray").encode(
            x="size:Q",
            text="label:N"
        )


        return mo.ui.altair_chart(
             (chart + nucleosome_lines + labels).configure(
                axis=alt.AxisConfig(
                tickSize=3,
                grid=False,
                labelFontSize=12,
                titleFontSize=14,
                format='.2s'
            ),
            view=alt.ViewConfig(
                stroke=None        # remove border around chart
            ),
            title=alt.TitleConfig(
                fontSize=16,
                anchor="start"
            )
        ),
            label="Fragment size distribution"
        )
    return (fragment_size_plot,)


@app.cell(hide_code=True)
def _(alt):
    # Helper: set percent format if variable looks like it's in [0, 1]
    def axis_format(values):
        if (values.min() >= 0) and (values.max() <= 1):
            return alt.Axis(format=".0%")
        else:
            return alt.Axis(format=".2s")
    return (axis_format,)


@app.cell(hide_code=True)
def _(List):
    def get_insertion_sizes(data, barcode_list: List[str]) -> List[int]:
        """
        Return all insertion sizes (fragment lengths) for a specific list of barcodes
        from a snapATAC2 AnnData object.

        Args:
            data: AnnData object created by snapATAC2.
            barcode_list (List[str]): List of barcodes to query.

        Returns:
            List[int]: All insertion sizes (one list across all specified barcodes).
        """
        # Get the indices for the selected barcodes
        target_indices = data.obs.index.get_indexer(barcode_list)

        # Access sparse matrix of fragments
        csr_matrix = data.obsm["fragment_paired"]

        # Collect all fragment lengths
        insertion_sizes = []
        for i in target_indices:
            insertion_sizes.extend(csr_matrix[i,].data)

        return insertion_sizes
    return (get_insertion_sizes,)


@app.cell(hide_code=True)
def _(pd):
    # Define grid for subsample
    def grid_subsample(df, x, y, xmin, xmax, ymin, ymax, target_total=5000, n_bins=40):
        # Step 1: Clip to zoom window
        df = df[(df[x] >= xmin) & (df[x] <= xmax) & (df[y] >= ymin) & (df[y] <= ymax)].copy()

        # Step 2: Bin into grid
        df["x_bin"] = pd.cut(df[x], bins=n_bins, labels=False)
        df["y_bin"] = pd.cut(df[y], bins=n_bins, labels=False)

        # Step 3: Group by grid cell
        groups = df.groupby(["x_bin", "y_bin"])

        # Step 4: Determine how many to sample from each cell
        total_points = len(df)
        if total_points <= target_total:
            return df  # no need to subsample

        # Distribute target samples proportionally to cell counts
        samples_per_cell = (groups.size() / total_points * target_total).astype(int)

        # Step 5: Subsample within each grid cell
        subsampled = []
        for (cell_idx, group), n_sample in zip(groups, samples_per_cell):
            if n_sample > 0:
                subsampled.append(group.sample(min(len(group), n_sample)))

        result = pd.concat(subsampled).reset_index(drop=True)
        return result
    return (grid_subsample,)


@app.cell(hide_code=True)
def _(insertion_sizes, mo, np):
    mo.stop(True)
    #insertion_sizes = get_insertion_sizes(data, selected_barcodes)
    # Counts nucleosome categories
    # Define the bin edges
    _bins = [0, 120, 180, 350, 600, np.inf]
    # Define labels
    _labels = [
        "subnucleosomal (<120)",
        "mononucleosome (120–180)",
        "dinucleosome (180–350)",
        "trinucleosome (350–600)",
        "large (>600)"
    ]

    _counts, _ = np.histogram(insertion_sizes, bins=_bins)

    _cards = [
        mo.stat(
            label=label.title(),
            value=_counts[idx],
            bordered=True,
        )
        for idx, label in enumerate(_labels)
    ]
    mo.vstack(
        [
            mo.md(f"###::lucide:ruler:: **Nucleosome**'s Statistics"),
            mo.hstack(_cards,  align="center"),
        ]
    )
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
