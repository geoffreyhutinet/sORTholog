import plotly.io as pio
import plotly.express as px
import plotly
import pandas as pd
import polars as pl
import numpy as np
import sys, os
from typing import List

sys.stderr = sys.stdout = open(snakemake.log[0], "w")

##########################################################################

def kl_divergence(p: np.ndarray, q: np.ndarray) -> float:
    """
    Compute the Kullback-Leibler (KL) divergence between two probability distributions.

    Args:
        p (np.ndarray): The true/reference probability distribution.
        q (np.ndarray): The approximated/sampled probability distribution.

    Returns:
        float: The computed KL divergence score.
    """
    return float(np.sum(np.where(p != 0, p * np.log(p / q), 0)))

##########################################################################

def get_histogram(dataframe: pd.DataFrame, on: str) -> np.ndarray:
    """
    Get the normalized density histogram distribution of a given variable.

    Args:
        dataframe (pd.DataFrame): The input Pandas DataFrame containing the data.
        on (str): The column name to compute the histogram distribution for.

    Returns:
        np.ndarray: A normalized array representing the density distribution across 20 bins.
    """
    hist2normalize, bins = np.histogram(
        dataframe[on].to_numpy(), bins=np.linspace(0, 100, 21)
    )
    hist_sum = np.sum(hist2normalize)
    normalizer = lambda x: x / hist_sum
    return normalizer(hist2normalize)

##########################################################################

def reduction_data(
    dataframe: pd.DataFrame, limit_value: int, round_value: int
) -> pd.DataFrame:
    """
    Compute a reduced DataFrame that minimizes KL divergence from the original data distribution.
    
    This ensures the UI remains responsive by sampling the data down to a manageable size 
    without distorting the visual density of the scatter plots.

    Args:
        dataframe (pd.DataFrame): The full, original DataFrame to be down-sampled.
        limit_value (int): The maximum number of points allowed before reduction triggers.
        round_value (int): Decimal precision for rounding the KL divergence scores.

    Returns:
        pd.DataFrame: The sampled, reduced DataFrame preserving the statistical distribution.
    """
    kldf = pd.DataFrame(
        (
            np.logspace(
                start=np.log10(limit_value), stop=np.log10(dataframe.shape[0]), num=200
            )
        ),
        columns=["n"],
    )
    kldf["n"] = kldf.n.apply(lambda x: round(x))

    for variable in ["pident", "coverage"]:
        hist = get_histogram(dataframe, variable)
        kldf[variable] = round(
            kldf.n.apply(
                lambda x: kl_divergence(
                    get_histogram(dataframe.sample(n=x), variable), hist
                )
            ),
            round_value,
        )

    kldf.set_index("n", inplace=True)
    min_pident = kldf.pident.idxmin()
    min_coverage = kldf.coverage.idxmin()

    return dataframe.sample(n=max(min_pident, min_coverage))

##########################################################################

def dataframe_reduction(
    df_list: List[str], max_number: int, round_value: int
) -> List[pd.DataFrame]:
    """
    Load, deduplicate, and optimally reduce a list of alignment tables.
    
    Optimized data reduction:
    Uses Polars (pl) to rapidly read and deduplicate I/O bottlenecks,
    then casts to Pandas (pd) for KL divergence numpy integration and Plotly plotting.

    Args:
        df_list (List[str]): List of file paths to the tabular alignment data.
        max_number (int): The maximum number of rows permitted before data reduction triggers.
        round_value (int): Precision rounding value for KL divergence sampling.

    Returns:
        List[pd.DataFrame]: A list of clean, reduced Pandas DataFrames ready for 2D/3D Plotly rendering.
    """
    df2return = []

    for df2reduce_file in df_list:
        # 1. High speed Polars load
        df2reduce = pl.read_csv(
            df2reduce_file,
            separator="\t",
            dtypes={
                "protein1": pl.String,
                "protein2": pl.String,
                "pident": pl.Float64,
                "evalue": pl.Float64,
                "coverage": pl.Float64,
                "fam": pl.String,
            },
        )

        # 2. Polars rapid duplicate drop
        df2reduce_drop = df2reduce.unique(subset=["pident", "coverage", "fam"])

        # 3. Cast to pandas for sampling & plotting logic
        pdf2reduce_drop = df2reduce_drop.to_pandas()

        if pdf2reduce_drop.shape[0] > max_number and max_number:
            pdf2reduce_drop = reduction_data(
                pdf2reduce_drop, max_number, round_value
            ).reset_index()

        seed = pdf2reduce_drop.fam[0].split("family_")[-1]
        pdf2reduce_drop["seed"] = seed

        pdf2reduce_drop.replace(f"in_family_{seed}", "Both in the family", inplace=True)
        pdf2reduce_drop.replace(
            f"out_family_{seed}", "Only one in the family", inplace=True
        )

        df2return.append(pdf2reduce_drop)

    return df2return

##########################################################################

def scatter2D_plotly(
    all_df_fam: List[pd.DataFrame],
    name_tmp: str = "tmp_interactive_scatter.html",
) -> str:
    """
    Generate an interactive 2D scatter plot (Identity vs Coverage) for multiple seed families.

    Each DataFrame must contain: ['protein1', 'protein2', 'pident', 'evalue', 'coverage', 'fam']
    The plot includes marginal histograms and dropdown menus to toggle between different seed families.

    Args:
        all_df_fam (List[pd.DataFrame]): List of processed DataFrames to plot.
        name_tmp (str, optional): The temporary HTML filename to write the plot to. Defaults to "tmp_interactive_scatter.html".

    Returns:
        str: The file path to the generated temporary HTML plot.
    """
    list_trace = []
    all_seeds = []
    index = 0

    for df_fam in all_df_fam:
        seed = df_fam.seed[0]
        all_seeds.append(seed)
        list_trace += [seed] * df_fam.fam.unique().shape[0] * 3

        tmp_fig = px.scatter(
            df_fam,
            x="pident",
            y="coverage",
            color="fam",
            marginal_x="histogram",
            marginal_y="histogram",
            color_discrete_map={
                "Only one in the family": "#E41A1C",
                "Both in the family": "#377EB8",
            },
            labels={"fam": "Pair of proteins"},
            category_orders={"fam": ["Only one in the family", "Both in the family"]},
            custom_data=["protein1", "protein2", "evalue"],
        )

        tmp_fig_drop = px.scatter(
            df_fam,
            x="pident",
            y="coverage",
            color="fam",
            marginal_x="histogram",
            marginal_y="histogram",
            color_discrete_map={
                "Only one in the family": "#E41A1C",
                "Both in the family": "#377EB8",
            },
            labels={"fam": "Pair of proteins"},
            category_orders={"fam": ["Only one in the family", "Both in the family"]},
            custom_data=["protein1", "protein2", "evalue"],
        )

        i = 0
        for data in tmp_fig.data:
            if i == 0 or i == 3:
                data["customdata"] = tmp_fig_drop.data[i]["customdata"]
                data["x"] = tmp_fig_drop.data[i]["x"]
                data["y"] = tmp_fig_drop.data[i]["y"]
                data["hovertemplate"] = "<br>".join([
                    "Protein 1 id: %{customdata[0]}",
                    "Protein 2 id: %{customdata[1]}",
                    "Percentage of identity: %{x}%",
                    "Coverage: %{y}%",
                    "E-value: %{customdata[2]}",
                ])
            elif i == 1 or i == 4:
                data["hovertemplate"] = "<br>".join([
                    "Percentage of identity: %{x}%",
                    "Number: %{y}",
                ])
            else:
                data["hovertemplate"] = "<br>".join([
                    "Coverage: %{y}%",
                    "Number: %{x}",
                ])
            i += 1

        for data in tmp_fig.data:
            if index == 0:
                data["visible"] = True
                fig = tmp_fig
            else:
                data["visible"] = False
                fig.add_trace(data)
        index += 1

    list_button = []
    for seed in all_seeds:
        list_button.append(
            dict(
                label=seed,
                method="update",
                args=[
                    {"visible": [i == seed for i in list_trace]},
                    {
                        "title": f"{seed} familly".capitalize(),
                        "title_x": 0.5,
                    },
                ],
            )
        )

    fig.update_layout(
        updatemenus=[
            dict(
                active=0,
                buttons=list(list_button),
                bordercolor="#BEC8D9",
                type="dropdown",
                direction="down",
                showactive=True,
                y=0.9,
                x=-0.05,
            )
        ]
    )

    fig.update_layout(xaxis_title="Percentage of identity", yaxis_title="Coverage")
    fig.update_layout(title={"text": f"{all_seeds[0]} familly".capitalize(), "font": {"size": 30}})
    fig.update_layout(title_x=0.5)

    plotly.offline.plot(fig, auto_open=False, filename=name_tmp)
    return name_tmp

##########################################################################

def scatter3D_plotly(
    all_fam_df: List[pd.DataFrame],
    name_tmp: str = "tmp_interactive_scatter3D.html",
) -> str:
    """
    Generate an interactive 3D scatter plot (Identity vs Coverage vs E-value) for seed families.

    Features dropdown menus to toggle seed families and buttons to switch the E-value axis 
    between linear and logarithmic scales.

    Args:
        all_fam_df (List[pd.DataFrame]): List of processed DataFrames to plot.
        name_tmp (str, optional): The temporary HTML filename to write the plot to. Defaults to "tmp_interactive_scatter3D.html".

    Returns:
        str: The file path to the generated temporary HTML plot.
    """
    list_trace = []
    all_seeds = []
    index = 0

    for df_fam in all_fam_df:
        seed = df_fam.seed[0]
        all_seeds.append(seed)
        list_trace += [seed] * df_fam.unique().shape[0] if hasattr(df_fam, 'fam') else [seed] * df_fam.fam.unique().shape[0]

        tmp_fig = px.scatter_3d(
            df_fam,
            x="pident",
            y="coverage",
            z="evalue",
            color="fam",
            color_discrete_map={
                "Only one in the family": "#E41A1C",
                "Both in the family": "#377EB8",
            },
            labels={"fam": "Pair of proteins"},
            category_orders={"fam": ["Only one in the family", "Both in the family"]},
            custom_data=["protein1", "protein2", "evalue"],
        )

        tmp_fig.update_scenes(zaxis={"exponentformat": "e"})

        tmp_fig.update_traces(
            hovertemplate="<br>".join([
                "Protein 1 id: %{customdata[0]}",
                "Protein 2 id: %{customdata[1]}",
                "Percentage of identity: %{x}%",
                "Coverage: %{y}%",
                "E-value: %{z}",
            ])
        )

        for data in tmp_fig.data:
            if index == 0:
                data["visible"] = False
                fig = tmp_fig
            else:
                data["visible"] = False
                fig.add_trace(data)
        index += 1

    list_button = []
    for seed in ["(no seed)"] + all_seeds:
        if seed == "(no seed)":
            list_button.append(
                dict(
                    label=seed,
                    method="update",
                    args=[
                        {"visible": [i == seed for i in list_trace]},
                        {
                            "title": f"Choose a family of seed to see the distribution.<br>WARNING:: Depending on your dataset you may need lot of memory",
                            "title_x": 0.5,
                        },
                    ],
                )
            )
        else:
            list_button.append(
                dict(
                    label=seed,
                    method="update",
                    args=[
                        {"visible": [i == seed for i in list_trace]},
                        {
                            "title": f"{seed} familly".capitalize(),
                            "title_x": 0.5,
                        },
                    ],
                )
            )

    list_button2 = []
    for ztype in ["linear", "log"]:
        list_button2.append(
            dict(label=ztype, method="relayout", args=[{"scene.zaxis.type": ztype}])
        )

    fig.update_layout(
        updatemenus=[
            dict(
                active=0,
                buttons=list(list_button),
                bordercolor="#BEC8D9",
                type="dropdown",
                direction="down",
                showactive=True,
                y=0.8,
                x=-0.05,
            ),
            dict(
                active=0,
                buttons=list(list_button2),
                bordercolor="#BEC8D9",
                type="buttons",
                direction="left",
                showactive=True,
                y=0.9,
                x=-0.05,
            ),
        ]
    )

    fig.update_layout(
        scene=dict(xaxis_title="Percentage of identity", yaxis_title="Coverage", zaxis_title="E-value")
    )
    
    fig.update_layout(
        title={
            "text": f"Choose a family of seed to see the distribution.<br>WARNING:: Depending on your dataset you may need lot of memory",
            "font": {"size": 30},
        },
        annotations=[
            dict(text="Evalue axis scale", x=-0.135, y=0.93, align="left", showarrow=False),
            dict(text="Seeds", x=-0.13, y=0.83, showarrow=False),
        ],
    )

    fig.update_layout(title_x=0.5)
    plotly.offline.plot(fig, auto_open=False, filename=name_tmp)
    return name_tmp

##########################################################################

def fig2html(
    plot2D_file: str, plot3D_file: str, report: str, css: str = snakemake.params.css
) -> None:
    """
    Compile the individual 2D and 3D Plotly HTML snippets into a final, styled dashboard.

    Reads the raw HTML plots, strips unnecessary wrapper tags, and injects the core 
    interactive scripts directly into a custom Bootstrap template.

    Args:
        plot2D_file (str): File path to the temporary 2D Plotly HTML snippet.
        plot3D_file (str): File path to the temporary 3D Plotly HTML snippet.
        report (str): The final target output path for the complete HTML dashboard.
        css (str, optional): Path to the custom CSS stylesheet. Defaults to snakemake.params.css.
    """
    plot2D = ""
    plot3D = ""
    begin = False

    with open(plot2D_file, "r", encoding="utf8") as r_file:
        for line in r_file:
            split_line = line.split()
            if line.strip().startswith("<script"):
                plot2D += line
                begin = True
            elif split_line[-1] == "</div>" and split_line[-2] == "</script>":
                plot2D += line.replace("</div>", "")
                begin = False
            elif begin:
                plot2D += line

    with open(plot3D_file, "r", encoding="utf8") as r_file:
        for line in r_file:
            split_line = line.split()
            if line.strip().startswith("<script"):
                plot3D += line
                begin = True
            elif split_line[-1] == "</div>" and split_line[-2] == "</script>":
                plot3D += line.replace("</div>", "")
                begin = False
            elif begin:
                plot3D += line

    with open(css, "r", encoding="utf8") as r_file:
        css_string = r_file.read()

    html_start = (
        """
    <!DOCTYPE html>
    <html lang="en">
        
        <head>
            <title>sORTholog's distribution thresholds dashboard</title>
            <meta charset="utf-8">
            <meta name="viewport" content="width=device-width, initial-scale=1.0">
            <meta http-equiv="X-UA-Compatible" content="IE=edge">
            <link rel="stylesheet" href="https://maxcdn.bootstrapcdn.com/bootstrap/4.0.0/css/bootstrap.min.css" xintegrity="sha384-Gn5384xqQ1aoWXA+058RXPxPg6fy4IWvTNh0E263XmFcJlSAwiGgFAW/dAiS6JXm" crossorigin="anonymous">
            <style type="text/css" media="screen">
                """
        + css_string
        + """
            </style>
            <script src="https://use.fontawesome.com/releases/v5.0.13/js/solid.js" xintegrity="sha384-tzzSw1/Vo+0N5UhStP3bvwWPq+uvzCMfrN1fEFe+xBmv1C/AtVX5K0uZtmcHitFZ" crossorigin="anonymous"></script>
            <script src="https://use.fontawesome.com/releases/v5.0.13/js/fontawesome.js" xintegrity="sha384-6OIrr52G08NpOFSZdxxz1xdNSndlD4vdcf/q2myIUVO0VsqaGHJsB0RaBE01VTOY" crossorigin="anonymous"></script>
        </head>
        <body>
        <div class="wrapper">
            <nav id="sidebar">
                <div class="sidebar-header"><h3>Table of contents</h3></div>
                <ul class="list-unstyled components">
                    <li><a href="#Plot2D">Plot2D: Percentage identity vs Coverage</a></li>
                    <li><a href="#Plot3D">Plot3D: Percentage identity vs Coverage vs E-value</a></li>
                </ul>
            </nav>
            <div id="content">
                <nav class="navbar navbar-expand-lg navbar-light bg-light">
                    <div class="container-fluid">
                        <button type="button" id="sidebarCollapse" class="navbar-btn">
                            <span></span><span></span><span></span>
                        </button>
                    </div>
                </nav>
                <h4><small>Plot 2D</small></h4>
                    <hr>
                    <h2 id="Plot2D">Distribution of the seed&apos;s family hits : 2D plot</h2>
                        <span class="fa fa-list-alt"></span> Description of the plot:
                         <ul>
                          <li>Family: This term is use to refer to your seed and all the sequences annotated as ortholog using your thresholds</li>
                          <li>In family: Refer to pairs of proteins that are both inside the seed family</li>
                          <li>Out family: Refer to pairs of proteins with only one is inside the seed family</li>
                          <br>
                          This plot shows the population of pair of hits from the sequence search. Each point represent a pair of 
                          two proteins. The hits are plot using the percentage of identity against the coverage of the alignment of the two proteins.
                        </ul> 
                        <br>
                        <h5><span class="badge badge-danger">Pair containing protein outside of the seed family</span> <span class="badge badge-primary">Both proteins inside the seed family</span></h5>
                        <br><br>
                        <div class=plot_html>
                            <script type="text/javascript">window.PlotlyConfig = {MathJaxConfig: 'local'};</script>
                            """
        + plot2D
        + """
                        </div>                
                        <br><br>
                <h4><small>Plot 3D</small></h4>
                    <hr>
                    <h2 id="Plot3D">Distribution of the seed&apos;s family hits : 3D plot</h2>
                        <span class="fa fa-list-alt"></span> Description of the plot:
                         <ul>
                          <li>Family: This term is use to refer to your seed and all the sequences annotated as ortholog using your thresholds</li>
                          <li>In family: Refer to pairs of proteins that are both inside the seed family</li>
                          <li>Out family: Refer to pairs of proteins with only one is inside the seed family</li>
                          <br>
                          This plot shows the population of pair of hits from the sequence search. Each point represent a pair of 
                          two proteins. The hits are plot using the percentage of identity against the coverage against the e-value of the alignment.
                          <br><br>
                          <i class="fas fa-exclamation-triangle"></i> WARNING:: This plot is memory consuming be sure to have enough memory to handle it
                        </ul> 
                        <br>                    
                        <h5><span class="badge badge-danger">Pair containing protein outside of the seed family</span> <span class="badge badge-primary">Both proteins inside the seed family</span></h5>
                        <br><br>
                        <div class=plot_html>
                            <script type="text/javascript">window.PlotlyConfig = {MathJaxConfig: 'local'};</script>
                            """
        + plot3D
        + """
                        </div>
                        <br><br><hr>
            </div>
            <script src="https://code.jquery.com/jquery-3.3.1.slim.min.js" crossorigin="anonymous"></script>
            <script src="https://cdnjs.cloudflare.com/ajax/libs/popper.js/1.14.0/umd/popper.min.js" crossorigin="anonymous"></script>
            <script src="https://stackpath.bootstrapcdn.com/bootstrap/4.1.0/js/bootstrap.min.js" crossorigin="anonymous"></script>
            <script type="text/javascript">
                $(document).ready(function () {
                    $('#sidebarCollapse').on('click', function () {
                        $('#sidebar').toggleClass('active');
                        $(this).toggleClass('active');
                    });
                });
            </script>
        </body>
    </html>
    """
    )

    with open(report, "w") as w_file:
        w_file.write(html_start)

    os.remove(plot2D_file)
    os.remove(plot3D_file)

##########################################################################

pio.templates.default = "plotly"

all_fam_df = dataframe_reduction(
    snakemake.input, snakemake.params["min_lines"], snakemake.params["round_value"]
)
tmp_plot2D = scatter2D_plotly(all_fam_df)
tmp_plot3D = scatter3D_plotly(all_fam_df)

fig2html(tmp_plot2D, tmp_plot3D, snakemake.output[0])