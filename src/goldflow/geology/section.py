"""Interactive longitudinal projection of optional context onto the main stem."""

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy.interpolate import RegularGridInterpolator
from shapely.geometry import Point

from goldflow.core.models import DrainageNetwork, GeologicalModel, GeophysicalSurvey, TerrainModel

from . import _trace, bedrock_contact, centerline


def plot(
    terrain: TerrainModel,
    network: DrainageNetwork,
    model: GeologicalModel,
    survey: GeophysicalSurvey | None,
) -> go.Figure:
    line = centerline(network)
    s = np.linspace(0, line.length, 500)
    yx = [(p.y, p.x) for p in (line.interpolate(d) for d in s)]
    rows = 2 if survey else 1
    fig = make_subplots(
        rows=rows,
        cols=1,
        shared_xaxes=True,
        vertical_spacing=0.08,
        row_heights=[0.7, 0.3] if survey else [1],
    )
    for name, grid, color in [
        ("Ground", terrain.elevation, "#167469"),
        ("Bedrock · IDW", model.bedrock_m, "#8C5E37"),
    ]:
        if grid is not None:
            z = RegularGridInterpolator((terrain.y, terrain.x), grid, bounds_error=False)(yx)
            fig.add_trace(
                go.Scatter(
                    x=s,
                    y=z,
                    name=name,
                    mode="lines",
                    line={"color": color, "width": 2.5},
                    hovertemplate="%{x:.1f} m · %{y:.2f} m",
                ),
                row=1,
                col=1,
            )
    colors = {
        "bedrock": "#514942",
        "gravel": "#D29335",
        "clay": "#BC614F",
        "till": "#687D9C",
        "sand": "#E9C777",
        "pebble gravel": "#C89130",
        "cobble gravel": "#E9AD4E",
        "boulders": "#8F5914",
        "phyllite": "#645F8D",
        "weathered schist": "#554071",
        "fill": "#354754",
        "diamicton": "#578A92",
        "interbedded": "#997267",
        "gouge": "#1E5359",
        "quartzite": "#756095",
        "argillite": "#42446E",
        "pelite": "#5B5385",
        "quartz vein": "#ADC4D3",
        "silt": "#AD8778",
        "silt/clay": "#A15B50",
        "sand/gravel": "#CEAC61",
        "gravel/clay": "#B3733A",
        "sand/silt": "#B29B7E",
        "organic mud": "#635650",
        "mud": "#895C52",
        "fracture zone": "#5A5680",
        "pelite/quartzite": "#644478",
        "arkose": "#6F6898",
        "deformed rock": "#464256",
        "transition": "#929BAE",
        "contact zone": "#607580",
        "topsoil": "#614C36",
    }
    seen = set()
    for hole in model.holes:
        for interval in hole.intervals:
            lith = interval.lithology
            ends = [_trace(hole, d) for d in (interval.top_m, interval.bottom_m)]
            offset = line.distance(Point(hole.x, hole.y))
            status = (
                "Bedrock logged" if bedrock_contact(hole) else "No contact coded for interpolation"
            )
            fig.add_trace(
                go.Scatter(
                    x=[line.project(Point(x, y)) for x, y, z in ends],
                    y=[z for x, y, z in ends],
                    name=lith,
                    legendgroup=lith,
                    showlegend=lith not in seen,
                    mode="lines",
                    line={"color": colors.get(lith, "#787878"), "width": 10},
                    hovertemplate=(
                        f"{hole.id} · {lith}<br>{interval.top_m:g}–{interval.bottom_m:g} m downhole"
                        f"<br>{offset:.1f} m off line<br>{status}<extra></extra>"
                    ),
                ),
                row=1,
                col=1,
            )
            seen.add(lith)
    if survey:
        df = survey.points
        from shapely import distance, line_locate_point, points

        locations = points(df.x, df.y)
        fig.add_trace(
            go.Scattergl(
                x=line_locate_point(line, locations),
                y=df.value,
                name=survey.kind,
                customdata=distance(line, locations),
                mode="markers",
                marker={"size": 5, "color": "#5373AC"},
                hovertemplate="%{x:.1f} m · %{y:.2f} "
                + survey.units
                + "<br>%{customdata:.1f} m off line",
            ),
            row=2,
            col=1,
        )
        fig.update_yaxes(title_text=survey.units, row=2, col=1)
    fig.update_layout(
        template="plotly_white",
        height=520 if survey else 390,
        margin={"l": 40, "r": 16, "t": 20, "b": 48},
        legend={"orientation": "h", "y": 1.04, "yanchor": "bottom"},
    )
    fig.update_xaxes(
        title_text=("Synthetic · " if terrain.crs == "LOCAL" else "")
        + "Distance along creek (m) · nearest projection",
        row=rows,
        col=1,
    )
    fig.update_yaxes(title_text="Elevation (m)", row=1, col=1)
    return fig
