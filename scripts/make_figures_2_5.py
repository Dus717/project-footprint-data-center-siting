#!/usr/bin/env python3
"""Create corrected publication figures from the audited v2 screening results."""
from __future__ import annotations

from pathlib import Path

import geopandas as gpd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, Patch, Rectangle
import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import array_bounds
from rasterio.windows import from_bounds
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "outputs"
TABLES = RESULTS / "tables"
FIGURES = RESULTS / "figures"
SOURCE_DATA = RESULTS / "figure_source_data_compact_v4"
CAPTIONS = RESULTS / "figure_captions_compact_v4"
REGIONS = RESULTS / "spatial" / "global_candidate_regions_v2.gpkg"
STATES = ROOT / "data" / "site_selection" / "context_v1" / "github_natural_earth" / "ne_10m_admin_1_states_provinces.json"

AREA_ORDER = [10, 25, 50]
STUDY_ORDER = [
    "Northern Virginia", "Dallas-Fort Worth", "Chicago", "Phoenix",
    "Atlanta", "Silicon Valley", "Hillsboro-Portland", "Columbus",
]
SHORT = {
    "Northern Virginia": "N. Virginia", "Dallas-Fort Worth": "Dallas-Fort Worth",
    "Chicago": "Chicago", "Phoenix": "Phoenix", "Atlanta": "Atlanta",
    "Silicon Valley": "Silicon Valley", "Hillsboro-Portland": "Hillsboro",
    "Columbus": "Columbus",
}
CLIMATE_COLOR = {"dry_bulb": "#C65D3A", "wet_bulb": "#277DA1"}
WATER_COLOR = {
    "baseline_water_stress": "#2A9D8F", "baseline_water_depletion": "#E9C46A",
    "drought_risk": "#E76F51",
}
CALLOUT = "#34464A"
MEMBERSHIP = TABLES / "pareto_cluster_membership_v2.parquet"


mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7.5, "axes.titlesize": 8.5, "axes.labelsize": 7.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.7, "axes.spines.top": False, "axes.spines.right": False,
    "svg.fonttype": "none", "pdf.fonttype": 42,
})


def panel(ax, label: str) -> None:
    ax.text(-0.08, 1.04, label, transform=ax.transAxes, fontweight="bold", fontsize=9, va="bottom")


def save(fig: plt.Figure, stem: str) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    for suffix, kwargs in (
        ("svg", {}), ("png", {"dpi": 600}),
    ):
        fig.savefig(FIGURES / f"{stem}.{suffix}", bbox_inches="tight", facecolor="white", **kwargs)
    plt.close(fig)


def write_source(frame: pd.DataFrame, name: str) -> None:
    SOURCE_DATA.mkdir(parents=True, exist_ok=True)
    frame.to_csv(SOURCE_DATA / name, index=False, encoding="utf-8-sig")


def write_caption(text: str, name: str) -> None:
    CAPTIONS.mkdir(parents=True, exist_ok=True)
    (CAPTIONS / name).write_text(text.strip() + "\n", encoding="utf-8")


def conus() -> gpd.GeoDataFrame:
    states = gpd.read_file(STATES)
    states = states[(states.iso_a2 == "US") & (~states.postal.isin(["AK", "HI", "PR"]))]
    return states.to_crs(5070)


def map_base(ax, states):
    states.plot(ax=ax, color="#F5F5F3", edgecolor="#B7B7B2", linewidth=0.35)
    ax.set_xlim(-2_450_000, 2_350_000); ax.set_ylim(250_000, 3_250_000)
    ax.set_aspect("equal"); ax.axis("off")


def local_nlcd_context(ax, study_area: str, bounds) -> None:
    slug = study_area.lower().replace(" ", "_").replace("-", "_")
    path = ROOT / "data" / "site_selection" / "cache" / "continuous_screening_v5" / f"{slug}_nlcd.tif"
    with rasterio.open(path) as source:
        window = from_bounds(*bounds, transform=source.transform).round_offsets().round_lengths()
        data = source.read(1, window=window, boundless=True, fill_value=0)
        transform = source.window_transform(window)
    rgba = np.empty(data.shape + (4,), dtype=float)
    rgba[:] = mpl.colors.to_rgba("#EEEDEA", 0.72)
    classes = (
        ([21, 22, 23, 24], "#C9C8C4"),
        ([81, 82], "#DED49A"),
        ([41, 42, 43, 51, 52, 71, 72, 73, 74], "#BDD1AD"),
        ([31], "#C7B9A8"),
        ([11], "#75ADD0"),
        ([90, 95], "#6F9F7D"),
    )
    for values, color in classes:
        rgba[np.isin(data, values)] = mpl.colors.to_rgba(color, 0.78)
    left, bottom, right, top = array_bounds(data.shape[0], data.shape[1], transform)
    ax.imshow(rgba, extent=(left, right, bottom, top), origin="upper", interpolation="nearest", zorder=0)


def local_scale_bar(ax, bounds, length_m=5000) -> None:
    x0 = bounds[0] + 0.06 * (bounds[2] - bounds[0])
    y0 = bounds[1] + 0.06 * (bounds[3] - bounds[1])
    ax.plot([x0, x0 + length_m], [y0, y0], color="#333333", lw=1.4, solid_capstyle="butt", zorder=8)
    ax.text(x0 + length_m / 2, y0 + 0.012 * (bounds[3] - bounds[1]), f"{length_m / 1000:g} km", ha="center", va="bottom", fontsize=5.8, zorder=8)


def select_envelope_details(frame: gpd.GeoDataFrame, maximum: int = 3) -> gpd.GeoDataFrame:
    """Select distinct cluster complexities reproducibly, then order callouts west to east."""
    counts = sorted(frame.windows_n.astype(int).unique())
    if len(counts) <= maximum:
        targets = counts
    else:
        indexes = np.linspace(0, len(counts) - 1, maximum).round().astype(int)
        targets = [counts[index] for index in indexes]
    rows = []
    for count in targets:
        rows.append(frame[frame.windows_n.eq(count)].sort_values("cluster_id").iloc[0])
    selected = gpd.GeoDataFrame(rows, columns=frame.columns, crs=frame.crs)
    return selected.sort_values("centroid_x")


def draw_envelope_detail(fig, map_ax, detail_ax, region, membership: pd.DataFrame,
                         study_area: str, label: str, primary_color: str,
                         secondary: gpd.GeoDataFrame | None = None,
                         extent_m: float = 2000.0) -> None:
    half = extent_m / 2
    cx, cy = float(region.centroid_x), float(region.centroid_y)
    bounds = (cx - half, cy - half, cx + half, cy + half)

    map_ax.add_patch(Rectangle((bounds[0], bounds[1]), extent_m, extent_m,
                               facecolor="none", edgecolor=CALLOUT,
                               linewidth=0.9, zorder=9))
    map_ax.text(bounds[0], bounds[3], label, ha="left", va="bottom",
                fontsize=5.5, fontweight="bold", color=CALLOUT,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.45, alpha=0.92),
                zorder=10)

    local_nlcd_context(detail_ax, study_area, bounds)
    members = membership[membership.cluster_id.eq(region.cluster_id)]
    for member in members.itertuples():
        detail_ax.add_patch(Rectangle((member.x_5070 - 125, member.y_5070 - 125), 250, 250,
                                      facecolor=mpl.colors.to_rgba(primary_color, 0.82),
                                      edgecolor="white", linewidth=0.25, zorder=3))
    gpd.GeoSeries([region.geometry], crs=5070).plot(
        ax=detail_ax, facecolor="none", edgecolor=primary_color,
        linewidth=0.40, linestyle="--", zorder=5,
    )
    if secondary is not None and len(secondary):
        secondary[secondary.geometry.intersects(region.geometry.buffer(750))].plot(
            ax=detail_ax, facecolor="none", edgecolor=CLIMATE_COLOR["wet_bulb"],
            linewidth=0.45, linestyle=(0, (2, 1.5)), zorder=6,
        )
    detail_ax.scatter([cx], [cy], marker="+", s=22, color="#202C2F", linewidth=0.8, zorder=7)
    detail_ax.set_xlim(bounds[0], bounds[2]); detail_ax.set_ylim(bounds[1], bounds[3])
    detail_ax.set_aspect("equal"); detail_ax.set_xticks([]); detail_ax.set_yticks([])
    n_windows = int(region.windows_n)
    detail_ax.set_title(f"{label} - {n_windows} window" + ("" if n_windows == 1 else "s"), fontsize=5.1, pad=1.5)
    for spine in detail_ax.spines.values():
        spine.set_visible(True); spine.set_color(CALLOUT); spine.set_linewidth(0.55)
    local_scale_bar(detail_ax, bounds, length_m=500)

    connector = ConnectionPatch(
        xyA=(cx, bounds[1]), coordsA=map_ax.transData,
        xyB=(0.5, 1.0), coordsB=detail_ax.transAxes,
        axesA=map_ax, axesB=detail_ax, color=CALLOUT,
        linewidth=0.55, alpha=0.8, zorder=2,
    )
    fig.add_artist(connector)


def figure2_land_screening():
    audit = pd.read_parquet(TABLES / "screening_failure_audit_v2.parquet")
    q = audit[(audit.land_scenario == "newbuild") & (audit.profile == "baseline") &
              (audit.aspect_ratio == 1) & (audit.orientation == 0)]
    transitions = pd.read_csv(TABLES / "common_center_area_transition_summary_v2.csv")
    transitions = transitions[
        (transitions.land_scenario == "newbuild") & (transitions.profile == "baseline")
        & (transitions.aspect_ratio == 1) & (transitions.orientation == 0)
    ].copy()
    bits = transitions.transition.str.split("->", expand=True).astype(int)
    common_rows = []
    for index, area in enumerate(AREA_ORDER):
        transitions[f"retained_{area}ha"] = bits[index]
        for study_area, group in transitions.groupby("study_area"):
            denominator = int(group.common_centers_n.sum())
            retained = int((group.common_centers_n * group[f"retained_{area}ha"]).sum())
            common_rows.append({
                "study_area": study_area, "area_ha": area,
                "common_centers_n": denominator, "retained_windows_n": retained,
                "retention_rate_pct": retained / denominator * 100,
            })
    common = pd.DataFrame(common_rows)

    fig = plt.figure(figsize=(7.2, 4.75))
    gs = fig.add_gridspec(2, 2, width_ratios=[0.82, 1.18], height_ratios=[0.88, 1.12], hspace=0.35, wspace=0.34)
    axa = fig.add_subplot(gs[0, 0]); axb = fig.add_subplot(gs[0, 1]); axc = fig.add_subplot(gs[1, 0]); axd = fig.add_subplot(gs[1, 1])

    overall = common.groupby("area_ha")[["common_centers_n", "retained_windows_n"]].sum()
    overall["retention_rate_pct"] = overall.retained_windows_n / overall.common_centers_n * 100
    axa.plot(AREA_ORDER, overall.loc[AREA_ORDER, "retention_rate_pct"], color="#226F82", marker="o", lw=1.6)
    for x, y in overall.loc[AREA_ORDER, "retention_rate_pct"].items():
        axa.text(x, y + 0.8, f"{y:.2f}%", ha="center", color="#184B57")
    axa.set(xticks=AREA_ORDER, xlabel="Gross project area (ha)", ylabel="Retention rate (%)", ylim=(20, 31))
    axa.set_title("Retention rate at common candidate centres", loc="left")
    panel(axa, "a")

    heat = common.pivot(index="study_area", columns="area_ha", values="retention_rate_pct").reindex(STUDY_ORDER)[AREA_ORDER]
    sns.heatmap(heat, ax=axb, cmap=sns.light_palette("#226F82", as_cmap=True), vmin=0, vmax=70,
                annot=True, fmt=".2f", linewidths=0.5, linecolor="white", cbar_kws={"label": "Retention rate (%)", "shrink": 0.75})
    axb.set(xlabel="Gross project area (ha)", ylabel=""); axb.set_yticklabels([SHORT[x] for x in heat.index], rotation=0)
    axb.set_title("Common-centre retention rates by study area", loc="left")
    panel(axb, "b")

    failures = q[(q.area_ha == 50) & (q.condition != "all")].groupby("condition").agg(
        failed=("failed_independent_n", "sum"), tested=("tested_n", "sum")
    )
    failures["pct"] = failures.failed / failures.tested * 100
    order = failures.sort_values("pct").index
    labels = {"dense_developed": "Dense development", "dense": "Dense development", "building": "Existing buildings", "major_road": "Major road", "road": "Major road",
              "water": "Open water", "wetland": "Wetland", "protected": "Protected land", "slope": "Slope", "continuity": "Continuity"}
    colors = ["#C65D3A" if x == "continuity" else "#6C8E97" for x in order]
    axc.barh([labels.get(x, x) for x in order], failures.loc[order, "pct"], color=colors)
    for y, condition in enumerate(order):
        axc.text(failures.loc[condition, "pct"] + 0.7, y, f"{failures.loc[condition, 'pct']:.3f}%", va="center", fontsize=6.2)
    axc.set(xlabel="Independent failure rate (%)", ylabel="", xlim=(0, 61))
    continuity = q[(q.area_ha == 50) & (q.condition == "continuity")]
    denominator = int(continuity.tested_n.sum())
    incremental_n = int(continuity.failed_after_other_basic_checks_n.sum())
    continuity_pp = incremental_n / denominator * 100
    axc.set_title("Independent failures; conditions may overlap", loc="left")
    axc.text(0.98, 0.04, f"Continuity: 55.446% independent\n0.0812% incremental",
             transform=axc.transAxes, fontsize=6.1, color="#555555", ha="right", va="bottom")
    panel(axc, "c")

    t = transitions.groupby("transition").common_centers_n.sum()
    category_order = ["0->0->0", "1->1->1", "1->0->0", "1->1->0", "0->1->1", "0->0->1", "0->1->0", "1->0->1"]
    shown = t.reindex(category_order)
    percentages = shown / t.sum() * 100
    axd.bar(np.arange(len(shown)), percentages.values, color="#8FAF9E")
    axd.set_xticks(np.arange(len(shown)), [x.replace("->", "") for x in shown.index], rotation=35, ha="right")
    for x, value in enumerate(percentages):
        axd.text(x, value + 0.8, f"{value:.3f}%", ha="center", va="bottom", fontsize=5.8, rotation=90 if value < 4 else 0)
    axd.set(ylabel="Share of all common centres (%)", xlabel="Retention state at 10 / 25 / 50 ha")
    axd.set_title("Eight mutually exclusive common-centre transitions", loc="left")
    axd.text(0.99, 0.95, "1 = retained; 0 = excluded", transform=axd.transAxes, ha="right", va="top", fontsize=6.4)
    panel(axd, "d")

    fig.suptitle("Retained windows on a common 250 m candidate lattice", x=0.055, y=0.985, ha="left", fontsize=9.5, fontweight="bold")
    fig.subplots_adjust(left=0.08, right=0.97, top=0.90, bottom=0.12)

    source_rows = []
    for row in common.itertuples():
        source_rows.append({"panel": "a-b", "metric": "retention_rate", "study_area": row.study_area, "area_ha": row.area_ha, "category": "retained", "value_n": row.retained_windows_n, "denominator_n": row.common_centers_n, "value_pct": row.retention_rate_pct, "definition": "Common centres present in all 10, 25 and 50 ha scenarios"})
    for condition, row in failures.iterrows():
        source_rows.append({"panel": "c", "metric": "independent_failure", "study_area": "all", "area_ha": 50, "category": condition, "value_n": int(row.failed), "denominator_n": int(row.tested), "value_pct": row.pct, "definition": "Conditions counted independently and may overlap"})
    source_rows.append({"panel": "c", "metric": "incremental_continuity_failure", "study_area": "all", "area_ha": 50, "category": "continuity_after_other_checks", "value_n": incremental_n, "denominator_n": denominator, "value_pct": continuity_pp, "definition": "Passes all other checks but fails continuity"})
    for category, count in shown.items():
        source_rows.append({"panel": "d", "metric": "common_center_transition", "study_area": "all", "area_ha": None, "category": category.replace("->", ""), "value_n": int(count), "denominator_n": int(t.sum()), "value_pct": count / t.sum() * 100, "definition": "1=retained and 0=excluded at 10/25/50 ha"})
    write_source(pd.DataFrame(source_rows), "figure2_source_data_v3.csv")
    write_caption("""Figure 2 | Retained windows on a common 250 m candidate lattice. a, New-build retention rates for 10, 25 and 50 ha gross project footprints, calculated only from the 984,968 candidate centres present in all three area scenarios. b, Common-centre retention rates by study area. c, Independent failure rates for the 50 ha, 1:1/0 deg, new-build baseline setting. Each condition uses the same denominator (n = 984,968) and conditions may overlap; continuity independently fails 55.446% of windows but excludes only an additional 800 windows (0.0812%) after all other checks. d, All eight mutually exclusive retention transitions at common centres, where 1 denotes retained and 0 denotes excluded at 10/25/50 ha, respectively.""", "figure2_caption_v3.txt")
    save(fig, "figure2_compact_v4")


def figure3_global_pareto():
    states = conus()
    regions = gpd.read_file(REGIONS, layer="candidate_regions")
    main = regions[(regions.area_ha == 50) & (regions.aspect_ratio == 1) & (regions.orientation == 0) &
                   (regions.land_scenario == "newbuild") & (regions.profile == "baseline") &
                   (regions.water_scenario == "baseline_water_stress")]
    source = pd.read_csv(ROOT / "site_selection_study" / "results" / "continuous_screening_v7" / "tables" / "source_overlapping_window_metrics.csv", low_memory=False)
    metric = source.groupby("market").first().reindex(STUDY_ORDER)[["db_degree_hours_30", "wb_degree_hours_21", "bws_score"]]
    water_ranges = {}
    for place in STUDY_ORDER:
        slug = place.lower().replace(" ", "_").replace("-", "_")
        path = RESULTS / "window_metrics_250m" / "area_ha=50" / f"study_area={slug}" / "aspect_ratio=1" / "orientation=0" / "part-000.parquet"
        water = pd.read_parquet(path, columns=["bws_score"]).bws_score.dropna()
        metric.loc[place, "bws_score"] = water.median()
        water_ranges[place] = (water.min(), water.max())

    counts_by_climate = main.groupby("climate_scenario").size().to_dict()
    if counts_by_climate != {"dry_bulb": 29, "wet_bulb": 2}:
        raise RuntimeError(f"Unexpected Figure 3 region counts: {counts_by_climate}")

    fig = plt.figure(figsize=(7.2, 5.72))
    outer = fig.add_gridspec(2, 1, height_ratios=[0.50, 1.50], hspace=0.31)
    top = outer[0].subgridspec(1, 4, width_ratios=[0.88, 0.88, 0.88, 1.42], wspace=0.28)
    bottom = outer[1].subgridspec(1, 3, wspace=0.08)
    axa1, axa2, axa3 = [fig.add_subplot(top[0, i]) for i in range(3)]
    axb = fig.add_subplot(top[0, 3])
    local_cells = [bottom[0, i].subgridspec(2, 1, height_ratios=[1.72, 0.68], hspace=0.13) for i in range(3)]
    local_axes = [fig.add_subplot(cell[0, 0]) for cell in local_cells]
    y = np.arange(len(STUDY_ORDER))
    axa1.scatter(metric.db_degree_hours_30, y, s=24, color=CLIMATE_COLOR["dry_bulb"], edgecolor="white", linewidth=0.5)
    axa2.scatter(metric.wb_degree_hours_21, y, s=24, color=CLIMATE_COLOR["wet_bulb"], edgecolor="white", linewidth=0.5)
    medians = metric.bws_score.to_numpy()
    lower = np.array([water_ranges[p][0] for p in STUDY_ORDER])
    upper = np.array([water_ranges[p][1] for p in STUDY_ORDER])
    axa3.errorbar(medians, y, xerr=np.vstack([medians - lower, upper - medians]), fmt="o",
                  color="#2A9D8F", ecolor="#7CA9A3", ms=4.5, capsize=2, lw=0.8)
    for ax, title, xlabel in (
        (axa1, "Dry-bulb exposure", "Degree-hours > 30 C"),
        (axa2, "Wet-bulb exposure", "Degree-hours > 21 C"),
        (axa3, "Baseline water stress", "Median [study-area range]"),
    ):
        ax.set_yticks(y)
        ax.set_ylim(len(STUDY_ORDER) - 0.5, -0.5)
        ax.grid(axis="x", color="#E3E3DE", lw=0.45)
        ax.set_title(title, loc="left", fontsize=7.2, pad=2)
        ax.set_xlabel(xlabel, fontsize=5.9, labelpad=2)
    axa1.set_yticklabels([SHORT[x] for x in STUDY_ORDER])
    axa2.set_yticklabels([]); axa3.set_yticklabels([])
    panel(axa1, "a")

    map_base(axb, states)
    dry = main[main.climate_scenario == "dry_bulb"]
    wet = main[main.climate_scenario == "wet_bulb"]
    # Use fixed study-area reference coordinates; symbol size does not encode counts.
    ref = gpd.GeoDataFrame({"study_area": STUDY_ORDER}, geometry=gpd.points_from_xy(
        [-77.3, -96.8, -87.7, -112.1, -84.4, -121.9, -122.7, -83.0],
        [38.8, 32.9, 41.9, 33.5, 33.8, 37.4, 45.5, 40.0]), crs=4326).to_crs(5070)
    candidate_counts = {"Chicago": (18, 0), "Columbus": (9, 0), "Hillsboro-Portland": (2, 2)}
    label_offsets = {
        "Northern Virginia": (5, -10), "Dallas-Fort Worth": (-42, -12),
        "Chicago": (8, 8), "Phoenix": (6, -10), "Atlanta": (8, 5),
        "Silicon Valley": (5, -10), "Hillsboro-Portland": (8, 8), "Columbus": (8, -10),
    }
    for _, row in ref.iterrows():
        place = row.study_area
        if place not in candidate_counts:
            axb.scatter(row.geometry.x, row.geometry.y, s=18, color="#B9B9B4", edgecolor="white", linewidth=0.4, zorder=4)
            axb.annotate(SHORT[place], (row.geometry.x, row.geometry.y), xytext=label_offsets[place], textcoords="offset points", fontsize=4.8, color="#70706B")
        else:
            dry_n, wet_n = candidate_counts[place]
            axb.scatter(row.geometry.x, row.geometry.y, s=32, color=CLIMATE_COLOR["dry_bulb"], edgecolor="white", linewidth=0.5, zorder=5)
            if wet_n:
                axb.scatter(row.geometry.x, row.geometry.y, s=48, facecolors="none", edgecolors=CLIMATE_COLOR["wet_bulb"], linewidth=1.3, zorder=6)
            label = f"{SHORT[place]}: Dry {dry_n}" + (f" | Wet {wet_n}" if wet_n else "")
            axb.annotate(label, (row.geometry.x, row.geometry.y), xytext=label_offsets[place], textcoords="offset points", fontsize=5.2, color="#333330", fontweight="bold")
    axb.set_title("Geographic distribution of candidate areas\nDry-bulb: 29 areas | Wet-bulb: 2 areas", loc="left", fontsize=6.6, fontweight="bold", pad=2)
    panel(axb, "b")

    local_specs = [("Chicago", 18, 0), ("Columbus", 9, 0), ("Hillsboro-Portland", 2, 2)]
    local_subsets = [main[main.study_area == place] for place, _, _ in local_specs]
    common_span = max(max(s.total_bounds[2] - s.total_bounds[0], s.total_bounds[3] - s.total_bounds[1]) for s in local_subsets) + 12_000
    membership = pd.read_parquet(MEMBERSHIP)
    membership = membership[
        (membership.area_ha == 50) & (membership.aspect_ratio == 1) &
        (membership.orientation == 0) & (membership.land_scenario == "newbuild") &
        (membership.profile == "baseline") &
        (membership.water_scenario == "baseline_water_stress")
    ]
    for index, (ax, (place, dry_n, wet_n)) in enumerate(zip(local_axes, local_specs)):
        subset = main[main.study_area == place]
        raw_bounds = subset.total_bounds
        cx = (raw_bounds[0] + raw_bounds[2]) / 2; cy = (raw_bounds[1] + raw_bounds[3]) / 2
        bounds = (cx - common_span / 2, cy - common_span / 2, cx + common_span / 2, cy + common_span / 2)
        local_nlcd_context(ax, place, bounds)
        ax.set_xlim(bounds[0], bounds[2]); ax.set_ylim(bounds[1], bounds[3])
        local_dry = subset[subset.climate_scenario == "dry_bulb"].sort_values(["centroid_x", "centroid_y"]).copy()
        local_wet = subset[subset.climate_scenario == "wet_bulb"]
        code = {"Chicago": "C", "Columbus": "O", "Hillsboro-Portland": "H"}[place]
        local_dry["region_id"] = [f"{code}{i:02d}" for i in range(1, len(local_dry) + 1)]
        detail_regions = select_envelope_details(local_dry, maximum=3)
        selected_ids = set(detail_regions.region_id)
        if len(local_dry):
            local_dry.plot(ax=ax, facecolor="none", edgecolor="white",
                           linewidth=0.95, linestyle="--", zorder=3)
            local_dry.plot(ax=ax, facecolor="none", edgecolor=CLIMATE_COLOR["dry_bulb"],
                           linewidth=0.35, linestyle="--", zorder=3)
        if len(local_wet):
            local_wet.plot(ax=ax, facecolor="none", edgecolor="white",
                           linewidth=1.05, linestyle=(0, (2, 1.5)), zorder=5)
            local_wet.plot(ax=ax, facecolor="none", edgecolor=CLIMATE_COLOR["wet_bulb"],
                           linewidth=0.45, linestyle=(0, (2, 1.5)), zorder=6)
        local_scale_bar(ax, bounds)
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        for spine in ax.spines.values(): spine.set_visible(True); spine.set_color("#BBBBB5"); spine.set_linewidth(0.5)
        title = f"{place}\nDry: {dry_n}"
        if wet_n:
            title += f" | Wet: {wet_n} (coincident)"
        ax.set_title(title, fontsize=7.2, pad=3)
        panel(ax, chr(ord("c") + index))
        rep_words = {"Chicago": "three", "Columbus": "two", "Hillsboro-Portland": "two"}[place]
        ax.text(0.99, 0.985, f"{dry_n} candidate investigation areas; {rep_words} representative areas enlarged",
                transform=ax.transAxes, fontsize=5.0, color="#4A4A47", va="top", ha="right",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.78))
        label_offsets = {
            "Chicago": {
                "C01": (4, 5), "C02": (10, -5), "C03": (-22, 8), "C04": (3, -14),
                "C05": (19, 8), "C06": (-24, -10), "C07": (19, -10), "C08": (-12, 7),
                "C09": (5, 6), "C10": (-18, -10), "C11": (14, -15), "C12": (-27, 8),
                "C13": (7, 7), "C14": (13, 10), "C15": (-20, -8), "C16": (9, -15),
                "C17": (22, 6), "C18": (6, 5),
            },
            "Columbus": {f"O{i:02d}": ((-12 if i % 2 else 7), (6 if i % 3 else -8)) for i in range(1, 10)},
            "Hillsboro-Portland": {"H01": (-18, 7), "H02": (8, 7)},
        }[place]
        for _, region in local_dry.iterrows():
            if region.region_id in selected_ids:
                continue
            offset = label_offsets.get(region.region_id, (3, 3))
            use_arrow = abs(offset[0]) > 14 or abs(offset[1]) > 10
            ax.annotate(region.region_id, (region.centroid_x, region.centroid_y), xytext=offset,
                        textcoords="offset points", fontsize=4.7, color=CLIMATE_COLOR["dry_bulb"],
                        alpha=0.52,
                        fontweight="bold", ha="center", va="center",
                        bbox=dict(facecolor="white", edgecolor="none", pad=0.25, alpha=0.52), zorder=10,
                        arrowprops=(dict(arrowstyle="-", color=CLIMATE_COLOR["dry_bulb"], linewidth=0.35,
                                         shrinkA=2, shrinkB=2) if use_arrow else None))

        detail_grid = local_cells[index][1, 0].subgridspec(1, len(detail_regions), wspace=0.10)
        for detail_index, (_, region) in enumerate(detail_regions.iterrows()):
            detail_ax = fig.add_subplot(detail_grid[0, detail_index])
            draw_envelope_detail(
                fig, ax, detail_ax, region, membership, place,
                region.region_id, CLIMATE_COLOR["dry_bulb"],
                secondary=local_wet,
            )
    fig.legend(handles=[
        Line2D([], [], color=CLIMATE_COLOR["dry_bulb"], linewidth=0.7,
               linestyle="--", label="Dry-bulb cluster support outline"),
        Line2D([], [], color=CLIMATE_COLOR["wet_bulb"], linewidth=0.7,
               linestyle=(0, (2, 1.5)), label="Wet-bulb cluster support outline"),
        Line2D([], [], marker="o", markersize=4.5, linestyle="none",
               markerfacecolor=CLIMATE_COLOR["dry_bulb"], markeredgecolor="white",
               label="Candidate-area location"),
        Patch(facecolor="none", edgecolor=CALLOUT, linewidth=0.9, label="2 km detail callout"),
    ], loc="lower center", ncol=4, bbox_to_anchor=(0.62, 0.012), fontsize=5.8)
    fig.suptitle("Cross-study-area Pareto comparison under alternative heat-rejection boundaries", x=0.055, y=0.985, ha="left", fontsize=9.5, fontweight="bold")
    fig.subplots_adjust(left=0.075, right=0.985, top=0.91, bottom=0.065)

    source_rows = []
    for place in STUDY_ORDER:
        source_rows.extend([
            {"panel": "a", "record_type": "input_metric", "study_area": place, "climate_scenario": "dry_bulb", "metric": "degree_hours_above_30C", "value": metric.loc[place, "db_degree_hours_30"], "minimum": None, "maximum": None, "cluster_id": None, "windows_n": None, "centroid_x": None, "centroid_y": None},
            {"panel": "a", "record_type": "input_metric", "study_area": place, "climate_scenario": "wet_bulb", "metric": "degree_hours_above_21C", "value": metric.loc[place, "wb_degree_hours_21"], "minimum": None, "maximum": None, "cluster_id": None, "windows_n": None, "centroid_x": None, "centroid_y": None},
            {"panel": "a", "record_type": "input_metric", "study_area": place, "climate_scenario": None, "metric": "baseline_water_stress", "value": metric.loc[place, "bws_score"], "minimum": water_ranges[place][0], "maximum": water_ranges[place][1], "cluster_id": None, "windows_n": None, "centroid_x": None, "centroid_y": None},
        ])
    for row in main.itertuples():
        source_rows.append({"panel": "b-e", "record_type": "clustered_candidate_region", "study_area": row.study_area, "climate_scenario": row.climate_scenario, "metric": "candidate_region", "value": 1, "minimum": None, "maximum": None, "cluster_id": row.cluster_id, "windows_n": row.windows_n, "centroid_x": row.centroid_x, "centroid_y": row.centroid_y})
    write_source(pd.DataFrame(source_rows), "figure3_source_data_v3.csv")
    write_caption("""Figure 3 | Cross-study-area Pareto comparison under alternative heat-rejection boundaries. a, Dry-bulb degree-hours, wet-bulb degree-hours and window-level baseline-water-stress summaries for the eight study areas, shown on separate axes because the metrics have different units and ranges. b, Geographic distribution of candidate areas under the 50 ha, 1:1/0 deg, new-build baseline, baseline-water-stress setting; all eight study areas are shown, with candidate counts labelled rather than encoded by symbol size. c-e, Complete main maps of all candidate investigation areas for Chicago (C01-C18; 18 dry-bulb areas), Columbus (O01-O09; 9 dry-bulb areas) and Hillsboro-Portland (H01-H02; 2 dry-bulb and 2 wet-bulb scenario-specific records). The lower callouts are representative local areas selected reproducibly by distinct cluster-member counts; they show constituent 250 m candidate windows and the true 750 m cluster envelope, not final parcel boundaries. The two Hillsboro-Portland wet-bulb regions are spatially coincident with the dry-bulb regions and are shown with blue outlines over orange dry-bulb outlines, not counted as four distinct geographic regions.""", "figure3_caption_v3.txt")
    save(fig, "figure3_compact_v4")


def figure4_water_sensitivity():
    regions = gpd.read_file(REGIONS, layer="candidate_regions")
    summary = pd.read_csv(TABLES / "global_pareto_summary_v2.csv")
    keys = ["area_ha", "aspect_ratio", "orientation", "land_scenario", "profile", "climate_scenario"]
    sets = summary.groupby(keys + ["water_scenario"]).study_area.agg(lambda x: tuple(sorted(set(x)))).reset_index()
    pivot = sets.pivot(index=keys, columns="water_scenario", values="study_area").reset_index()
    water_cols = list(WATER_COLOR)
    if len(pivot) != 288 or not pivot[water_cols].notna().all(axis=1).all():
        raise RuntimeError("Incomplete three-indicator configuration table")
    pair_specs = [
        ("Water stress\nvs depletion", "baseline_water_stress", "baseline_water_depletion"),
        ("Water stress\nvs drought risk", "baseline_water_stress", "drought_risk"),
        ("Water depletion\nvs drought risk", "baseline_water_depletion", "drought_risk"),
    ]
    pairwise = pd.DataFrame([
        {"comparison": label.replace("\n", " "), "different_n": int((pivot[left] != pivot[right]).sum()), "denominator_n": len(pivot)}
        for label, left, right in pair_specs
    ])
    if pairwise.different_n.tolist() != [144, 288, 288]:
        raise RuntimeError(f"Unexpected Figure 4 pairwise counts: {pairwise.different_n.tolist()}")

    fig = plt.figure(figsize=(7.2, 5.35))
    outer = fig.add_gridspec(2, 1, height_ratios=[0.50, 1.50], hspace=0.30)
    top = outer[0].subgridspec(1, 2, width_ratios=[0.86, 1.55], wspace=0.30)
    bottom = outer[1].subgridspec(1, 3, wspace=0.075)
    axa = fig.add_subplot(top[0, 0]); axb = fig.add_subplot(top[0, 1])
    x = np.arange(3)
    axa.bar(x, pairwise.different_n, color=["#E9C46A", "#E76F51", "#C65D3A"], width=0.68)
    axa.set_xticks(x, [item[0] for item in pair_specs], rotation=18, ha="right", fontsize=6.1)
    axa.set_ylabel("Base configurations (of 288)")
    axa.set_ylim(0, 325)
    for i, value in enumerate(pairwise.different_n):
        axa.text(i, value + 6, f"{value}/288", ha="center", fontsize=6.5)
    axa.set_title("Different candidate study-area sets", loc="left", pad=6)
    panel(axa, "a")

    selected = regions[
        (regions.area_ha == 50) & (regions.aspect_ratio == 1) & (regions.orientation == 0)
        & (regions.land_scenario == "newbuild") & (regions.profile == "baseline")
        & (regions.climate_scenario == "dry_bulb")
    ]
    composition = (
        selected.groupby(["water_scenario", "study_area"]).size().unstack(fill_value=0)
        .reindex(index=water_cols, fill_value=0).reindex(columns=STUDY_ORDER, fill_value=0)
    )
    sns.heatmap(
        composition, ax=axb, cmap=sns.light_palette("#D97945", as_cmap=True),
        annot=True, fmt="g", linewidths=0.5, linecolor="white", cbar=False,
    )
    axb.set_xticklabels([SHORT[x] for x in composition.columns], rotation=25, ha="right")
    axb.set_yticklabels(["Water stress", "Water depletion", "Drought risk"], rotation=0)
    axb.set(xlabel="", ylabel="")
    axb.set_title("Candidate regions in one controlled configuration", loc="left", pad=6)
    panel(axb, "b")

    example = selected[selected.study_area == "Hillsboro-Portland"]
    example_counts = example.groupby("water_scenario").size().reindex(water_cols).to_dict()
    if example_counts != {"baseline_water_stress": 2, "baseline_water_depletion": 2, "drought_risk": 3}:
        raise RuntimeError(f"Unexpected Hillsboro-Portland counts: {example_counts}")
    raw_bounds = example.total_bounds
    pad = 2_500
    bounds = (raw_bounds[0] - pad, raw_bounds[1] - pad, raw_bounds[2] + pad, raw_bounds[3] + pad)
    baseline = example[example.water_scenario == "baseline_water_stress"]
    membership = pd.read_parquet(MEMBERSHIP)
    membership = membership[
        (membership.area_ha == 50) & (membership.aspect_ratio == 1) &
        (membership.orientation == 0) & (membership.land_scenario == "newbuild") &
        (membership.profile == "baseline") &
        (membership.climate_scenario == "dry_bulb") &
        (membership.study_area == "Hillsboro-Portland")
    ]
    for index, water in enumerate(water_cols):
        local_cell = bottom[0, index].subgridspec(2, 1, height_ratios=[1.72, 0.68], hspace=0.13)
        ax = fig.add_subplot(local_cell[0, 0])
        local_nlcd_context(ax, "Hillsboro-Portland", bounds)
        subset = example[example.water_scenario == water]
        subset.plot(ax=ax, facecolor="none", edgecolor=WATER_COLOR[water],
                    linewidth=0.35, linestyle="--", zorder=4)
        baseline.plot(ax=ax, facecolor="none", edgecolor="#174F4B",
                      linewidth=0.45, linestyle=(0, (2, 1.5)), zorder=6)
        ax.set_xlim(bounds[0], bounds[2]); ax.set_ylim(bounds[1], bounds[3]); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); local_scale_bar(ax, bounds)
        ax.set_title({"baseline_water_stress": "Baseline water stress", "baseline_water_depletion": "Baseline water depletion", "drought_risk": "Drought risk"}[water] + f"  |  n={len(subset)}", fontsize=7.5, pad=3)
        panel(ax, chr(ord("c") + index))

        detail_regions = subset.sort_values("centroid_x")
        detail_grid = local_cell[1, 0].subgridspec(1, len(detail_regions), wspace=0.10)
        for detail_index, (_, region) in enumerate(detail_regions.iterrows()):
            detail_ax = fig.add_subplot(detail_grid[0, detail_index])
            baseline_detail = baseline[baseline.geometry.intersects(region.geometry.buffer(1000))]
            draw_envelope_detail(
                fig, ax, detail_ax, region,
                membership[membership.water_scenario.eq(water)],
                "Hillsboro-Portland", chr(ord("A") + detail_index),
                WATER_COLOR[water], secondary=None,
            )
            if len(baseline_detail):
                baseline_detail.plot(ax=detail_ax, facecolor="none", edgecolor="#174F4B",
                                     linewidth=0.45, linestyle=(0, (2, 1.5)), zorder=6.5)
    fig.legend(handles=[
        Line2D([], [], color="#777777", linestyle="--", linewidth=0.7,
               label="Current-indicator cluster support outline"),
        Line2D([], [], color="#174F4B", linestyle=(0, (2, 1.5)), linewidth=0.7,
               label="Baseline-water-stress support outline"),
        Patch(facecolor="none", edgecolor=CALLOUT, linewidth=0.9, label="2 km detail callout"),
    ], loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.008), fontsize=6.2)
    fig.suptitle("Water-risk definitions change study-area sets and local candidate regions", x=0.055, y=0.985, ha="left", fontsize=9.5, fontweight="bold")
    fig.subplots_adjust(left=0.075, right=0.985, top=0.91, bottom=0.065)

    source_rows = []
    for row in pairwise.itertuples():
        source_rows.append({"panel": "a", "record_type": "pairwise_study_area_set_comparison", "comparison": row.comparison, "water_scenario": None, "study_area": "all", "cluster_id": None, "candidate_regions_n": row.different_n, "denominator_n": row.denominator_n, "centroid_x": None, "centroid_y": None})
    for (water, study_area), count in selected.groupby(["water_scenario", "study_area"]).size().items():
        source_rows.append({"panel": "b", "record_type": "candidate_region_count", "comparison": None, "water_scenario": water, "study_area": study_area, "cluster_id": None, "candidate_regions_n": int(count), "denominator_n": None, "centroid_x": None, "centroid_y": None})
    for row in example.itertuples():
        source_rows.append({"panel": "c-e", "record_type": "clustered_candidate_region", "comparison": None, "water_scenario": row.water_scenario, "study_area": row.study_area, "cluster_id": row.cluster_id, "candidate_regions_n": 1, "denominator_n": None, "centroid_x": row.centroid_x, "centroid_y": row.centroid_y})
    write_source(pd.DataFrame(source_rows), "figure4_source_data_v3.csv")
    write_caption("""Figure 4 | Water-risk definitions change candidate study-area sets and local candidate regions. a, Pairwise differences in the candidate study-area set across 288 base configurations (3 project areas x 8 footprint geometries x 2 land scenarios x 3 parameter profiles x 2 climate boundaries). Baseline water stress and baseline water depletion differ in 144/288 configurations; baseline water stress and drought risk differ in 288/288; and baseline water depletion and drought risk differ in 288/288. b, Numbers of 750 m clustered candidate regions by study area in the shared main setting: 50 ha, 1:1/0 deg, new-build baseline profile and dry-bulb boundary. c-e, Equally scaled Hillsboro-Portland maps and fixed-scale 2 km detail views for every cluster envelope under baseline water stress (2 regions), baseline water depletion (2 regions) and drought risk (3 regions). Filled polygons show the current water indicator, dashed outlines show baseline-water-stress regions, and detail views show the constituent 250 m candidate windows and true cluster envelopes. Counts are configuration- and scenario-specific region records.""", "figure4_caption_v3.txt")
    save(fig, "figure4_compact_v4")


def figure5_area_shape_sensitivity():
    recovery = pd.read_parquet(TABLES / "footprint_shape_recovery_v2.parquet")
    recovery = recovery[(recovery.area_ha == 50) & (recovery.land_scenario == "newbuild") &
                        (recovery.profile == "baseline") & (recovery.water_scenario == "baseline_water_stress")]
    summary = pd.read_csv(TABLES / "candidate_region_summary_v2.csv")
    main = summary[(summary.land_scenario == "newbuild") & (summary.profile == "baseline") &
                   (summary.aspect_ratio == 1) & (summary.orientation == 0) &
                   (summary.water_scenario == "baseline_water_stress")]

    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.05), gridspec_kw={"width_ratios": [0.86, 1.32, 0.92], "wspace": 0.34})
    axa, axb, axc = axes
    region_counts = main.groupby(["area_ha", "climate_scenario"]).size().unstack(fill_value=0).reindex(AREA_ORDER)
    region_counts.plot(ax=axa, marker="o", color=[CLIMATE_COLOR.get(c, "#777777") for c in region_counts.columns], lw=1.5)
    for climate in region_counts.columns:
        color = CLIMATE_COLOR.get(climate, "#777777")
        for area, value in region_counts[climate].items():
            axa.text(area, value + 2.1, str(int(value)), color=color, ha="center", va="bottom", fontsize=6.5)
    axa.set(xticks=AREA_ORDER, xlabel="Gross project area (ha)", ylabel="Candidate regions")
    axa.legend(["Dry-bulb", "Wet-bulb"] if len(region_counts.columns) == 2 else region_counts.columns, loc="upper right", fontsize=6.2)
    axa.set_title("Region counts by area", loc="left"); panel(axa, "a")

    shape_columns = [f"recovered_r{r}_o{o}" for r, o in [(1,0),(1,45),(2,0),(2,45),(2,90),(3,0),(3,45),(3,90)]]
    rates = recovery.groupby("climate_scenario")[shape_columns].mean().T * 100
    x = np.arange(len(shape_columns)); width = 0.36
    for j, climate in enumerate([c for c in ["dry_bulb", "wet_bulb"] if c in rates.columns]):
        positions = x + (j - 0.5) * width
        values = rates[climate].to_numpy()
        axb.bar(positions, values, width, color=CLIMATE_COLOR[climate], label=climate.replace("_", " ").title())
        for position, value in zip(positions, values):
            if value == 0:
                axb.text(position, 1.2, "0%", ha="center", va="bottom", fontsize=6.2, color=CLIMATE_COLOR[climate])
    axb.set_xticks(x, ["1:1/0 deg", "1:1/45 deg", "2:1/0 deg", "2:1/45 deg", "2:1/90 deg", "3:1/0 deg", "3:1/45 deg", "3:1/90 deg"], rotation=35, ha="right")
    axb.set(ylabel="Baseline regions recovered within 1 km (%)", xlabel="Alternative 50 ha footprint", ylim=(0, 105))
    axb.legend(ncol=2, loc="upper right", fontsize=5.9); axb.set_title("Recovery depends on footprint geometry", loc="left", pad=5); panel(axb, "b")

    categories = recovery.groupby(["climate_scenario", "shape_category"]).size().unstack(fill_value=0)
    colors = {"shape_robust": "#2A9D8F", "aspect_or_orientation_sensitive": "#E9C46A", "compact_only": "#E76F51"}
    bottom = np.zeros(len(categories))
    for category in ["shape_robust", "aspect_or_orientation_sensitive", "compact_only"]:
        values = categories.get(category, pd.Series(0, index=categories.index)).to_numpy()
        axc.bar(np.arange(len(categories)), values, bottom=bottom, color=colors[category], label=category.replace("_", " "))
        bottom += values
    denominators = recovery.groupby("climate_scenario").size()
    axc.set_xticks(np.arange(len(categories)), [f"{x.replace('_', ' ').title()}\nn={int(denominators[x])}" for x in categories.index])
    axc.set(ylabel="Baseline candidate regions")
    axc.legend(fontsize=5.8, loc="upper right"); axc.set_title("Most dry-bulb regions are shape-sensitive", loc="left", pad=5); panel(axc, "c")
    fig.suptitle("Project area and footprint geometry change candidate-region stability", x=0.055, y=0.985, ha="left", fontsize=9.5, fontweight="bold")
    fig.subplots_adjust(left=0.075, right=0.985, top=0.84, bottom=0.25)

    source_rows = []
    for (area, climate), count in region_counts.stack().items():
        source_rows.append({"panel": "a", "record_type": "candidate_region_count", "area_ha": area, "climate_scenario": climate, "footprint": "1:1/0", "shape_category": None, "value_n": int(count), "denominator_n": None, "value_pct": None, "recovery_distance_m": None})
    shape_labels = ["1:1/0", "1:1/45", "2:1/0", "2:1/45", "2:1/90", "3:1/0", "3:1/45", "3:1/90"]
    for climate in rates.columns:
        for footprint, value in zip(shape_labels, rates[climate].to_numpy()):
            source_rows.append({"panel": "b", "record_type": "recovery_rate", "area_ha": 50, "climate_scenario": climate, "footprint": footprint, "shape_category": None, "value_n": int(round(value / 100 * denominators[climate])), "denominator_n": int(denominators[climate]), "value_pct": value, "recovery_distance_m": 1000})
    for climate, row in categories.iterrows():
        for category in ["shape_robust", "aspect_or_orientation_sensitive", "compact_only"]:
            count = int(row.get(category, 0))
            source_rows.append({"panel": "c", "record_type": "mutually_exclusive_shape_category", "area_ha": 50, "climate_scenario": climate, "footprint": "baseline 1:1/0", "shape_category": category, "value_n": count, "denominator_n": int(denominators[climate]), "value_pct": count / denominators[climate] * 100, "recovery_distance_m": 1000})
    write_source(pd.DataFrame(source_rows), "figure5_source_data_v3.csv")
    write_caption("""Figure 5 | Project area and footprint geometry change candidate-region stability. a, Numbers of 750 m clustered, configuration-specific candidate-region records for the 1:1/0 deg, new-build baseline, baseline-water-stress setting: dry-bulb 82, 72 and 29, and wet-bulb 38, 17 and 2, for 10, 25 and 50 ha, respectively. b, Percentages of 50 ha baseline regions recovered by each alternative footprint within 1 km. Zero-height wet-bulb bars are labelled 0% and represent observed zeros, not missing data. Denominators are n = 29 dry-bulb and n = 2 wet-bulb baseline regions. c, Mutually exclusive and exhaustive shape classifications. Shape-robust regions are recovered under all eight footprints; compact-only regions have no recovery under any 2:1 or 3:1 footprint, but may still be recovered under 1:1/45 deg; all remaining regions are aspect-ratio or orientation sensitive. Region counts are configuration- and scenario-specific records, and spatially coincident regions across scenarios are not deduplicated.""", "figure5_caption_v3.txt")
    save(fig, "figure5_compact_v4")


def main():
    figure2_land_screening()
    figure3_global_pareto()
    figure4_water_sensitivity()
    figure5_area_shape_sensitivity()


if __name__ == "__main__":
    main()

