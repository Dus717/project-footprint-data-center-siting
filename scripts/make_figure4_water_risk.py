from __future__ import annotations

from itertools import product
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import seaborn as sns

from make_audited_figures_v3 import (
    CALLOUT, FIGURES, MEMBERSHIP, REGIONS, SHORT, SOURCE_DATA, STUDY_ORDER,
    TABLES, WATER_COLOR, draw_envelope_detail, local_nlcd_context,
    local_scale_bar, panel, write_caption, write_source,
)


BASE_SHAPES = [
    (10, 1, 0), (25, 1, 0),
    (50, 1, 0), (50, 1, 45),
    (50, 2, 0), (50, 2, 45), (50, 2, 90),
    (50, 3, 0), (50, 3, 45), (50, 3, 90),
]
WATERS = ["baseline_water_stress", "baseline_water_depletion", "drought_risk"]
WATER_LABEL = {
    "baseline_water_stress": "Baseline water stress",
    "baseline_water_depletion": "Baseline water depletion",
    "drought_risk": "Drought risk",
}
REGION_PREFIX = {
    "baseline_water_stress": "S",
    "baseline_water_depletion": "D",
    "drought_risk": "R",
}
BASELINE_OUTLINE = "#56727A"


def pairwise_counts(summary: pd.DataFrame) -> pd.DataFrame:
    keys = ["area_ha", "aspect_ratio", "orientation", "land_scenario", "profile", "climate_scenario"]
    observed = {
        key: tuple(sorted(set(group.study_area)))
        for key, group in summary.groupby(keys + ["water_scenario"])
    }
    configurations = [
        (area, ratio, orientation, land, profile, climate)
        for (area, ratio, orientation), land, profile, climate in product(
            BASE_SHAPES, ["brownfield", "newbuild"], ["baseline", "relaxed", "strict"],
            ["dry_bulb", "wet_bulb"],
        )
    ]
    comparisons = [
        ("Water stress vs water depletion", WATERS[0], WATERS[1]),
        ("Water stress vs drought risk", WATERS[0], WATERS[2]),
        ("Water depletion vs drought risk", WATERS[1], WATERS[2]),
    ]
    rows = []
    for label, left, right in comparisons:
        different = sum(
            observed.get(config + (left,), ()) != observed.get(config + (right,), ())
            for config in configurations
        )
        rows.append({"comparison": label, "different_n": different, "denominator_n": len(configurations)})
    frame = pd.DataFrame(rows)
    if len(configurations) != 120 or frame.different_n.tolist() != [60, 120, 120]:
        raise RuntimeError(f"Unexpected 120-configuration comparison: {frame.to_dict('records')}")
    return frame


def make_figure4() -> None:
    summary = pd.read_csv(TABLES / "global_pareto_summary_v2.csv")
    regions = gpd.read_file(REGIONS, layer="candidate_regions")
    pairwise = pairwise_counts(summary)

    selected = regions[
        (regions.area_ha == 50) & (regions.aspect_ratio == 1) & (regions.orientation == 0)
        & (regions.land_scenario == "newbuild") & (regions.profile == "baseline")
        & (regions.climate_scenario == "dry_bulb")
    ].copy()
    composition = (
        selected.groupby(["water_scenario", "study_area"]).size().unstack(fill_value=0)
        .reindex(index=WATERS, fill_value=0).reindex(columns=STUDY_ORDER, fill_value=0)
    )
    expected = pd.DataFrame(0, index=WATERS, columns=STUDY_ORDER)
    expected.loc[WATERS[0], ["Chicago", "Hillsboro-Portland", "Columbus"]] = [18, 2, 9]
    expected.loc[WATERS[1], ["Chicago", "Hillsboro-Portland", "Columbus"]] = [18, 2, 9]
    expected.loc[WATERS[2], ["Chicago", "Phoenix", "Hillsboro-Portland", "Columbus"]] = [18, 3, 3, 9]
    if not composition.equals(expected):
        raise RuntimeError(f"Unexpected baseline composition:\n{composition}")

    fig = plt.figure(figsize=(7.2, 5.45))
    outer = fig.add_gridspec(2, 1, height_ratios=[0.52, 1.48], hspace=0.31)
    top = outer[0].subgridspec(1, 2, width_ratios=[0.86, 1.58], wspace=0.31)
    bottom = outer[1].subgridspec(1, 3, wspace=0.075)
    axa = fig.add_subplot(top[0, 0])
    axb = fig.add_subplot(top[0, 1])

    x = np.arange(3)
    axa.bar(x, pairwise.different_n, color=["#E9C46A", "#E76F51", "#C65D3A"], width=0.68)
    axa.set_xticks(x, ["Stress vs\ndepletion", "Stress vs\ndrought", "Depletion vs\ndrought"], fontsize=6.2)
    axa.set_ylabel("Base configurations with different\nstudy-area sets (of 120)", fontsize=6.6)
    axa.set_ylim(0, 135)
    axa.set_yticks([0, 30, 60, 90, 120])
    for index, value in enumerate(pairwise.different_n):
        axa.text(index, value + 3, f"{value}/120", ha="center", va="bottom", fontsize=6.6)
    axa.set_title("Different candidate study-area sets", loc="left", pad=5)
    panel(axa, "a")

    sns.heatmap(
        composition, ax=axb, cmap=sns.light_palette("#D97945", as_cmap=True),
        annot=True, fmt="d", linewidths=0.6, linecolor="white", cbar=False,
        annot_kws={"fontsize": 6.4}, vmin=0, vmax=18,
    )
    axb.set_xticklabels([SHORT[name] for name in STUDY_ORDER], rotation=24, ha="right", fontsize=5.8)
    axb.set_yticklabels([WATER_LABEL[w] for w in WATERS], rotation=0, fontsize=6.2)
    axb.set(xlabel="", ylabel="")
    axb.set_title("Candidate areas under the baseline configuration", loc="left", pad=5)
    axb.text(0.01, 0.97, "50 ha | 1:1 | 0 deg | new-build | baseline screening | dry-bulb",
             transform=axb.transAxes, fontsize=5.4, color="#60605C", va="top",
             bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.78))
    panel(axb, "b")

    example = selected[selected.study_area == "Hillsboro-Portland"].copy()
    raw_bounds = example.total_bounds
    pad = 3500
    bounds = (raw_bounds[0] - pad, raw_bounds[1] - pad, raw_bounds[2] + pad, raw_bounds[3] + pad)
    baseline = example[example.water_scenario == WATERS[0]].sort_values(["centroid_x", "centroid_y"]).copy()
    membership = pd.read_parquet(MEMBERSHIP)
    membership = membership[
        (membership.area_ha == 50) & (membership.aspect_ratio == 1)
        & (membership.orientation == 0) & (membership.land_scenario == "newbuild")
        & (membership.profile == "baseline") & (membership.climate_scenario == "dry_bulb")
        & (membership.study_area == "Hillsboro-Portland")
    ]

    for index, water in enumerate(WATERS):
        cell = bottom[0, index].subgridspec(2, 1, height_ratios=[1.70, 0.70], hspace=0.13)
        ax = fig.add_subplot(cell[0, 0])
        local_nlcd_context(ax, "Hillsboro-Portland", bounds)
        subset = example[example.water_scenario == water].sort_values(["centroid_x", "centroid_y"]).copy()
        subset["region_id"] = [f"{REGION_PREFIX[water]}{i:02d}" for i in range(1, len(subset) + 1)]

        subset.plot(ax=ax, facecolor="none", edgecolor="white", linewidth=1.05, linestyle="--", zorder=4)
        subset.plot(ax=ax, facecolor="none", edgecolor=WATER_COLOR[water], linewidth=0.55, linestyle="--", zorder=5)
        if water != WATERS[0]:
            baseline.plot(ax=ax, facecolor="none", edgecolor=BASELINE_OUTLINE,
                          linewidth=0.55, linestyle=(0, (2, 1.5)), zorder=6)
        ax.scatter(subset.centroid_x, subset.centroid_y, s=9, color=WATER_COLOR[water],
                   edgecolor="white", linewidth=0.4, zorder=7)
        ax.set_xlim(bounds[0], bounds[2]); ax.set_ylim(bounds[1], bounds[3]); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); local_scale_bar(ax, bounds)
        ax.set_title(f"{WATER_LABEL[water]} | n = {len(subset)}", fontsize=7.2, pad=3)
        panel(ax, chr(ord("c") + index))

        detail_grid = cell[1, 0].subgridspec(1, len(subset), wspace=0.10)
        for detail_index, (_, region) in enumerate(subset.iterrows()):
            detail_ax = fig.add_subplot(detail_grid[0, detail_index])
            draw_envelope_detail(
                fig, ax, detail_ax, region, membership[membership.water_scenario.eq(water)],
                "Hillsboro-Portland", region.region_id, WATER_COLOR[water], secondary=None,
            )
            if water != WATERS[0]:
                baseline[baseline.geometry.intersects(region.geometry.buffer(1000))].plot(
                    ax=detail_ax, facecolor="none", edgecolor=BASELINE_OUTLINE,
                    linewidth=0.50, linestyle=(0, (2, 1.5)), zorder=6.5,
                )

    fig.legend(handles=[
        Line2D([], [], color="#777777", linestyle="--", linewidth=0.8,
               label="Current-indicator candidate-area outline"),
        Line2D([], [], color=BASELINE_OUTLINE, linestyle=(0, (2, 1.5)), linewidth=0.8,
               label="Baseline-water-stress candidate-area outline"),
        Line2D([], [], marker="o", markersize=4.2, linestyle="none", markerfacecolor="#C65D3A",
               markeredgecolor="white", label="Candidate-area location"),
        Patch(facecolor="none", edgecolor=CALLOUT, linewidth=0.9, label="2 km detail callout"),
    ], loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.006), fontsize=5.7)
    fig.suptitle("Water-risk definitions change candidate study-area sets and local candidate areas",
                 x=0.5, y=0.985, ha="center", fontsize=9.5, fontweight="bold")
    fig.subplots_adjust(left=0.075, right=0.985, top=0.91, bottom=0.068)

    source_rows = []
    for row in pairwise.itertuples():
        source_rows.append({"panel": "a", "record_type": "pairwise_study_area_set_comparison",
                            "comparison": row.comparison, "water_scenario": None, "study_area": "all",
                            "cluster_id": None, "region_id": None, "candidate_regions_n": row.different_n,
                            "denominator_n": row.denominator_n, "centroid_x": None, "centroid_y": None})
    for (water, study_area), count in composition.stack().items():
        source_rows.append({"panel": "b", "record_type": "candidate_area_count", "comparison": None,
                            "water_scenario": water, "study_area": study_area, "cluster_id": None,
                            "region_id": None, "candidate_regions_n": int(count), "denominator_n": None,
                            "centroid_x": None, "centroid_y": None})
    for water in WATERS:
        subset = example[example.water_scenario == water].sort_values(["centroid_x", "centroid_y"])
        for idx, row in enumerate(subset.itertuples(), 1):
            source_rows.append({"panel": "c-e", "record_type": "clustered_candidate_area", "comparison": None,
                                "water_scenario": water, "study_area": row.study_area, "cluster_id": row.cluster_id,
                                "region_id": f"{REGION_PREFIX[water]}{idx:02d}", "candidate_regions_n": 1,
                                "denominator_n": None, "centroid_x": row.centroid_x, "centroid_y": row.centroid_y})
    write_source(pd.DataFrame(source_rows), "figure4_source_data_120_v4.csv")
    write_caption(
        "Figure 4 | Water-risk definitions change candidate study-area sets and local candidate areas. "
        "a, Pairwise differences in candidate study-area sets across 120 non-duplicate base configurations: "
        "10 area-footprint configurations x 2 development scenarios x 3 screening profiles x 2 heat-exposure scenarios. "
        "b, Numbers of 750 m candidate areas in the fixed 50 ha, 1:1/0 deg, new-build, baseline-screening, "
        "dry-bulb configuration. c-e, Equally scaled Hillsboro-Portland maps showing all candidate areas under "
        "baseline water stress, baseline water depletion and drought risk. Detail views show constituent 250 m "
        "candidate windows and candidate-area outlines formed using the 750 m centre-neighbour rule.",
        "figure4_caption_120_v4.txt",
    )

    FIGURES.mkdir(parents=True, exist_ok=True)
    stem = FIGURES / "figure4_compact_120_v5"
    fig.savefig(stem.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
    fig.savefig(stem.with_suffix(".png"), dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(stem.with_suffix(".tiff"), dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    make_figure4()
