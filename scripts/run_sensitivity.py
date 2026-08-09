#!/usr/bin/env python3
"""Post-process the verified siting dataset with focused robustness checks.

The analysis uses only saved v2 indicators. It adds grid-origin sensitivity,
candidate-level spatial recovery, and market-cluster bootstrap intervals.
"""

from __future__ import annotations

import importlib.util
import json
import shutil
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.spatial import cKDTree


STUDY = Path(__file__).resolve().parents[1]
BASE_SCRIPT = STUDY / "scripts" / "run_environmental_siting.py"
SOURCE = STUDY / "results" / "prospective_siting_v2"
RESULTS = STUDY / "results" / "prospective_siting_v3"
TABLES = RESULTS / "tables"
FIGURES = RESULTS / "figures"
RNG_SEED = 20260718

COLORS = {
    "blue": "#255F85",
    "teal": "#2A8C82",
    "gold": "#D2A13A",
    "red": "#B64B4B",
    "gray": "#8C949A",
    "light": "#E9ECEF",
}


def load_base():
    spec = importlib.util.spec_from_file_location("siting_base", BASE_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def prepare_output() -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    for source in (SOURCE / "tables").glob("*.csv"):
        shutil.copy2(source, TABLES / source.name)
    for source in (SOURCE / "figures").glob("*"):
        if source.suffix.lower() in {".png", ".pdf"}:
            shutil.copy2(source, FIGURES / source.name)


def spatial_recovery(
    source_ids: set[str], target_ids: set[str], coordinates: pd.DataFrame, tolerance_km: float = 15.0
) -> float:
    if not source_ids or not target_ids:
        return np.nan
    transformer = Transformer.from_crs(4326, 5070, always_xy=True)
    source = coordinates.loc[list(source_ids)]
    target = coordinates.loc[list(target_ids)]
    sx, sy = transformer.transform(source.longitude.to_numpy(), source.latitude.to_numpy())
    tx, ty = transformer.transform(target.longitude.to_numpy(), target.latitude.to_numpy())
    distance, _ = cKDTree(np.column_stack([tx, ty])).query(np.column_stack([sx, sy]))
    return float((distance / 1000.0 <= tolerance_km).mean())


def grid_variants() -> list[tuple[str, int | None, int | None]]:
    variants: list[tuple[str, int | None, int | None]] = [("10km_full", None, None)]
    variants.extend((f"20km_{x}{y}", x, y) for x in (0, 1) for y in (0, 1))
    return variants


def focused_sensitivity(
    frame: pd.DataFrame, pareto: pd.DataFrame, base
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    candidates = frame[frame.record_type == "candidate"].copy()
    coordinates = candidates.set_index("record_key")[["longitude", "latitude"]]
    reference = {
        scenario: set(group.loc[group.pareto_front, "record_key"])
        for scenario, group in pareto.groupby("scenario")
    }
    summaries: list[dict] = []
    memberships: list[dict] = []

    for radius_km in (30, 40, 50):
        for lst_threshold in (2.0, 3.0, 4.0, np.inf):
            for aggregation in ("max", "mean"):
                for grid_name, phase_x, phase_y in grid_variants():
                    subset = candidates[candidates.distance_to_market_km <= radius_km].copy()
                    if phase_x is not None:
                        subset = subset[
                            (subset.grid_ix.astype(int) % 2 == phase_x)
                            & (subset.grid_iy.astype(int) % 2 == phase_y)
                        ].copy()
                    subset = base.add_feasibility(subset, lst_threshold=lst_threshold)
                    subset = subset[subset.environmentally_feasible]
                    for scenario, climate_column in (
                        ("dry_bulb", "db_degree_hours_30"),
                        ("wet_bulb", "wb_degree_hours_21"),
                    ):
                        water = f"water_{aggregation}"
                        ecology = f"ecology_{aggregation}"
                        valid = subset.dropna(subset=[climate_column, water, ecology]).copy()
                        front_mask = base.pareto_mask(valid[[climate_column, water, ecology]].to_numpy())
                        front_ids = set(valid.loc[front_mask, "record_key"])
                        main_ids = reference[scenario]
                        setting_id = (
                            f"r{radius_km}_lst{'none' if np.isinf(lst_threshold) else int(lst_threshold)}_"
                            f"{aggregation}_{grid_name}_{scenario}"
                        )
                        summaries.append(
                            {
                                "setting_id": setting_id,
                                "scenario": scenario,
                                "radius_km": radius_km,
                                "lst_threshold_c": "none" if np.isinf(lst_threshold) else lst_threshold,
                                "aggregation": aggregation,
                                "grid": grid_name,
                                "candidate_n": len(valid),
                                "front_n": len(front_ids),
                                "main_front_jaccard": len(front_ids & main_ids) / max(len(front_ids | main_ids), 1),
                                "main_within_15km_of_alternative": spatial_recovery(
                                    main_ids, front_ids, coordinates
                                ),
                                "alternative_within_15km_of_main": spatial_recovery(
                                    front_ids, main_ids, coordinates
                                ),
                            }
                        )
                        memberships.extend(
                            {"setting_id": setting_id, "scenario": scenario, "record_key": key}
                            for key in front_ids
                        )

    safeguard_settings = {
        "cautious": dict(
            land_min=0.40, waterbody_max=0.02, wetland_max=0.02,
            slope_max=5.0, lst_threshold=2.0,
        ),
        "main": dict(
            land_min=0.25, waterbody_max=0.05, wetland_max=0.05,
            slope_max=10.0, lst_threshold=3.0,
        ),
        "relaxed": dict(
            land_min=0.10, waterbody_max=0.10, wetland_max=0.10,
            slope_max=15.0, lst_threshold=4.0,
        ),
    }
    safeguard_fronts: dict[tuple[str, str], set[str]] = {}
    for name, parameters in safeguard_settings.items():
        subset = base.add_feasibility(candidates, **parameters)
        subset = subset[subset.environmentally_feasible]
        for scenario, climate_column in (
            ("dry_bulb", "db_degree_hours_30"),
            ("wet_bulb", "wb_degree_hours_21"),
        ):
            valid = subset.dropna(subset=[climate_column, "water_max", "ecology_max"])
            mask = base.pareto_mask(valid[[climate_column, "water_max", "ecology_max"]].to_numpy())
            safeguard_fronts[(name, scenario)] = set(valid.loc[mask, "record_key"])

    summary = pd.DataFrame(summaries)
    membership = pd.DataFrame(memberships)
    stability_rows: list[dict] = []
    area_rows: list[dict] = []
    transformer = Transformer.from_crs(4326, 5070, always_xy=True)
    cx, cy = transformer.transform(candidates.longitude, candidates.latitude)
    xy = pd.DataFrame({"x": cx, "y": cy}, index=candidates.record_key)

    for scenario, main_ids in reference.items():
        scenario_summary = summary[summary.scenario == scenario]
        core_settings = scenario_summary[
            (scenario_summary.radius_km == 50)
            & (scenario_summary.lst_threshold_c.astype(str).isin(["2.0", "3.0", "4.0"]))
        ].setting_id.tolist()
        all_settings = scenario_summary.setting_id.tolist()
        front_by_setting = {
            setting_id: set(membership.loc[membership.setting_id == setting_id, "record_key"])
            for setting_id in all_settings
        }
        for key in sorted(main_ids):
            x0, y0 = xy.loc[key, ["x", "y"]]

            def recovered(setting_id: str) -> bool:
                ids = front_by_setting[setting_id]
                if not ids:
                    return False
                target = xy.loc[list(ids), ["x", "y"]].to_numpy()
                return bool(np.sqrt(((target - np.array([x0, y0])) ** 2).sum(axis=1)).min() <= 15000)

            core_rate = float(np.mean([recovered(s) for s in core_settings]))
            all_rate = float(np.mean([recovered(s) for s in all_settings]))
            safeguard_rate = float(
                np.mean(
                    [
                        spatial_recovery({key}, safeguard_fronts[(name, scenario)], coordinates)
                        for name in safeguard_settings
                    ]
                )
            )
            stability = "high" if core_rate >= 0.80 else "moderate" if core_rate >= 0.50 else "low"
            row = candidates.loc[candidates.record_key == key].iloc[0]
            stability_rows.append(
                {
                    "scenario": scenario,
                    "record_key": key,
                    "market": row.market,
                    "longitude": row.longitude,
                    "latitude": row.latitude,
                    "core_setting_n": len(core_settings),
                    "core_recovery_rate": core_rate,
                    "all_setting_n": len(all_settings),
                    "all_recovery_rate": all_rate,
                    "safeguard_recovery_rate": safeguard_rate,
                    "stability_class": stability,
                }
            )

        # Adjacent front points are one investigation area, not independent sites.
        scenario_points = candidates[candidates.record_key.isin(main_ids)].copy()
        for market, market_points in scenario_points.groupby("market"):
            keys = market_points.record_key.tolist()
            point_xy = xy.loc[keys, ["x", "y"]].to_numpy()
            unvisited = set(range(len(keys)))
            clusters: list[list[int]] = []
            while unvisited:
                seed = unvisited.pop()
                cluster = {seed}
                frontier = [seed]
                while frontier:
                    current = frontier.pop()
                    distances = np.sqrt(((point_xy - point_xy[current]) ** 2).sum(axis=1))
                    neighbors = {i for i in unvisited if distances[i] <= 15000}
                    cluster.update(neighbors)
                    frontier.extend(neighbors)
                    unvisited -= neighbors
                clusters.append(sorted(cluster))
            for area_index, cluster in enumerate(clusters, start=1):
                member_ids = {keys[i] for i in cluster}

                def area_recovered(setting_id: str) -> bool:
                    return bool(spatial_recovery(member_ids, front_by_setting[setting_id], coordinates))

                core_rate = float(np.mean([area_recovered(s) for s in core_settings]))
                all_rate = float(np.mean([area_recovered(s) for s in all_settings]))
                safeguard_rate = float(
                    np.mean(
                        [
                            spatial_recovery(member_ids, safeguard_fronts[(name, scenario)], coordinates)
                            for name in safeguard_settings
                        ]
                    )
                )
                area_rows.append(
                    {
                        "scenario": scenario,
                        "area_id": f"{scenario}::{market}::{area_index}",
                        "market": market,
                        "member_n": len(member_ids),
                        "member_record_keys": ";".join(sorted(member_ids)),
                        "longitude": market_points.loc[
                            market_points.record_key.isin(member_ids), "longitude"
                        ].mean(),
                        "latitude": market_points.loc[
                            market_points.record_key.isin(member_ids), "latitude"
                        ].mean(),
                        "core_recovery_rate": core_rate,
                        "all_recovery_rate": all_rate,
                        "safeguard_recovery_rate": safeguard_rate,
                        "stability_class": (
                            "high" if core_rate >= 0.80 else "moderate" if core_rate >= 0.50 else "low"
                        ),
                    }
                )
    return summary, pd.DataFrame(stability_rows), pd.DataFrame(area_rows)


def campus_cluster_bootstrap(frame: pd.DataFrame, pareto: pd.DataFrame, base) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(RNG_SEED)
    market_rows: list[pd.DataFrame] = []
    summary_rows: list[dict] = []
    for epsilon in (0.0, 0.05):
        detail, _ = base.validate_campuses(frame, pareto, epsilon=epsilon)
        sample = detail[
            (detail.scenario == "dry_bulb")
            & detail.high_confidence.astype(bool)
            & detail.comparable.astype(bool)
        ].copy()
        market = (
            sample.groupby("market")
            .locally_dominated.agg([("campus_n", "size"), ("dominated_n", "sum"), ("dominated_fraction", "mean")])
            .reset_index()
        )
        market["epsilon"] = epsilon
        market_rows.append(market)
        names = market.market.tolist()
        grouped = {name: sample[sample.market == name] for name in names}
        pooled_draws = np.empty(10000)
        equal_market_draws = np.empty(10000)
        fractions = market.set_index("market").dominated_fraction
        for index in range(10000):
            sampled_names = rng.choice(names, size=len(names), replace=True)
            resampled = pd.concat([grouped[name] for name in sampled_names], ignore_index=True)
            pooled_draws[index] = resampled.locally_dominated.mean()
            equal_market_draws[index] = fractions.loc[sampled_names].mean()
        summary_rows.append(
            {
                "epsilon": epsilon,
                "campus_n": len(sample),
                "market_n": len(names),
                "pooled_fraction": sample.locally_dominated.mean(),
                "cluster_bootstrap_ci_low": np.quantile(pooled_draws, 0.025),
                "cluster_bootstrap_ci_high": np.quantile(pooled_draws, 0.975),
                "equal_market_fraction": market.dominated_fraction.mean(),
                "equal_market_ci_low": np.quantile(equal_market_draws, 0.025),
                "equal_market_ci_high": np.quantile(equal_market_draws, 0.975),
            }
        )
    return pd.concat(market_rows, ignore_index=True), pd.DataFrame(summary_rows)


def make_figures(
    sensitivity: pd.DataFrame, area_stability: pd.DataFrame,
    campus_market: pd.DataFrame, campus_summary: pd.DataFrame,
) -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 8,
            "axes.titlesize": 9,
            "axes.labelsize": 8,
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    market = campus_market[campus_market.epsilon == 0].sort_values("dominated_fraction")
    pooled = campus_summary[campus_summary.epsilon == 0].iloc[0]
    fig, ax = plt.subplots(figsize=(7.2, 3.7))
    y = np.arange(len(market))
    ax.scatter(market.dominated_fraction * 100, y, color=COLORS["blue"], s=28, zorder=3)
    ax.axvspan(
        pooled.cluster_bootstrap_ci_low * 100,
        pooled.cluster_bootstrap_ci_high * 100,
        color=COLORS["gold"], alpha=0.20, label="95% market-cluster bootstrap interval",
    )
    ax.axvline(pooled.pooled_fraction * 100, color=COLORS["red"], linewidth=1.2, label="Pooled proportion")
    ax.set_yticks(y, [f"{row.market} (n={int(row.campus_n)})" for row in market.itertuples()])
    ax.set_xlim(0, 105)
    ax.set_xlabel("Existing campuses with an environmentally better local alternative (%)")
    ax.set_title("Existing-campus environmental comparison by market", loc="left", weight="bold")
    ax.legend(frameon=False, loc="upper left", fontsize=7)
    fig.tight_layout()
    for extension in ("png", "pdf"):
        fig.savefig(FIGURES / f"fig4_campus_benchmark_v3.{extension}", bbox_inches="tight")
    plt.close(fig)

    main = sensitivity[
        (sensitivity.radius_km == 50)
        & (sensitivity.lst_threshold_c.astype(str) == "3.0")
        & (sensitivity.aggregation == "max")
    ].copy()
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.5), gridspec_kw={"width_ratios": [0.85, 1.35]})
    order = ["10km_full", "20km_00", "20km_01", "20km_10", "20km_11"]
    pivot = main.pivot(index="grid", columns="scenario", values="main_within_15km_of_alternative").reindex(order)
    x = np.arange(len(pivot))
    axes[0].plot(x, pivot.dry_bulb * 100, marker="o", color=COLORS["blue"], label="Dry-bulb")
    axes[0].plot(x, pivot.wet_bulb * 100, marker="s", color=COLORS["teal"], label="Wet-bulb")
    axes[0].set_xticks(x, ["10 km", "20 km\nphase 00", "20 km\nphase 01", "20 km\nphase 10", "20 km\nphase 11"], rotation=25, ha="right")
    axes[0].set_ylim(0, 105)
    axes[0].set_ylabel("Pareto candidate areas recovered within 15 km (%)")
    axes[0].set_title("a  Grid spacing and origin", loc="left", weight="bold")
    axes[0].legend(frameon=False, fontsize=7)

    stable = area_stability.sort_values(["scenario", "core_recovery_rate", "market"])
    labels = [
        f"{row.market} ({'DB' if row.scenario == 'dry_bulb' else 'WB'}, n={row.member_n})"
        for row in stable.itertuples()
    ]
    colors = [COLORS["blue"] if value == "dry_bulb" else COLORS["teal"] for value in stable.scenario]
    y = np.arange(len(stable))
    axes[1].barh(y, stable.core_recovery_rate * 100, color=colors)
    axes[1].axvline(80, color=COLORS["red"], linestyle="--", linewidth=1)
    axes[1].set_yticks(y, labels, fontsize=6.5)
    axes[1].set_xlim(0, 105)
    axes[1].set_xlabel("Recovery across core sensitivity settings (%)")
    axes[1].set_title("b  Stability of candidate areas", loc="left", weight="bold")
    fig.tight_layout()
    for extension in ("png", "pdf"):
        fig.savefig(FIGURES / f"fig5_sensitivity_stability_v3.{extension}", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    prepare_output()
    base = load_base()
    frame = pd.read_csv(TABLES / "source_data_candidate_and_campus_metrics.csv", low_memory=False)
    pareto = pd.read_csv(TABLES / "table_pareto_candidates.csv", low_memory=False)
    sensitivity, stability, area_stability = focused_sensitivity(frame, pareto, base)
    campus_market, campus_summary = campus_cluster_bootstrap(frame, pareto, base)
    sensitivity.to_csv(TABLES / "table_focused_sensitivity_v3.csv", index=False, encoding="utf-8-sig")
    stability.to_csv(TABLES / "table_candidate_stability_v3.csv", index=False, encoding="utf-8-sig")
    area_stability.to_csv(TABLES / "table_search_area_stability_v3.csv", index=False, encoding="utf-8-sig")
    campus_market.to_csv(TABLES / "table_campus_market_benchmark_v3.csv", index=False, encoding="utf-8-sig")
    campus_summary.to_csv(TABLES / "table_campus_cluster_bootstrap_v3.csv", index=False, encoding="utf-8-sig")
    make_figures(sensitivity, area_stability, campus_market, campus_summary)
    manifest = {
        "run_date": "2026-07-18",
        "random_seed": RNG_SEED,
        "source_table": str(SOURCE / "tables" / "source_data_candidate_and_campus_metrics.csv"),
        "grid_variants": [name for name, _, _ in grid_variants()],
        "sensitivity_setting_rows": len(sensitivity),
        "cluster_bootstrap_draws": 10000,
        "output_directory": str(RESULTS),
    }
    (RESULTS / "run_manifest_v3.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(RESULTS)


if __name__ == "__main__":
    main()
