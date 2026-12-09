import csv
from collections.abc import Sequence
from math import isclose
from pathlib import Path
from statistics import median
from time import perf_counter_ns
from typing import Any, Literal, TypedDict

import matplotlib.pyplot as plt
import numpy as np

from .closest_pair_and_mst import closest_pair, closest_pair_bruteforce, emst_bruteforce, euclidean_mst
from .delaunay_triangulation import TriangleMesh, initial_triangulation, lawson_flip
from .largest_empty_circle import largest_empty_circle, largest_empty_circle_bruteforce
from .nearest_neighbor import nearest_neighbor, nearest_neighbor_bruteforce
from .voronoi import build_voronoi, default_window

VoronoiDiagram = dict[str, Any]
Window = tuple[float, float, float, float]  # xmin, xmax, ymin, ymax
Point = tuple[float, float]
Distribution = Literal["uniform", "normal", "circle_perturbed", "grid_perturbed"]


class QueryTiming(TypedDict):
    problem: Literal["P1", "P2", "P3", "P4"]
    method: Literal[
        "brute_force", "delaunay_mesh", "prim_complete", "kruskal_delaunay",
        "voronoi_walk", "linear_scan", "voronoi_candidates", "exhaustive_candidates",
    ]
    elapsed_ns: int


class Instance(TypedDict):
    n: int
    distribution: Distribution
    seed: int


class ExperimentRow(QueryTiming, Instance):
    total_ns: int


class PreprocessingRow(Instance):
    initial_ns: int
    lawson_ns: int
    voronoi_ns: int
    flips: int
    incircle_tests: int
"""Suelo programar en C, así que todas las variables tendran tipos claros porque odio el tipado débil"""

def generate_points(rng: np.random.Generator, n: int, distribution: str) -> list[tuple[float, float]]:
    
    """Genera n puntos 2D según la distribución indicada."""

    if n < 3:
        raise ValueError("Se necesitan al menos tres puntos.")

    if distribution == "uniform":
        points = rng.uniform(0.0, 100.0, size=(n, 2))

    elif distribution == "normal":
        points = rng.normal(loc=50.0, scale=15.0, size=(n, 2))

    elif distribution == "circle_perturbed":
        angles = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
        radii = 40.0 + rng.normal(0.0, 0.5, size=n)
        x = 50.0 + radii * np.cos(angles)
        y = 50.0 + radii * np.sin(angles)
        points = np.column_stack((x, y))

    elif distribution == "grid_perturbed":
        side = int(np.ceil(np.sqrt(n)))
        axis = np.linspace(10.0, 90.0, side)
        xs, ys = np.meshgrid(axis, axis)
        grid = np.column_stack((xs.ravel(), ys.ravel()))

        if len(grid) > n:
            indices = rng.choice(len(grid), size=n, replace=False)
            grid = grid[np.sort(indices)]

        points = grid + rng.normal(0.0, 0.25, size=grid.shape)

    else:
        raise ValueError(f"Distribución desconocida: {distribution!r}")

    return [(float(x), float(y)) for x, y in points]

def benchmark_p1(
    points: Sequence[Point],
    mesh: TriangleMesh | None = None,
) -> list[QueryTiming]:

    start_ns = perf_counter_ns()
    _, brute_force_distance = closest_pair_bruteforce(points)
    elapsed_ns = perf_counter_ns() - start_ns

    timings: list[QueryTiming] = [
        {"problem": "P1", "method": "brute_force", "elapsed_ns": elapsed_ns}
    ]

    if mesh is None:
        return timings

    start_ns = perf_counter_ns()
    _, _, delaunay_distance = closest_pair(mesh)
    elapsed_ns = perf_counter_ns() - start_ns

    if not isclose(brute_force_distance, delaunay_distance):
        raise ValueError(
            f"P1 devuelve distancias distintas. "
            f"Fuerza bruta: {brute_force_distance}. Delaunay: {delaunay_distance}."
        )

    timings.append(
        {"problem": "P1", "method": "delaunay_mesh", "elapsed_ns": elapsed_ns}
    )
    return timings

def benchmark_p2(
    points: Sequence[Point],
    mesh: TriangleMesh | None = None,
) -> list[QueryTiming]:

    start_ns = perf_counter_ns()
    prim_length = emst_bruteforce(points)
    elapsed_ns = perf_counter_ns() - start_ns

    timings: list[QueryTiming] = [
        {"problem": "P2", "method": "prim_complete", "elapsed_ns": elapsed_ns}
    ]

    if mesh is None:
        return timings

    start_ns = perf_counter_ns()
    _, kruskal_length = euclidean_mst(mesh)
    elapsed_ns = perf_counter_ns() - start_ns

    if not isclose(prim_length, kruskal_length):
        raise ValueError(
            f"P2 devuelve longitudes totales distintas. "
            f"Prim: {prim_length}. Kruskal: {kruskal_length}."
        )

    timings.append(
        {"problem": "P2", "method": "kruskal_delaunay", "elapsed_ns": elapsed_ns}
    )
    return timings


def benchmark_p3(points: Sequence[Point], voronoi: VoronoiDiagram, query: Point) -> list[QueryTiming]:
    """Measure one nearest-neighbour query with Voronoi already built."""
    start_ns = perf_counter_ns()
    _, voronoi_distance = nearest_neighbor(voronoi, query)
    voronoi_ns = perf_counter_ns() - start_ns

    start_ns = perf_counter_ns()
    _, direct_distance = nearest_neighbor_bruteforce(points, query)
    direct_ns = perf_counter_ns() - start_ns

    if not isclose(voronoi_distance, direct_distance):
        raise ValueError(
            f"P3 devuelve distancias distintas para {query}. "
            f"Voronoi: {voronoi_distance}. Barrido lineal: {direct_distance}."
        )

    return [
        {"problem": "P3", "method": "voronoi_walk", "elapsed_ns": voronoi_ns},
        {"problem": "P3", "method": "linear_scan", "elapsed_ns": direct_ns},
    ]


def benchmark_p4(points: Sequence[Point], voronoi: VoronoiDiagram, window: Window, *, compare_bruteforce: bool = False) -> list[QueryTiming]:
    """Measure the largest empty circle and optionally compare its radius."""
    start_ns = perf_counter_ns()
    _, voronoi_radius = largest_empty_circle(voronoi, points, window)
    voronoi_ns = perf_counter_ns() - start_ns

    timings: list[QueryTiming] = [
        {"problem": "P4", "method": "voronoi_candidates", "elapsed_ns": voronoi_ns}
    ]

    if compare_bruteforce:
        start_ns = perf_counter_ns()
        _, reference_radius = largest_empty_circle_bruteforce(points, window)
        reference_ns = perf_counter_ns() - start_ns

        if not isclose(voronoi_radius, reference_radius):
            raise ValueError(
                f"P4 devuelve radios distintos. "
                f"Voronoi: {voronoi_radius}. Referencia: {reference_radius}."
            )

        timings.append({
            "problem": "P4",
            "method": "exhaustive_candidates",
            "elapsed_ns": reference_ns,
        })

    return timings


def run_experiments(
    sizes: Sequence[int],
    distributions: Sequence[Distribution],
    seeds: Sequence[int],
) -> tuple[list[ExperimentRow], list[PreprocessingRow]]:
    results: list[ExperimentRow] = []
    preprocessing: list[PreprocessingRow] = []

    for distribution in distributions:
        for n in sizes:
            for seed in seeds:
                rng = np.random.default_rng([seed, n, list(distributions).index(distribution)])
                points = generate_points(rng, n, distribution)
                instance: Instance = {"n": n, "distribution": distribution, "seed": seed}

                start_ns = perf_counter_ns()
                triangles = initial_triangulation(points)
                mesh = TriangleMesh()
                for triangle in triangles:
                    mesh.add_triangle(*triangle)
                initial_ns = perf_counter_ns() - start_ns

                start_ns = perf_counter_ns()
                flips, incircle_tests = lawson_flip(mesh)
                lawson_ns = perf_counter_ns() - start_ns

                start_ns = perf_counter_ns()
                voronoi = build_voronoi(mesh)
                voronoi_ns = perf_counter_ns() - start_ns

                preprocessing.append({
                    **instance,
                    "initial_ns": initial_ns,
                    "lawson_ns": lawson_ns,
                    "voronoi_ns": voronoi_ns,
                    "flips": flips,
                    "incircle_tests": incircle_tests,
                })

                window = default_window(points)
                xmin, xmax, ymin, ymax = window
                query = (float(rng.uniform(xmin, xmax)), float(rng.uniform(ymin, ymax)))
                timings = benchmark_p1(points, mesh) + benchmark_p2(points, mesh)
                timings += benchmark_p3(points, voronoi, query)
                timings += benchmark_p4(points, voronoi, window, compare_bruteforce=n <= 30)

                delaunay_ns = initial_ns + lawson_ns
                preparation_by_method = {
                    "delaunay_mesh": delaunay_ns,
                    "kruskal_delaunay": delaunay_ns,
                    "voronoi_walk": delaunay_ns + voronoi_ns,
                    "voronoi_candidates": delaunay_ns + voronoi_ns,
                }

                for timing in timings:
                    results.append({
                        **instance,
                        **timing,
                        "total_ns": timing["elapsed_ns"] + preparation_by_method.get(timing["method"], 0),
                    })

    return results, preprocessing

def save_results(results: Sequence[ExperimentRow] | Sequence[PreprocessingRow], output_path: Path, columns: Sequence[str]) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open("w", encoding="utf-8", newline="") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=columns)
        writer.writeheader()
        writer.writerows(results)

def plot_query_times(results: Sequence[ExperimentRow], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    for problem in ("P1", "P2", "P3", "P4"):
        series: dict[tuple[str, str], dict[int, list[ExperimentRow]]] = {}

        for row in results:
            if row["problem"] == problem:
                key = (row["distribution"], row["method"])
                times_by_size = series.setdefault(key, {})
                times_by_size.setdefault(row["n"], []).append(row)

        if not series:
            continue

        fig, (query_ax, total_ax) = plt.subplots(1, 2, figsize=(13, 5))
        for (distribution, method), rows_by_size in sorted(series.items()):
            sizes = sorted(rows_by_size)
            label = f"{distribution} · {method}"
            query_ms = [median(row["elapsed_ns"] for row in rows_by_size[n]) / 1_000_000 for n in sizes]
            total_ms = [median(row["total_ns"] for row in rows_by_size[n]) / 1_000_000 for n in sizes]
            query_ax.plot(sizes, query_ms, marker="o", label=label)
            total_ax.plot(sizes, total_ms, marker="o")

        query_ax.set_title(f"{problem} — Query time")
        total_ax.set_title(f"{problem} — Total time from the points")
        for ax in (query_ax, total_ax):
            ax.set_xlabel("Number of points")
            ax.set_ylabel("Median time (ms)")
        query_ax.legend(fontsize="small")
        fig.tight_layout()
        fig.savefig(output_dir / f"{problem.lower()}_query_times.png", dpi=150)
        plt.close(fig)


def plot_preprocessing(results: Sequence[PreprocessingRow], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    groups: dict[Distribution, dict[int, list[PreprocessingRow]]] = {}
    for row in results:
        groups.setdefault(row["distribution"], {}).setdefault(row["n"], []).append(row)

    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    for distribution, rows_by_size in groups.items():
        sizes = sorted(rows_by_size)
        metrics = [
            [median(row["initial_ns"] for row in rows_by_size[n]) / 1_000_000 for n in sizes],
            [median(row["lawson_ns"] for row in rows_by_size[n]) / 1_000_000 for n in sizes],
            [median(row["voronoi_ns"] for row in rows_by_size[n]) / 1_000_000 for n in sizes],
            [median(row["flips"] for row in rows_by_size[n]) for n in sizes],
            [median(row["incircle_tests"] for row in rows_by_size[n]) for n in sizes],
        ]
        for ax, values in zip(axes.flat, metrics):
            ax.plot(sizes, values, marker="o", label=distribution)

    labels = [
        ("Initial triangulation", "Median time (ms)"),
        ("Lawson legalisation", "Median time (ms)"),
        ("Voronoi construction", "Median time (ms)"),
        ("Lawson flips", "Median number of flips"),
        ("In-circle tests", "Median number of evaluations"),
    ]
    for ax, (title, ylabel) in zip(axes.flat, labels):
        ax.set(title=title, xlabel="Number of points", ylabel=ylabel)
    axes[1, 2].set_axis_off()
    handles, names = axes[0, 0].get_legend_handles_labels()
    axes[1, 2].legend(handles, names, loc="center")
    fig.tight_layout()
    fig.savefig(output_dir / "preprocessing.png", dpi=150)
    plt.close(fig)


def main() -> None:
    sizes = [30, 60, 120, 250, 500]
    distributions: list[Distribution] = [
        "uniform", "normal", "circle_perturbed", "grid_perturbed"
    ]
    seeds = [10, 20, 30]
    output_dir = Path("build") / "experiments"

    results, preprocessing = run_experiments(sizes, distributions, seeds)
    instance_columns = ["n", "distribution", "seed"]
    save_results(results, output_dir / "query_times.csv", [
        *instance_columns, "problem", "method", "elapsed_ns", "total_ns",
    ])
    save_results(preprocessing, output_dir / "preprocessing.csv", [
        *instance_columns, "initial_ns", "lawson_ns", "voronoi_ns", "flips", "incircle_tests",
    ])
    plot_query_times(results, output_dir)
    plot_preprocessing(preprocessing, output_dir)


if __name__ == "__main__":
    main()
