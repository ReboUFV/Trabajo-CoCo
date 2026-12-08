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
from .delaunay_triangulation import TriangleMesh
from .largest_empty_circle import largest_empty_circle, largest_empty_circle_bruteforce
from .nearest_neighbor import nearest_neighbor, nearest_neighbor_bruteforce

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


class ExperimentRow(QueryTiming):
    n: int
    distribution: Distribution
    seed: int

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


def run_experiments(sizes: Sequence[int], distributions: Sequence[Distribution], seeds: Sequence[int]) -> list[ExperimentRow]:
    results: list[ExperimentRow] = []

    for distribution in distributions:
        for n in sizes:
            for seed in seeds:
                rng = np.random.default_rng(seed)
                points = generate_points(rng, n, distribution)
                timings = benchmark_p1(points) + benchmark_p2(points)

                for timing in timings:
                    results.append({
                        "n": n,
                        "distribution": distribution,
                        "seed": seed,
                        "problem": timing["problem"],
                        "method": timing["method"],
                        "elapsed_ns": timing["elapsed_ns"],
                    })

    return results

def save_results(results: Sequence[ExperimentRow], output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    columns = ["n", "distribution", "seed", "problem", "method", "elapsed_ns"]

    with output_path.open("w", encoding="utf-8", newline="") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=columns)
        writer.writeheader()
        writer.writerows(results)

def plot_query_times(results: Sequence[ExperimentRow], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    for problem in ("P1", "P2", "P3", "P4"):
        series: dict[tuple[str, str], dict[int, list[int]]] = {}

        for row in results:
            if row["problem"] == problem:
                key = (row["distribution"], row["method"])
                times_by_size = series.setdefault(key, {})
                times_by_size.setdefault(row["n"], []).append(row["elapsed_ns"])

        if not series:
            continue

        fig, ax = plt.subplots()

        for (distribution, method), times_by_size in sorted(series.items()):
            sizes = sorted(times_by_size)
            times_ms = [median(times_by_size[n]) / 1_000_000 for n in sizes]
            ax.plot(sizes, times_ms, marker="o", label=f"{distribution} · {method}")

        ax.set_title(f"{problem} — Tiempo de consulta")
        ax.set_xlabel("Número de puntos")
        ax.set_ylabel("Tiempo mediano (ms)")
        ax.legend()
        fig.tight_layout()
        fig.savefig(output_dir / f"{problem.lower()}_query_times.png", dpi=150)
        plt.close(fig)


def main() -> None:
    sizes = [30, 60, 120, 250, 500]
    distributions: list[Distribution] = [
        "uniform", "normal", "circle_perturbed", "grid_perturbed"
    ]
    seeds = [10, 20, 30]
    output_dir = Path("build") / "experiments"

    results = run_experiments(sizes, distributions, seeds)
    save_results(results, output_dir / "query_times.csv")
    plot_query_times(results, output_dir)


if __name__ == "__main__":
    main()
