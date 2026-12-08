import csv
from math import isclose
from pathlib import Path
from statistics import median
from time import perf_counter_ns

import matplotlib.pyplot as plt
import numpy as np

from include.closest_pair import closest_pair, closest_pair_bruteforce
from include.euclidean_mst import emst, emst_bruteforce
from collections.abc import Collection, Sequence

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
    edges: Collection[Edge] | None = None,
) -> list[QueryTiming]:

    start_ns = perf_counter_ns()
    _, brute_force_distance = closest_pair_bruteforce(points)
    elapsed_ns = perf_counter_ns() - start_ns

    timings: list[QueryTiming] = [
        {"problem": "P1", "method": "brute_force", "elapsed_ns": elapsed_ns}
    ]

    if edges is None:
        return timings

    start_ns = perf_counter_ns()
    _, delaunay_distance = closest_pair(points, edges)
    elapsed_ns = perf_counter_ns() - start_ns

    if not isclose(brute_force_distance, delaunay_distance):
        raise ValueError(
            f"P1 devuelve distancias distintas. "
            f"Fuerza bruta: {brute_force_distance}. Delaunay: {delaunay_distance}."
        )

    timings.append(
        {"problem": "P1", "method": "delaunay_edges", "elapsed_ns": elapsed_ns}
    )
    return timings

def benchmark_p2(
    points: Sequence[Point],
    edges: Collection[Edge] | None = None,
) -> list[QueryTiming]:

    start_ns = perf_counter_ns()
    prim_length = emst_bruteforce(points)
    elapsed_ns = perf_counter_ns() - start_ns

    timings: list[QueryTiming] = [
        {"problem": "P2", "method": "prim_complete", "elapsed_ns": elapsed_ns}
    ]

    if edges is None:
        return timings

    start_ns = perf_counter_ns()
    _, kruskal_length = emst(points, edges)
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
