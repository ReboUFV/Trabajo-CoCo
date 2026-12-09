"""Project checks. Run from the repository root with unittest discovery."""

import csv
import os
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import warnings

os.environ["MPLBACKEND"] = "Agg"

import matplotlib.pyplot as plt

from src.closest_pair_and_mst import closest_pair, euclidean_mst
from src.delaunay_triangulation import TriangleMesh, initial_triangulation, lawson_flip, orient, verify_delaunay, verify_triangulation
from src.experiments import plot_preprocessing, plot_query_times, run_experiments, save_results
from src.largest_empty_circle import largest_empty_circle, largest_empty_circle_bruteforce
from src.nearest_neighbor import nearest_neighbor, nearest_neighbor_bruteforce
from src.voronoi import build_voronoi, dist2, verify_voronoi


ROOT = Path(__file__).resolve().parents[1]


class ProjectTests(unittest.TestCase):
    def test_module_demos(self):
        demos = {
            "delaunay_triangulation": ("Flips performed: 1", "delaunay_flips.png"),
            "voronoi": ("Correct: True", "delaunay_voronoi.png"),
            "closest_pair_and_mst": ("P2 total length:", "part4.png"),
            "nearest_neighbor": ("Bruteforce:", None),
            "largest_empty_circle": ("Bruteforce:", None),
        }
        with TemporaryDirectory() as work:
            env = dict(os.environ, PYTHONPATH=str(ROOT))
            for name, (expected_output, figure) in demos.items():
                with self.subTest(module=name):
                    result = subprocess.run(
                        [sys.executable, "-B", "-m", f"src.{name}"],
                        cwd=work, env=env, capture_output=True, text=True, timeout=30,
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertIn(expected_output, result.stdout)
                    if figure:
                        self.assertGreater((Path(work) / figure).stat().st_size, 0)

    def test_part_iv_interactive_example_figures(self):
        examples = {
            "nearest_neighbor": "P3: Nearest-neighbour query",
            "largest_empty_circle": "P4: Largest empty circle in W",
        }
        with TemporaryDirectory() as work:
            for name, title in examples.items():
                with self.subTest(module=name):
                    output = Path(work) / f"{name}.png"

                    def save_shown_figure():
                        self.assertEqual(len(plt.get_fignums()), 1)
                        figure = plt.gcf()
                        self.assertEqual(figure.axes[0].get_title(), title)
                        figure.savefig(output)

                    plt.close("all")
                    try:
                        with patch.object(plt, "show", side_effect=save_shown_figure) as show:
                            with warnings.catch_warnings():
                                warnings.filterwarnings(
                                    "ignore", message=r".*found in sys\.modules.*", category=RuntimeWarning,
                                )
                                runpy.run_module(f"src.{name}", run_name="__main__")
                        show.assert_called_once_with()
                        self.assertGreater(output.stat().st_size, 0)
                    finally:
                        plt.close("all")

    def test_initial_triangulation_with_interior_points(self):
        points = [(0, 0), (6, 0), (5, 5), (0, 4), (2, 1), (3, 3)]
        triangles = initial_triangulation(points)
        areas = [orient(*triangle) for triangle in triangles]
        self.assertEqual(len(triangles), 6)
        self.assertEqual({p for triangle in triangles for p in triangle}, set(points))
        self.assertTrue(all(area > 0 for area in areas))
        self.assertEqual(sum(areas), 50)

        mesh = TriangleMesh()
        for triangle in triangles:
            mesh.add_triangle(*triangle)
        lawson_flip(mesh)
        self.assertTrue(verify_delaunay(mesh, points))

    def test_verify_triangulation(self):
        points = [(0, 0), (6, 0), (5, 5), (0, 4), (2, 1), (3, 3)]
        mesh = TriangleMesh()
        for triangle in initial_triangulation(points):
            mesh.add_triangle(*triangle)
        self.assertTrue(verify_triangulation(mesh, points))
        lawson_flip(mesh)
        self.assertTrue(verify_triangulation(mesh, points))

        # A triangulation with a missing triangle does not cover the hull
        broken = TriangleMesh()
        for triangle in initial_triangulation(points)[:-1]:
            broken.add_triangle(*triangle)
        with self.assertRaises(AssertionError):
            verify_triangulation(broken, points)

    def test_run_on_new_points(self):
        with TemporaryDirectory() as work:
            env = dict(os.environ, PYTHONPATH=str(ROOT))
            result = subprocess.run(
                [sys.executable, "-B", "-m", "src.run", str(ROOT / "data" / "example_points.txt"), "4.5", "6"],
                cwd=work, env=env, capture_output=True, text=True, timeout=60,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("Delaunay triangulation correct", result.stdout)
            self.assertIn("nearest site: (6, 5)", result.stdout)
            for figure in ["delaunay_flips.png", "delaunay_voronoi.png", "part4.png",
                           "p3_nearest_neighbor.png", "p4_largest_empty_circle.png"]:
                self.assertGreater((Path(work) / figure).stat().st_size, 0)

    def test_geometry_pipeline(self):
        points = [(0, 0), (3, 0), (0, 4)]
        triangles = initial_triangulation(points)
        self.assertEqual({p for triangle in triangles for p in triangle}, set(points))
        self.assertEqual(sum(orient(*triangle) for triangle in triangles), 12)
        mesh = TriangleMesh()
        for triangle in triangles:
            mesh.add_triangle(*triangle)
        self.assertEqual(lawson_flip(mesh), (0, 0))
        self.assertTrue(verify_delaunay(mesh, points))
        diagram = build_voronoi(mesh)
        self.assertTrue(verify_voronoi(mesh, diagram, points))
        self.assertEqual(closest_pair(mesh)[2], 3)
        tree, length = euclidean_mst(mesh)
        self.assertEqual(len(tree), 2)
        self.assertEqual(length, 7)
        for query in [(0, 0), (1.5, 0), (10, 10)]:
            with self.subTest(query=query):
                self.assertAlmostEqual(
                    nearest_neighbor(diagram, query)[1],
                    nearest_neighbor_bruteforce(points, query)[1],
                )
        window = (0, 3, 0, 4)
        center, radius = largest_empty_circle(diagram, points, window)
        self.assertTrue(0 <= center[0] <= 3 and 0 <= center[1] <= 4)
        self.assertAlmostEqual(radius**2, min(dist2(center, point) for point in points))
        self.assertAlmostEqual(radius, largest_empty_circle_bruteforce(points, window)[1])

    def test_experiments_and_outputs(self):
        results, prep = run_experiments([6, 12], ["uniform", "grid_perturbed"], [10])
        self.assertEqual(len(prep), 4)
        self.assertEqual(len(results), 32)
        self.assertEqual({row["problem"] for row in results}, {"P1", "P2", "P3", "P4"})
        self.assertTrue(all(row["total_ns"] >= row["elapsed_ns"] >= 0 for row in results))

        with TemporaryDirectory() as work:
            output = Path(work)
            for filename, rows in [("query_times.csv", results), ("preprocessing.csv", prep)]:
                path = output / filename
                save_results(rows, path, list(rows[0]))
                with path.open(encoding="utf-8", newline="") as stream:
                    self.assertEqual(len(list(csv.DictReader(stream))), len(rows))
            plot_query_times(results, output)
            plot_preprocessing(prep, output)
            self.assertEqual(
                {path.name for path in output.glob("*.png")},
                {"preprocessing.png", *(f"p{i}_query_times.png" for i in range(1, 5))},
            )
