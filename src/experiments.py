import os
import time
from collections import deque
import numpy as np
import matplotlib.pyplot as plt
from scipy.spatial import Delaunay as ScipyDelaunay

# ==============================================================================
# 1. GENERACIÓN DE DISTRIBUCIONES DE PUNTOS
# ==============================================================================

def generate_points(rng: np.random.Generator, n: int, distribution: str) -> list[tuple[float, float]]:
