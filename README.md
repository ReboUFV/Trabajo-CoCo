# CoCo — Triangulación de Delaunay

Proyecto de Complejidad Computacional sobre triangulación de Delaunay, diagramas de Voronoi y sus aplicaciones.

- `src/` contiene Lawson, Voronoi, los problemas P1–P4 y los experimentos de la Parte V.
- `docs/enunciado.pdf` contiene el enunciado. El informe en LaTeX irá en `docs/`.
- `build/` está reservado para ejemplos y resultados de ejemplo que se quieran compartir.
- `include/` contiene las implementaciones provisionales de las otras partes para la integración local.

## Instalación

```powershell
python -m pip install -r requirements.txt
```

La malla de Lawson almacena cada triángulo como tres puntos `(x, y)`. El enunciado asume puntos distintos en posición general.

## Ejecución desde la raíz

```powershell
python -m src.delaunay_triangulation
python -m src.experiments
```

La primera orden legaliza una malla inicial de ejemplo. La segunda mide las referencias directas de P1 y P2 y guarda el CSV y las figuras en `build/experiments/`. Los benchmarks de P1 y P2 también aceptan una malla ya legalizada. Esas mediciones incluyen la extracción de aristas que realiza cada algoritmo.

El experimento completo para puntos generados queda pendiente del constructor de la triangulación inicial. A partir de esa malla, `lawson_flip(mesh)` la legaliza y devuelve el número de flips y evaluaciones de `incircle`, y `build_voronoi(mesh)` obtiene el diagrama para P3 y P4.
