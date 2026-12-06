# CoCo — Triangulación de Delaunay

Proyecto de Complejidad Computacional sobre triangulación de Delaunay, diagramas de Voronoi y sus aplicaciones.

- `src/experiments.py` contiene el borrador de los experimentos de la Parte V.
- `docs/enunciado.pdf` contiene el enunciado. El informe en LaTeX irá en `docs/`.
- `build/` está reservado para ejemplos y resultados de ejemplo que se quieran compartir.
- `include/` contiene las implementaciones provisionales de las otras partes para la integración local.

## Instalación

```powershell
python -m pip install -r requirements.txt
```

Los algoritmos operan sobre una secuencia de puntos `(x, y)` y, según el módulo, aristas o triángulos expresados como índices de esa secuencia. El enunciado asume puntos distintos en posición general.

La ejecución completa está pendiente de integrar la triangulación de Delaunay y de completar el script experimental. Desde la raíz, los módulos locales `include.closest_pair` e `include.euclidean_mst` se pueden importar para trabajar con aristas suministradas por el llamador.
