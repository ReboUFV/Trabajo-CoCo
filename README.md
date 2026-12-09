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

La primera orden legaliza una malla de ejemplo. La segunda genera puntos con semillas fijas, construye la triangulación inicial, la legaliza con Lawson, construye Voronoi y mide P1–P4.

Los resultados se guardan en `build/experiments/`.

- `preprocessing.csv` registra los tiempos de las tres fases y los contadores reales de flips y evaluaciones de `incircle`.
- `query_times.csv` registra el tiempo de consulta y el tiempo total, que suma el preprocesamiento necesario para ese método. P1 y P2 extraen las aristas dentro de sus consultas. P3 mide una consulta por instancia y P4 compara con la referencia exhaustiva hasta 30 puntos. La selección de la consulta y la preparación de la ventana son parte de la generación de entradas.
- Las cinco figuras muestran las medianas por tamaño y distribución para las consultas y el preprocesamiento.

## Pruebas automatizadas

Desde la raíz del repositorio, después de instalar las dependencias, ejecuta:

```powershell
python -B -m unittest discover -s tests -v
```

La suite comprueba la triangulación inicial, la propiedad del círculo vacío después de Lawson, Voronoi, P1–P4 y una ejecución reducida de la Parte V. Ejecuta las demos con un backend sin ventana y comprueba sus figuras en carpetas temporales.
