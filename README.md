# CoCo — Triangulación de Delaunay

Proyecto de Complejidad Computacional sobre triangulación de Delaunay, diagramas de Voronoi y sus aplicaciones.

- `src/` contiene Lawson, Voronoi, los problemas P1–P4, los experimentos de la Parte V y el script `run.py` para ejecutar todo sobre puntos nuevos.
- `data/` contiene un ejemplo de fichero de entrada (`example_points.txt`, los 9 puntos de las figuras 2 a 5 del informe).
- `docs/enunciado.pdf` contiene el enunciado.
- `build/` contiene los resultados de los experimentos (`build/experiments/`).

## Instalación

```powershell
python -m pip install -r requirements.txt
```

La malla (`TriangleMesh`) guarda cada triángulo con sus tres vértices `(x, y)` en sentido antihorario y un diccionario `edge_to_tris` (arista → triángulos) con las adyacencias. El enunciado asume puntos distintos en posición general.

## Formato de entrada

Un fichero de texto con un punto por línea, con las dos coordenadas separadas por espacios o por una coma. Las líneas vacías y las que empiezan por `#` se ignoran. Se recomiendan coordenadas enteras, porque así `orient` e `incircle` son exactos.

```text
# x y
0 0
2 6
3 3
```

## Ejecución desde la raíz

Ejecutar todo el proyecto sobre un conjunto de puntos nuevo:

```powershell
python -m src.run data/example_points.txt
python -m src.run data/example_points.txt 4.5 6
```

El script lee los puntos, construye y verifica la triangulación inicial, la legaliza con Lawson (muestra el número de flips y de evaluaciones de `incircle`), comprueba la propiedad del círculo vacío, construye Voronoi y resuelve P1–P4. Los dos números opcionales son el punto de consulta `q` de P3 (por defecto, el centro de los puntos). Para P4 se usa como ventana `W` el rectángulo que contiene los puntos. Las figuras se guardan en la carpeta desde la que se ejecuta; la figura de los flips solo se dibuja con 12 puntos o menos, porque tiene un panel por flip.

Demos de cada parte y experimentos:

```powershell
python -m src.delaunay_triangulation
python -m src.voronoi
python -m src.closest_pair_and_mst
python -m src.nearest_neighbor
python -m src.largest_empty_circle
python -m src.experiments
```

La primera orden legaliza una malla de ejemplo y dibuja los flips de un ejemplo de 8 puntos. Las demos de Voronoi y de P1–P4 usan los 9 puntos de `data/example_points.txt`. La última genera puntos con semillas fijas, construye la triangulación inicial, la legaliza con Lawson, construye Voronoi y mide P1–P4.

Los resultados de los experimentos se guardan en `build/experiments/`.

- `preprocessing.csv` registra los tiempos de las tres fases y los contadores reales de flips y evaluaciones de `incircle`.
- `query_times.csv` registra el tiempo de consulta y el tiempo total, que suma el preprocesamiento necesario para ese método. P1 y P2 extraen las aristas dentro de sus consultas. P3 mide una consulta por instancia y P4 compara con la referencia exhaustiva hasta 30 puntos. La selección de la consulta y la preparación de la ventana son parte de la generación de entradas.
- Cada instancia usa como semilla la combinación de la semilla, el tamaño y la distribución, así que las instancias son independientes.
- Las cinco figuras muestran las medianas por tamaño y distribución para las consultas y el preprocesamiento.

## Pruebas automatizadas

Desde la raíz del repositorio, después de instalar las dependencias, ejecuta:

```powershell
python -B -m unittest discover -s tests -v
```

La suite comprueba la triangulación inicial y la consistencia de su representación (`verify_triangulation`), la propiedad del círculo vacío después de Lawson, Voronoi, P1–P4, el script `run.py` sobre el fichero de ejemplo y una ejecución reducida de la Parte V. Ejecuta las demos con un backend sin ventana y comprueba sus figuras en carpetas temporales.
