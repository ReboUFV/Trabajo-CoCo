# 5. Experimental analysis

## 5.1. Methodology

We tested five input sizes (30, 60, 120, 250 and 500 points) and four spatial distributions (uniform, normal, perturbed circle and perturbed grid). For each combination, we generated three instances using seeds 10, 20 and 30, for a total of 60 instances. The figures report the median across the three instances for each size and distribution.

For each instance, we timed three preprocessing stages separately: initial triangulation, Lawson’s edge-flip algorithm and construction of the Voronoi diagram. We also recorded the number of flips and calls to the `incircle` predicate during Lawson’s algorithm. The methods compared for each problem received the same input points.

We report both the query time with the required structures already available and the total time from the input points. For P1 and P2, the query time includes extracting the edges from the Delaunay triangulation. For P3, both methods answer the same single query in each instance. For P4, we ran the exhaustive reference only on the 30-point instances because its computational cost grows as `O(n⁴)`. The experiments can be reproduced by running `python -m src.experiments` from the repository root.

## 5.2. Results and discussion

The work performed by Lawson’s algorithm varied across spatial distributions. At 500 points, the perturbed grid required a median of 2,042 flips and 3,819 `incircle` evaluations. The uniform distribution required 1,752 flips and 3,392 evaluations, while the perturbed circle required 1,297 flips and 2,332 evaluations. These differences show the effect of the input geometry on the initial triangulation and the work needed to legalise it.

For 500 uniformly distributed points, the median P1 query took **0.99 ms** using the Delaunay triangulation and **16.64 ms** using brute force. Similarly, P2 took **2.87 ms** with Kruskal on Delaunay edges and **40.68 ms** with Prim on the complete graph. These results are consistent with the lower computational cost of processing the edges of a planar triangulation once it is available. For P1, the median total time reached **1,257.49 ms** when initial triangulation and legalisation were included. Brute force was therefore faster overall for this standalone task on the measured inputs.

For P3 on the same input size and distribution, the Voronoi walk took **0.045 ms**, compared with **0.118 ms** for the linear scan. Including preprocessing made the linear scan faster overall for a single query. Since we measured one query per instance, these experiments cannot establish the number of queries needed to recover the preprocessing cost. For P4, the exhaustive reference provides a comparison at 30 points, and the Voronoi-based measurements show how the implemented method behaves across the full range of sizes.

## 5.3. Conclusion

In the measured cases, reusing an existing geometric structure reduced the time of individual operations. The cost of building that structure was substantial for this implementation, so the ranking of methods depended on whether preprocessing was included. This distinction matters when choosing an algorithm for a standalone task or for several operations on the same set of points.
