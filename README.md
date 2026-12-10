# RingBridge-TSP

A fast geometric heuristic for the Euclidean **Traveling Salesman Problem (TSP)** based on concentric polygon decomposition and minimum-cost bridge stitching.

## Why another TSP heuristic?
Standard greedy approaches like **Nearest Neighbor (NN)** only look locally. They build dense clusters early on, but almost always leave a few isolated cities on the opposite side of the map, resulting in long cross-map jumps at the very end.

**RingBridge-TSP** approaches the problem from global geometry: instead of jumping from point to point, it organizes the map into nested, non-intersecting closed loops around the center of mass and stitches them together smoothly from the inside out.

## How It Works

1. **Symmetry Balancing (Pseudo-Cities):** 
   If the map is heavily elongated (e.g., points along a highway or river), circular rings cut across the narrow strip inefficiently. The algorithm detects the main axis between the two farthest points and temporarily places two virtual "pseudo-cities" perpendicular to the midpoint to balance the coordinate grid. These virtual points are filtered out before building the actual tour.
2. **Center of Mass & Radial Slicing:** 
   Using the balanced center of mass, all real cities are grouped into concentric radial rings based on point density (`O(N)`).
3. **Angular Sorting (Nested Polygons):** 
   Within each ring, cities are sorted by their polar angle around the center of mass, forming a clean, self-intersection-free closed polygon.
4. **Bridge Stitching (`stitch_rings`):** 
   Starting from the innermost core, each closed polygon is merged with the next outer layer. The algorithm finds the closest pair of edges between the two loops, cuts them, and reconnects them with two short parallel bridges (checking both clockwise and counter-clockwise traversal to avoid crossings).

## Tour Length Comparison

Tested across multiple map topologies against classic **Nearest Neighbor (NN)** (lower is better):

| Map Type | RingBridge-TSP (Raw) | Nearest Neighbor (Raw) | RingBridge + 2-opt | NN + 2-opt |
| :--- | :---: | :---: | :---: | :---: |
| **Ring + Center ("Donut", 13 pts)** | **76.94** *(optimal)* | 76.94 | **76.94** | **76.94** |
| **3 Dense Clusters (30 pts)** | **248.12** | 257.03 | **226.40** | 239.96 |
| **Random Uniform Map (50 pts)** | **619.45** | 621.99 | **576.10** | 579.40 |
| **Average over 50 Maps (30 pts)** | **495.80** | 500.76 | **466.85** | 470.54 |

* **Time Complexity:** `O(N^2)` worst-case (dominated by edge-pair checks during ring stitching; radial and angular sorting runs in `O(N log N)`).
* **Space Complexity:** `O(N)`.

## Quick Start (C++)

```bash
g++ -O3 -std=c++17 main.cpp -o ringbridge_tsp
./ringbridge_tsp
```

## Use Cases & Roadmap (v2.0)
* **Practical Applications:** CNC PCB drilling, laser cutting path planning, UAV perimeter/area coverage around a base station, and generating diverse initial populations for genetic algorithms.
* **Planned for v2.0:**
  * Quantile-based ring slicing (equal point count per layer) to handle maps with large empty inner regions.
  * 3D generalization using nested spherical shells for volumetric drone routing and automated warehouses.
