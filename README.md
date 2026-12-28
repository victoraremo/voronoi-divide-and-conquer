# Voronoi Diagrams via Divide-and-Conquer

Term project, Graduate Algorithms. The code builds the Voronoi diagram of a planar
point set with the Shamos–Hoey / Guibas–Stolfi divide-and-conquer algorithm, stores it
in a DCEL, extracts the Delaunay triangulation as its dual, and computes the Euclidean
minimum spanning tree with Kruskal's algorithm on the Delaunay edges.

The algorithm itself is pure Python (standard library only).

## Layout

| Path | Contents |
|---|---|
| `voronoi_dc/predicates.py` | Exact orientation and in-circle predicates (float filter + rational fallback), circumcentre |
| `voronoi_dc/delaunay.py` | Quad-edge mesh and the divide-and-conquer construction (base cases, linear merge) |
| `voronoi_dc/dcel.py` | The Voronoi DCEL, its invariant checker, and the mesh → DCEL conversion |
| `voronoi_dc/voronoi.py` | `build_voronoi(points)`: sort, deduplicate, construct, convert |
| `voronoi_dc/emst.py` | Union-find, Kruskal on Delaunay edges, O(n²) Prim baseline |
| `voronoi_dc/bruteforce.py` | O(n³) Delaunay baseline and the other independent validators |
| `voronoi_dc/generators.py` | Random and degenerate test inputs |
| `tests/test_voronoi.py` | 25 unit tests |
| `experiments/` | Scripts that produce everything in `results/` |
| `results/` | Correctness log, timing data, figures |
| `report/Report.pdf` | The written report (`report/build_report.py` regenerates it) |
| `slides/Voronoi Slides - Presentation.pptx` | Presentation slides |
| `main.py` | Command-line driver |

## Requirements and build

Python 3.9 or newer. There is nothing to compile.

```
python -m pip install -r requirements.txt   # only for figures and report
```

`matplotlib` and `reportlab` are needed only to regenerate the figures and the PDF.
The library, the tests and the experiments need nothing.

## Usage

```
python main.py --random 100000 --emst --validate
python main.py --input points.txt --emst --json diagram.json
```

```python
from voronoi_dc import build_voronoi, emst_from_dcel

dcel = build_voronoi([(0, 0), (4, 0), (0, 4), (4, 4.1), (2, 2.05)])
dcel.vertices            # Voronoi vertices (circumcentres)
dcel.cell(2)             # half-edges around the cell of site 2, counter-clockwise
dcel.delaunay_edges()    # dual edges (i, j)
tree, length = emst_from_dcel(dcel)
```

## Reproducing the results

Run from the project root:

```
python -m unittest discover -s tests -v       # unit tests (about 30 s)
python experiments/run_correctness.py         # results/correctness_log.txt (about 2 min)
python experiments/run_timing.py              # results/timing.csv, timing_summary.json (about 5 min)
python experiments/run_naive_predicates.py    # results/naive_predicates_log.txt
python experiments/make_figures.py            # results/fig_*.png
python report/build_report.py                 # report/Report.pdf
```

`run_timing.py --quick` stops at n = 10⁴.

## Data structures

### Quad-edge mesh (used during construction)

The quad-edge structure of Guibas and Stolfi stores a subdivision and its dual in the
same records. Quad-edge `q` owns four directed edges, stored at indices `4q … 4q+3` of
two flat lists:

| Edge | Meaning | Index arithmetic |
|---|---|---|
| `e` | Delaunay edge, origin → destination | |
| `rot(e)` | its dual Voronoi edge, right face → left face | `(e & -4) \| ((e + 1) & 3)` |
| `sym(e)` | the reversed Delaunay edge | `e ^ 2` |
| `invrot(e)` | the reversed dual edge | `(e & -4) \| ((e + 3) & 3)` |

* `onext[e]` is the next edge counter-clockwise around the origin of `e`.
* `org[e]` is the origin site of a primal edge.

Everything else is derived: `oprev(e) = rot(onext[rot(e)])`,
`lnext(e) = rot(onext[invrot(e)])`, `rprev(e) = onext[sym(e)]`. Two O(1) operations
change the topology: `make_edge` and `splice`. Records of deleted edges are recycled
through a free list.

Because each record holds a Delaunay edge and the Voronoi edge crossing it, building the
Delaunay triangulation by divide and conquer builds the Voronoi diagram by divide and
conquer. The merge is described below in both vocabularies.

### Voronoi DCEL (the output)

Parallel integer lists; ids are list indices.

| Record | Fields |
|---|---|
| Face `f` (the cell of `sites[f]`) | `face_edge[f]`: one half-edge on its boundary |
| Vertex `v` | `vertices[v]`: coordinates; `vertex_sites[v]`: its three equidistant sites; `vertex_edge[v]`: one outgoing half-edge |
| Half-edge `h` | `he_origin[h]`, `he_twin[h]`, `he_next[h]`, `he_prev[h]`, `he_face[h]` (the cell on its left) |

* Cells are traversed counter-clockwise by following `he_next`.
* Unbounded cells are closed through one symbolic vertex at infinity (`INFINITY = -1`),
  so every cell boundary is a cycle. A ray is a half-edge with one endpoint at
  infinity; `edge_segment(h, far)` returns its geometry.
* The Delaunay edge dual to `h` is `(he_face[h], he_face[he_twin[h]])`.
* `validate()` checks twin/next/prev consistency, face labels, and Euler's formula.

The conversion from the mesh is one linear pass. The half-edge dual to the directed
Delaunay edge `p → q` starts at the circumcentre of the triangle on its right, ends at
the circumcentre of the triangle on its left, lies in the cell of `p`, has the dual of
`q → p` as twin and the dual of `onext(p → q)` as next.

## The merge procedure

Sites are sorted by `(x, y)` once. `build(lo, hi)` splits the index range at its
midpoint, recurses, and merges. Base cases are 2 sites (one edge) and 3 sites (a
triangle, or a path if collinear).

`merge` joins the triangulations of the left half `L` and right half `R`. In Voronoi
terms it traces the **separating chain**: the monotone chain of Voronoi edges whose two
cells belong to different halves.

1. **Lower common tangent.** Walk down the two convex hulls until the segment joining
   them has both hulls on one side. This first cross edge `basel` is dual to the bottom
   ray of the chain.
2. **Left candidate.** Take the first edge counter-clockwise from `basel` around its
   `L` endpoint. While the next edge around that endpoint ends inside the circle through
   `basel` and the candidate's far end, delete the candidate and move on. In Voronoi
   terms the deleted edge is a piece of Vor(L) on the wrong side of the chain.
3. **Right candidate.** The mirror image around the `R` endpoint.
4. **Zip.** If neither candidate is above `basel`, it is the upper tangent and the merge
   is finished. Otherwise connect the candidate whose circle does not contain the
   other; the circle's centre is the next vertex of the chain. The new cross edge
   becomes `basel`; go to step 2.

**Why it is linear.** The tangent walk only advances. Every zipper iteration creates one
cross edge, and there are O(n) edges in the result. Every in-circle test in steps 2–3
either deletes an edge, which is never looked at again, or ends its loop. So the merge
does O(|L| + |R|) work, which gives T(n) = 2T(n/2) + Θ(n) = Θ(n log n).

The cross edges of the top-level merge are kept in `dcel.chain` (as half-edges) so the
chain can be drawn; see `results/fig_diagram.png`.

## Degeneracies

| Situation | Handling |
|---|---|
| Rounding in predicates | Float evaluation with Shewchuk's error bound; exact rational re-evaluation when the bound is not met. The sign is always correct. |
| Four or more cocircular sites | Any valid Delaunay triangulation is produced. A degree-k Voronoi vertex appears as k − 2 coincident vertices joined by zero-length edges. |
| Collinear sites on the hull | Strict predicates; no zero-area triangles are created. |
| All sites collinear | A path; the diagram is n − 1 parallel lines with no finite vertex (half-edges with both ends at infinity). |
| Equal x-coordinates | Lexicographic sort by `(x, y)`. |
| Duplicate points | Merged; `dcel.input_index` maps each site to its first occurrence. |
| n = 0, 1, 2 | Handled (no edges, no edges, one bisector line). |

Known limitations:

* Vertex coordinates are floating-point circumcentres. Topology is exact, coordinates
  are not, and they are ill-conditioned for nearly collinear triples.
* Zero-length edges at degenerate vertices are not contracted.
* The exact fallback is slow when it is needed often: 2000 nearly cocircular points
  take about 0.5 s against about 0.09 s for random points. Integer grids are not
  affected.
* Memory use is about 2.3 kB per site because of Python's boxed integers; see the
  report, Section 6.3.

## Results in brief

* `results/correctness_log.txt`: 76 checks against brute-force baselines, all passing.
* `results/timing_summary.json` and `results/fig_timing.png`: timing for n = 10² … 10⁵
  with the fit to c·n·log₂n.
* `results/naive_predicates_log.txt`: the same constructor with unfiltered
  floating-point predicates, for comparison.
