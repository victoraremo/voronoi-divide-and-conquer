"""Generate report/Report.pdf from the experiment outputs in results/.

    python report/build_report.py

Requires reportlab, and matplotlib (only for its bundled DejaVu fonts).
"""

import json
import math
import os
import re

import matplotlib
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (Image, KeepTogether, PageBreak, Paragraph,
                                SimpleDocTemplate, Spacer, Table, TableStyle)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
FONTS = os.path.join(os.path.dirname(matplotlib.__file__), "mpl-data", "fonts", "ttf")
for name, fname in (("Body", "DejaVuSerif.ttf"), ("Body-B", "DejaVuSerif-Bold.ttf"),
                    ("Body-I", "DejaVuSerif-Italic.ttf"), ("Body-BI", "DejaVuSerif-BoldItalic.ttf"),
                    ("Mono", "DejaVuSansMono.ttf")):
    pdfmetrics.registerFont(TTFont(name, os.path.join(FONTS, fname)))
pdfmetrics.registerFontFamily("Body", normal="Body", bold="Body-B", italic="Body-I", boldItalic="Body-BI")

SIZE = 9.3
body = ParagraphStyle("body", fontName="Body", fontSize=SIZE, leading=12.6, alignment=TA_JUSTIFY, spaceAfter=5)
eq = ParagraphStyle("eq", parent=body, alignment=TA_CENTER, spaceBefore=2, spaceAfter=6)
h1 = ParagraphStyle("h1", fontName="Body-B", fontSize=12.5, leading=16, spaceBefore=9, spaceAfter=4,
                    textColor=colors.HexColor("#1a365d"))
h2 = ParagraphStyle("h2", fontName="Body-B", fontSize=10, leading=13, spaceBefore=6, spaceAfter=3)
title = ParagraphStyle("title", fontName="Body-B", fontSize=17, leading=21, alignment=TA_CENTER, spaceAfter=4)
sub = ParagraphStyle("sub", fontName="Body", fontSize=9.5, leading=13, alignment=TA_CENTER, spaceAfter=2,
                     textColor=colors.HexColor("#4a5568"))
cap = ParagraphStyle("cap", fontName="Body-I", fontSize=8.2, leading=10.5, alignment=TA_JUSTIFY, spaceAfter=7)
bullet = ParagraphStyle("bullet", parent=body, leftIndent=14, bulletIndent=4, spaceAfter=2.5)
ref = ParagraphStyle("ref", parent=body, fontSize=8.6, leading=11.2, leftIndent=16, firstLineIndent=-16, spaceAfter=2.5)
cell = ParagraphStyle("cell", fontName="Body", fontSize=8, leading=10)

story = []
P = lambda t: story.append(Paragraph(t, body))
EQ = lambda t: story.append(Paragraph(t, eq))
H1 = lambda t: story.append(Paragraph(t, h1))
H2 = lambda t: story.append(Paragraph(t, h2))
B = lambda t: story.append(Paragraph(t, bullet, bulletText="•"))


def figure(fname, caption, width=16.4 * cm):
    from reportlab.lib.utils import ImageReader
    path = os.path.join(RES, fname)
    w, h = ImageReader(path).getSize()
    story.append(KeepTogether([Image(path, width=width, height=width * h / w),
                               Paragraph(caption, cap)]))


def table(rows, widths, caption):
    data = [[Paragraph(str(c), cell) for c in r] for r in rows]
    t = Table(data, colWidths=widths, hAlign="CENTER")
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
        ("LINEBELOW", (0, 0), (-1, 0), 0.6, colors.HexColor("#4a5568")),
        ("LINEBELOW", (0, 1), (-1, -1), 0.25, colors.HexColor("#cbd5e0")),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
        ("TOPPADDING", (0, 0), (-1, -1), 2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
    ]))
    story.append(KeepTogether([Paragraph(caption, cap), t, Spacer(1, 6)]))


# ---- experiment numbers -------------------------------------------------------
with open(os.path.join(RES, "timing_summary.json")) as fh:
    S = json.load(fh)
with open(os.path.join(RES, "correctness_log.txt")) as fh:
    LOG = fh.read()
N_PASS = len(re.findall(r"\bPASS\b", LOG))
N_FAIL = len(re.findall(r"\bFAIL\b", LOG))
sizes = S["sizes"]
M = {n: S["means"][str(n)] for n in sizes}
FIT = S["fits"]
c_fit, r2_fit = FIT["n log2 n"]["c"], FIT["n log2 n"]["r2"]
req = S["fit_required_sizes"]
norm = [1e6 * M[n]["total"] / (n * math.log2(n)) for n in sizes]
mem = S["memory"]
big = str(max(int(k) for k in mem))
bps = mem[big]["bytes_per_site"]
ops = [(M[n]["cross"] + M[n]["deleted"]) / (n * math.log2(n)) for n in sizes]
nmax = sizes[-1]

# =============================== title ==========================================
story.append(Paragraph("Constructing and Applying Voronoi Diagrams<br/>via Divide-and-Conquer", title))
story.append(Paragraph("Graduate Algorithms — Term Project Report", sub))
story.append(Paragraph("Team: Victor Aremo, Lama Jallow", sub))
story.append(Spacer(1, 8))

# =============================== 1 ==============================================
H1("1. Introduction and Problem Statement")
P("Given a set <i>S</i> = {<i>p</i><sub>1</sub>, …, <i>p</i><sub><i>n</i></sub>} of sites in the plane, the "
  "<b>Voronoi cell</b> of <i>p</i><sub><i>i</i></sub> is the set of points at least as close to "
  "<i>p</i><sub><i>i</i></sub> as to any other site, "
  "<i>V</i>(<i>p</i><sub><i>i</i></sub>) = {<i>x</i> ∈ ℝ² : ‖<i>x</i> − <i>p</i><sub><i>i</i></sub>‖ "
  "≤ ‖<i>x</i> − <i>p</i><sub><i>j</i></sub>‖ for all <i>j</i> ≠ <i>i</i>}. Each cell is an "
  "intersection of half-planes, hence a convex polygon (possibly unbounded), and the cells partition the plane. "
  "The <b>Delaunay triangulation</b> DT(<i>S</i>) is the straight-line dual: two sites are joined when their cells "
  "share an edge, and a Voronoi vertex equidistant from three sites corresponds to a triangle whose circumcircle "
  "contains no site in its interior (the <i>empty-circle property</i>).")
P("This project builds the diagram from scratch with the classical divide-and-conquer algorithm of Shamos and Hoey "
  "[1] in the formulation of Guibas and Stolfi [2], stores it in a doubly-connected edge list (DCEL), proves and "
  "measures its Θ(<i>n</i> log <i>n</i>) running time, shows that this is optimal, and then uses the dual to "
  "compute the Euclidean minimum spanning tree (EMST) greedily with Kruskal's algorithm on only <i>O</i>(<i>n</i>) "
  "candidate edges. Our contributions are:")
B("a complete implementation in pure Python (no third-party code in the algorithm) that handles 10<super>5</super> "
  "sites, with <b>exact</b> geometric predicates so that collinear and cocircular inputs are handled correctly "
  "rather than merely tolerated;")
B("a validation suite of %d checks against independent brute-force baselines (an <i>O</i>(<i>n</i>³) Delaunay "
  "construction, an <i>O</i>(<i>n</i>²) Voronoi-vertex check, and <i>O</i>(<i>n</i>²) Prim), all of which pass;" % N_PASS)
B("a formal analysis (recurrence, Master Theorem, lower bound by reduction) together with timing experiments whose "
  "fit to <i>c</i>·<i>n</i> log<sub>2</sub> <i>n</i> has <i>R</i>² = %.4f;" % r2_fit)
B("a critical comparison with Fortune's sweep-line algorithm and an assessment of robustness and scalability.")

# =============================== 2 ==============================================
H1("2. Algorithm Design")
H2("2.1 Representation: one structure for the diagram and its dual")
P("During construction we use the <b>quad-edge</b> structure of Guibas and Stolfi [2]. A quad-edge record stores a "
  "Delaunay edge <i>e</i> together with the Voronoi edge that crosses it: the four directed edges of a record are "
  "<i>e</i>, its dual Rot(<i>e</i>) (directed from the face on the right of <i>e</i> to the face on its left), "
  "the reverse Sym(<i>e</i>) and the reversed dual. A single pointer per directed edge, Onext, gives the next edge "
  "counter-clockwise around the origin; all other navigation (Oprev, Lnext, Rprev) is derived from Onext and Rot. "
  "Two operations modify the structure: MakeEdge and Splice, each <i>O</i>(1). In our code a record is four "
  "consecutive slots of flat arrays, so Rot and Sym are index arithmetic (Sym(<i>e</i>) = <i>e</i> xor 2).")
P("Because primal and dual are the same record, <i>constructing the Delaunay triangulation by divide and conquer "
  "is constructing the Voronoi diagram by divide and conquer</i>; no step is skipped, each is simply phrased on "
  "whichever side is more convenient. The dictionary is: a Delaunay edge joining a site of <i>L</i> to a site of "
  "<i>R</i> (a <i>cross edge</i>) is the dual of one edge of the <b>separating chain</b> between Vor(<i>L</i>) and "
  "Vor(<i>R</i>); deleting a Delaunay edge of DT(<i>L</i>) clips away a Voronoi edge of Vor(<i>L</i>) that lies on "
  "the far side of the chain; and the lower and upper common tangents of the two convex hulls are the duals of the "
  "two unbounded rays in which the chain begins and ends. After construction a linear pass converts the mesh into "
  "the Voronoi DCEL (Section 2.4).")
H2("2.2 Divide and base cases")
P("Sites are sorted once lexicographically by (<i>x</i>, <i>y</i>) and exact duplicates are merged. The recursion "
  "splits the sorted array at its median index into <i>L</i> and <i>R</i>, so the two halves are separated by a "
  "vertical line (ties in <i>x</i> are broken by <i>y</i>, which is equivalent to an infinitesimal rotation and "
  "makes vertical lines of sites harmless). The base cases are subproblems of two sites (one edge; its dual is the "
  "perpendicular bisector) and three sites (a triangle with one Voronoi vertex, or a two-edge path if the three "
  "sites are collinear). Each call returns two handles: the counter-clockwise hull edge leaving the leftmost site "
  "and the clockwise hull edge leaving the rightmost site.")
H2("2.3 Merge: tracing the separating chain")
P("The separating chain σ is the locus of points equidistant from their nearest site in <i>L</i> and their "
  "nearest site in <i>R</i>. Because <i>L</i> and <i>R</i> are separated by a vertical line, σ is a single "
  "<i>y</i>-monotone polygonal chain; Vor(<i>S</i>) is Vor(<i>L</i>) to its left, Vor(<i>R</i>) to its right, and "
  "σ itself [1, 5]. The merge traces σ from bottom to top:")
B("<b>Lower tangent.</b> Starting from the rightmost site of <i>L</i> and the leftmost site of <i>R</i>, walk the "
  "two hulls downwards until both hulls lie on one side of the connecting segment. This segment, <i>basel</i>, is the "
  "first cross edge; its dual is the lower unbounded ray of σ.")
B("<b>Candidates.</b> Let <i>basel</i> join <i>l</i> ∈ <i>L</i> and <i>r</i> ∈ <i>R</i>. The next vertex of "
  "σ is where the bisector of <i>l</i>, <i>r</i> first leaves the cell of <i>l</i> in Vor(<i>L</i>) or the cell of "
  "<i>r</i> in Vor(<i>R</i>). On the left, the candidate is the first edge <i>lcand</i> counter-clockwise from "
  "<i>basel</i> around <i>l</i>. While the next edge around <i>l</i> ends at a site inside the circle through "
  "<i>l</i>, <i>r</i> and the far end of <i>lcand</i>, <i>lcand</i> is not Delaunay in <i>S</i>: it is "
  "<b>deleted</b> (its Voronoi edge lies beyond σ) and the next edge becomes the candidate. The right side is "
  "symmetric.")
B("<b>Zip.</b> Of the two surviving candidates, the one whose circle (through <i>l</i>, <i>r</i> and the candidate "
  "apex) does not contain the other apex is chosen. That circle is empty, so its centre is a Voronoi vertex of "
  "<i>S</i> on σ, of degree three: σ enters along the bisector of <i>l</i>, <i>r</i>, an old edge of "
  "Vor(<i>L</i>) or Vor(<i>R</i>) ends there, and σ leaves along a new bisector. The new cross edge becomes "
  "<i>basel</i>.")
B("<b>Upper tangent.</b> When neither candidate lies above <i>basel</i>, <i>basel</i> is the upper common tangent, "
  "whose dual is the upper ray of σ, and the merge ends.")
P("Figure 1(a) shows the chain recorded by the top-level merge of a 60-site input: it is exactly the set of "
  "Voronoi edges whose two cells belong to different halves.")
figure("fig_diagram.png",
       "Figure 1. Output of the implementation for 60 random sites. (a) Voronoi DCEL with the separating chain of "
       "the final merge in red (sites of L filled, sites of R hollow). (b) The dual Delaunay triangulation read off the DCEL twin pointers. (c) The "
       "Euclidean MST obtained by Kruskal's algorithm restricted to the Delaunay edges.")
H2("2.4 The Voronoi DCEL")
P("The deliverable structure is a half-edge DCEL stored in parallel integer arrays. There is one <b>face</b> per "
  "site, one <b>vertex</b> per Delaunay triangle (its circumcentre, together with the three defining sites), and "
  "two <b>half-edges</b> per Voronoi edge with fields <i>origin</i>, <i>twin</i>, <i>next</i>, <i>prev</i> and "
  "<i>face</i> (the cell on the left). Unbounded cells are closed through a single symbolic <b>vertex at "
  "infinity</b>, so every cell boundary is a cycle and no special cases are needed when traversing; a ray is a "
  "half-edge with one endpoint at infinity whose direction is recovered from its two sites. The conversion walks "
  "each face of the triangulation once: the half-edge dual to the directed Delaunay edge <i>p</i>→<i>q</i> "
  "runs from the circumcentre of the triangle on its right to that of the triangle on its left, lies in the cell of "
  "<i>p</i>, has as <i>twin</i> the dual of <i>q</i>→<i>p</i>, and as <i>next</i> the dual of Onext(<i>p</i>→"
  "<i>q</i>). The Delaunay edges required by Task 3 are read back as the pairs "
  "(<i>face</i>(<i>h</i>), <i>face</i>(<i>twin</i>(<i>h</i>))).")
H2("2.5 Exact predicates and degeneracies")
P("The algorithm branches only on two predicates: the orientation of three sites and the in-circle test for four "
  "sites, both signs of small determinants. We evaluate them in floating point with Shewchuk's forward error "
  "bounds [6]; whenever the result is smaller than the bound, the determinant is recomputed <i>exactly</i> in "
  "rational arithmetic (every IEEE double is a rational number). The returned sign is therefore always correct, "
  "and a zero means the input is truly degenerate. All tests in the algorithm are strict, which resolves "
  "degeneracies consistently: for four cocircular sites either diagonal is accepted (a Voronoi vertex of degree "
  "four is represented as two coincident degree-three vertices joined by a zero-length edge), and collinear hull "
  "sites never create zero-area triangles. A set of entirely collinear sites yields a path whose dual is a family "
  "of parallel lines with no finite vertex. This achieves the effect of symbolic perturbation for the topology "
  "without perturbing any coordinate.")

# =============================== 3 ==============================================
H1("3. Complexity Analysis")
H2("3.1 Size of the diagram")
P("<b>Lemma 1.</b> For <i>n</i> ≥ 3 sites that are not all collinear, Vor(<i>S</i>) has at most 2<i>n</i> − 5 vertices and 3<i>n</i> − 6 "
  "edges. <i>Proof.</i> Add a vertex at infinity joining all rays; the result is a connected planar graph with "
  "<i>v</i> + 1 vertices, <i>e</i> edges and <i>n</i> faces, so Euler's formula gives (<i>v</i> + 1) − <i>e</i> + "
  "<i>n</i> = 2. Every vertex has degree at least 3, so 2<i>e</i> ≥ 3(<i>v</i> + 1). Substituting yields "
  "<i>v</i> ≤ 2<i>n</i> − 5 and <i>e</i> ≤ 3<i>n</i> − 6. □  In general position with <i>h</i> sites "
  "on the convex hull the counts are exactly <i>v</i> = 2<i>n</i> − 2 − <i>h</i> and <i>e</i> = 3<i>n</i> − 3 "
  "− <i>h</i>, which our test-suite asserts on the DCEL.")
H2("3.2 The merge step is linear")
P("<b>Lemma 2.</b> Merging Vor(<i>L</i>) and Vor(<i>R</i>) with |<i>L</i>| + |<i>R</i>| = <i>m</i> takes "
  "<i>O</i>(<i>m</i>) time. <i>Proof.</i> We charge every unit of work to an edge. "
  "(i) <i>Tangent search:</i> each step advances along the hull of <i>L</i> or of <i>R</i> and never returns, so it "
  "costs <i>O</i>(<i>m</i>). "
  "(ii) <i>Zipper iterations:</i> every iteration except the last creates one cross edge. Cross edges are edges of "
  "DT(<i>L</i> ∪ <i>R</i>), which has at most 3<i>m</i> − 6 edges by Lemma 1, so there are <i>O</i>(<i>m</i>) "
  "iterations. Apart from deletions, an iteration performs a constant number of predicate evaluations and pointer "
  "updates. "
  "(iii) <i>Deletions:</i> each in-circle test inside the two elimination loops either deletes an edge or ends the "
  "loop. A deleted edge belonged to DT(<i>L</i>) or DT(<i>R</i>), which together have fewer than 3<i>m</i> edges, "
  "and a deleted edge is never re-examined. Hence the loops perform <i>O</i>(<i>m</i>) tests in total over the "
  "whole merge, even though a single iteration may delete many edges (an amortised argument). "
  "Summing, the merge performs <i>O</i>(<i>m</i>) constant-time operations. □")
P("Two structural facts make this possible. First, σ is monotone, so the zipper never backtracks. Second, every "
  "Voronoi vertex has degree three in general position, so at each chain vertex exactly one old edge is met and the "
  "decision “left or right” needs a single in-circle test; with exact predicates a degree-<i>k</i> vertex is "
  "processed as <i>k</i> − 2 degree-three vertices and the bound is unaffected. Experimentally, the number of "
  "edges created plus deleted, summed over <i>all</i> merges, is between %.2f and %.2f per site per recursion level "
  "for every <i>n</i> tested (Figure 2(c)): the constant hidden in the <i>O</i>(<i>m</i>) is below one edge per "
  "site." % (min(ops), max(ops)))
H2("3.3 Recurrence and the Master Theorem")
P("Let <i>T</i>(<i>n</i>) be the worst-case time of the recursive procedure on <i>n</i> presorted sites. Dividing "
  "is <i>O</i>(1) (an index computation), the two recursive calls cost <i>T</i>(⌈<i>n</i>/2⌉) and "
  "<i>T</i>(⌊<i>n</i>/2⌋), and the merge costs at most <i>cn</i> by Lemma 2. It also costs Ω(<i>n</i>) "
  "in the worst case, because the chain can have Θ(<i>n</i>) edges. Hence")
EQ("<i>T</i>(<i>n</i>) = <i>T</i>(⌈<i>n</i>/2⌉) + <i>T</i>(⌊<i>n</i>/2⌋) + Θ(<i>n</i>),  "
   "<i>T</i>(<i>n</i>) = Θ(1) for <i>n</i> ≤ 3,   i.e.   <i>T</i>(<i>n</i>) = 2<i>T</i>(<i>n</i>/2) + Θ(<i>n</i>).")
P("<b>Master Theorem.</b> Here <i>a</i> = 2, <i>b</i> = 2 and <i>f</i>(<i>n</i>) = Θ(<i>n</i>). The critical "
  "exponent is log<sub><i>b</i></sub> <i>a</i> = log<sub>2</sub> 2 = 1, so <i>f</i>(<i>n</i>) = "
  "Θ(<i>n</i><super>log<sub>b</sub> a</super>) = Θ(<i>n</i>). This is Case 2 (the work is the same at every "
  "level of the recursion tree), and therefore")
EQ("<i>T</i>(<i>n</i>) = Θ(<i>n</i><super>log<sub>b</sub> a</super> log <i>n</i>) = Θ(<i>n</i> log <i>n</i>).")
P("<i>Verification by the recursion tree.</i> Level <i>i</i> has 2<super><i>i</i></super> subproblems of size "
  "<i>n</i>/2<super><i>i</i></super>, each paying <i>c</i>·<i>n</i>/2<super><i>i</i></super> to merge, so each "
  "level costs <i>cn</i>; there are ⌈log<sub>2</sub>(<i>n</i>/3)⌉ + 1 levels, giving "
  "<i>cn</i> log<sub>2</sub> <i>n</i> + <i>O</i>(<i>n</i>). Floors and ceilings do not change the solution (by "
  "induction with the hypothesis <i>T</i>(<i>k</i>) ≤ <i>c'k</i> log<sub>2</sub> <i>k</i> − <i>dk</i>). The "
  "initial sort costs <i>O</i>(<i>n</i> log <i>n</i>) once and the DCEL extraction <i>O</i>(<i>n</i>), so the whole "
  "construction is Θ(<i>n</i> log <i>n</i>) time and, by Lemma 1, Θ(<i>n</i>) space; the recursion depth is "
  "<i>O</i>(log <i>n</i>).")
H2("3.4 Optimality: an Ω(<i>n</i> log <i>n</i>) lower bound by reduction")
P("<b>Theorem 1.</b> In the algebraic decision-tree model, any algorithm that constructs the Voronoi diagram of "
  "<i>n</i> sites needs Ω(<i>n</i> log <i>n</i>) time in the worst case.")
P("<i>Proof.</i> We reduce <b>closest pair</b> to Voronoi construction in linear time. "
  "<i>Claim:</i> if (<i>p</i>, <i>q</i>) is a closest pair of <i>S</i>, then <i>V</i>(<i>p</i>) and <i>V</i>(<i>q</i>) "
  "share an edge. Let <i>m</i> be the midpoint of <i>pq</i> and <i>δ</i> = ‖<i>p</i> − <i>q</i>‖. If "
  "some other site <i>s</i> satisfied ‖<i>s</i> − <i>m</i>‖ ≤ <i>δ</i>/2, then <i>s</i> would lie in "
  "the closed disc with diameter <i>pq</i>, and every point of that disc other than <i>q</i> is at distance less "
  "than <i>δ</i> from <i>p</i>, contradicting minimality of <i>δ</i>. So <i>m</i> is strictly closer to "
  "<i>p</i> and <i>q</i> than to any other site, and by continuity so is a neighbourhood of <i>m</i> on the "
  "bisector: a piece of the bisector is a Voronoi edge between <i>p</i> and <i>q</i>. "
  "<i>Reduction:</i> given an instance of closest pair, build Vor(<i>S</i>) and scan its at most 3<i>n</i> − 6 "
  "edges, returning the pair of sites with the smallest separation; by the claim this is a closest pair, and the "
  "scan is <i>O</i>(<i>n</i>). Thus <i>T</i><sub>closest-pair</sub>(<i>n</i>) ≤ <i>T</i><sub>Voronoi</sub>(<i>n</i>) "
  "+ <i>O</i>(<i>n</i>).")
P("Closest pair in turn solves <b>element uniqueness</b>: <i>n</i> reals <i>x</i><sub>1</sub>, …, "
  "<i>x</i><sub><i>n</i></sub> are distinct iff the closest pair among the points (<i>x</i><sub><i>i</i></sub>, 0) has "
  "positive distance. Ben-Or [4] proved that element uniqueness requires Ω(<i>n</i> log <i>n</i>) operations in "
  "the algebraic decision-tree (indeed algebraic computation-tree) model, because the set of “yes” instances "
  "has <i>n</i>! connected components and a tree of height <i>h</i> can separate only 2<super><i>O</i>(<i>h</i>)</super> "
  "of them. Chaining the reductions, <i>T</i><sub>Voronoi</sub>(<i>n</i>) ≥ "
  "<i>T</i><sub>uniqueness</sub>(<i>n</i>) − <i>O</i>(<i>n</i>) = Ω(<i>n</i> log <i>n</i>). □")
P("Together with Section 3.3 this shows that the divide-and-conquer algorithm is asymptotically optimal: its upper "
  "bound matches the lower bound to within a constant factor. The reduction is implemented and tested (the closest "
  "pair found by scanning the DCEL equals the brute-force answer on every instance tried). Two caveats on the "
  "model are worth stating: the bound concerns real-number inputs accessed through algebraic tests, so it does not "
  "forbid faster algorithms for integer coordinates on a word RAM; and it is a worst-case bound, so expected-linear "
  "methods for special input distributions (e.g. bucketing uniformly distributed sites) do not contradict it.")

# =============================== 4 ==============================================
H1("4. Greedy EMST via the Delaunay Triangulation")
H2("4.1 Why restricting to Delaunay edges is safe")
P("Consider the complete graph <i>K</i>(<i>S</i>) with Euclidean edge weights. Its MST could be found by Prim or "
  "Kruskal directly, but there are <i>n</i>(<i>n</i> − 1)/2 candidate edges. The following theorem removes all but "
  "at most 3<i>n</i> − 6 of them.")
P("<b>Theorem 2.</b> Every Euclidean minimum spanning tree of <i>S</i> is a subgraph of DT(<i>S</i>).")
P("<i>Proof.</i> Let <i>T</i> be an MST and <i>pq</i> one of its edges; let <i>D</i> be the closed disc with "
  "diameter <i>pq</i>. "
  "<i>Step 1 (exchange argument): D contains no site other than p and q.</i> Suppose a site <i>r</i> ∉ {<i>p</i>, "
  "<i>q</i>} lies in <i>D</i>. Then the angle <i>prq</i> is at least 90°, so <i>pq</i> is the strictly longest "
  "side of triangle <i>pqr</i>: ‖<i>p</i> − <i>r</i>‖ &lt; ‖<i>p</i> − <i>q</i>‖ and "
  "‖<i>q</i> − <i>r</i>‖ &lt; ‖<i>p</i> − <i>q</i>‖. Removing <i>pq</i> from <i>T</i> splits "
  "it into two components, <i>T<sub>p</sub></i> ∋ <i>p</i> and <i>T<sub>q</sub></i> ∋ <i>q</i>; this is a cut "
  "of <i>S</i>. The site <i>r</i> is in one of them. If <i>r</i> ∈ <i>T<sub>p</sub></i>, the edge <i>rq</i> "
  "crosses the cut and <i>T</i> − <i>pq</i> + <i>rq</i> is a spanning tree that is strictly lighter than "
  "<i>T</i>; if <i>r</i> ∈ <i>T<sub>q</sub></i>, use <i>rp</i> instead. Either way <i>T</i> was not minimum, a "
  "contradiction. (Equivalently, by the cycle property: <i>pq</i> is the unique heaviest edge of the triangle "
  "<i>p</i>, <i>r</i>, <i>q</i>, so it belongs to no MST.) "
  "<i>Step 2 (empty circle ⇒ Delaunay).</i> By Step 1 the centre <i>m</i> of <i>D</i> is at distance "
  "‖<i>p</i> − <i>q</i>‖/2 from <i>p</i> and <i>q</i> and strictly farther from every other site. As in the "
  "proof of Theorem 1, a neighbourhood of <i>m</i> on the bisector of <i>p</i>, <i>q</i> is then a Voronoi edge "
  "separating <i>V</i>(<i>p</i>) from <i>V</i>(<i>q</i>), so <i>pq</i> is a Delaunay edge. □")
P("The argument needs no general-position assumption: the disc is <i>closed</i>, the inequalities are strict, and "
  "the Voronoi edge through <i>m</i> has positive length, so <i>pq</i> belongs to <i>every</i> Delaunay "
  "triangulation even when cocircular sites make the triangulation non-unique. The chain of inclusions is "
  "EMST ⊆ Gabriel graph ⊆ DT [7]. In the language of the cut property: for every cut "
  "(<i>A</i>, <i>S</i> − <i>A</i>), a lightest crossing edge is safe, and Theorem 2 says that every edge an MST "
  "algorithm could ever select for such a cut is already present in DT(<i>S</i>).")
H2("4.2 Kruskal's greedy choice under the restriction")
P("Kruskal's algorithm scans edges by non-decreasing weight and keeps an edge iff it joins two different "
  "components of the current forest; a union-find structure answers that test. Its correctness is the greedy "
  "(exchange) property of the <b>graphic matroid</b>, whose independent sets are the forests: the greedy algorithm "
  "returns a minimum-weight basis of any weighted matroid. Restricting the ground set to the Delaunay edges gives "
  "the graphic matroid of DT(<i>S</i>), which is connected and spans <i>S</i>, so greedy returns a minimum spanning "
  "tree <i>T'</i> of DT(<i>S</i>). By Theorem 2 some (in fact every) MST of the complete graph is a spanning tree of "
  "DT(<i>S</i>), so <i>w</i>(<i>T'</i>) ≤ <i>w</i>(EMST); and <i>T'</i> is a spanning tree of the complete graph, "
  "so <i>w</i>(<i>T'</i>) ≥ <i>w</i>(EMST). Hence <i>T'</i> is an EMST.")
P("Operationally, running Kruskal on the Delaunay edges produces exactly the run of Kruskal on the complete graph "
  "with the non-Delaunay edges skipped. Skipping them changes nothing because each such edge <i>pq</i> would be "
  "rejected anyway: by Step 1 there is a site <i>r</i> in its diametral disc with <i>pr</i> and <i>qr</i> strictly "
  "shorter, and inductively <i>p</i> and <i>q</i> are already connected through shorter edges by the time <i>pq</i> "
  "is examined. The Delaunay triangulation thus acts as a certificate that discards Θ(<i>n</i>²) hopeless "
  "candidates before the greedy algorithm starts.")
P("<b>Cost.</b> Extracting the at most 3<i>n</i> − 6 Delaunay edges from the DCEL is <i>O</i>(<i>n</i>); sorting "
  "them is <i>O</i>(<i>n</i> log <i>n</i>); and the 2|<i>E</i>| find and <i>n</i> − 1 union operations with union "
  "by size and path compression cost <i>O</i>(<i>n</i> α(<i>n</i>)). The EMST therefore costs "
  "<i>O</i>(<i>n</i> log <i>n</i>) in total, against Θ(<i>n</i>²) for Prim on the complete graph and "
  "Θ(<i>n</i>² log <i>n</i>) for Kruskal on all pairs. This is again optimal, since the EMST also solves "
  "element uniqueness (its shortest edge is a closest pair). We compare edges by squared length, which is monotone "
  "in length and avoids rounding in square roots.")
H2("4.3 Verification")
P("For every <i>n</i> ∈ {5, 20, 50, 100, 200, 300, 400, 500} and three seeds each, the tree returned by Kruskal "
  "on the Delaunay edges was compared with the tree returned by an independent <i>O</i>(<i>n</i>²) Prim on the "
  "complete graph: the total lengths agree to 10 significant digits and the <b>edge sets are identical</b> in all "
  "24 runs (for <i>n</i> = 500, about 1,480 candidate edges instead of 124,750). On degenerate inputs with tied weights "
  "(a 20 × 20 grid, 300 collinear sites, 60 exactly cocircular sites, random lattice points, clustered points) "
  "the MST is not unique, so total weights are compared; they agree in every case. Figure 1(c) shows an example.")

# =============================== 5 ==============================================
H1("5. Experimental Results")
H2("5.1 Setup")
P("All code is pure Python %s (standard library only for the algorithm) run on %s. Sites are drawn uniformly at "
  "random from the unit square with fixed seeds. Construction time covers sorting, the divide-and-conquer phase and "
  "DCEL extraction, and excludes point generation and I/O. For each <i>n</i> we use %d independent point sets; each "
  "measurement is the minimum of %d repetitions, the usual estimator for wall-clock time since operating-system "
  "noise only ever adds time." % (S["python"], S["system"].split("-")[0] + " " + S["system"].split("-")[1],
                                    S["trials"], S.get("reps", 1)))
H2("5.2 Running time")
rows = [["n", "sort (s)", "D&amp;C (s)", "DCEL (s)", "total (s)", "std (s)",
         "total / (n log₂ n)  (µs)", "EMST (s)"]]
for n, nv in zip(sizes, norm):
    m = M[n]
    rows.append(["%d" % n, "%.4f" % m["sort"], "%.4f" % m["dc"], "%.4f" % m["dcel"], "%.4f" % m["total"],
                 "%.4f" % m["std_total"], "%.2f" % nv, "%.4f" % m["emst"]])
table(rows, [1.6 * cm, 1.7 * cm, 1.8 * cm, 1.8 * cm, 1.8 * cm, 1.7 * cm, 3.6 * cm, 1.8 * cm],
      "Table 1. Mean construction time over %d trials per size, by phase. The EMST column is the additional time "
      "for Kruskal on the Delaunay edges." % S["trials"])
P("A least-squares fit of <i>t</i> = <i>c</i>·<i>n</i> log<sub>2</sub> <i>n</i> through the origin over all %d "
  "runs gives <b><i>c</i> = %.2f µs and <i>R</i>² = %.4f</b> (restricted to the four required sizes "
  "10², 10³, 10⁴, 10⁵: <i>c</i> = %.2f µs, <i>R</i>² = %.4f). For comparison, the same "
  "procedure gives <i>R</i>² = %.4f for the model <i>c</i>·<i>n</i> and %.4f for <i>c</i>·<i>n</i>²; the "
  "slope of log <i>t</i> against log <i>n</i> is %.3f, i.e. slightly super-linear and far from quadratic."
  % (len(sizes) * S["trials"], c_fit * 1e6, r2_fit, req["c"] * 1e6, req["r2"], FIT["n"]["r2"], FIT["n^2"]["r2"],
     S["loglog_slope"]))
P("We interpret these numbers with some care. <i>R</i>² alone cannot separate <i>n</i> log <i>n</i> from "
  "<i>n</i> convincingly: across three decades log<sub>2</sub> <i>n</i> only grows from 6.6 to 16.6, and the fit is "
  "dominated by the largest inputs. The normalised column of Table 1 and Figure 2(b) are more informative. "
  "The ratio <i>t</i>/(<i>n</i> log<sub>2</sub> <i>n</i>) stays within a factor %.1f (%.1f–%.1f µs) over a "
  "1000-fold increase in <i>n</i>, whereas <i>t</i>/<i>n</i> grows by a factor %.1f. The normalised time is not "
  "perfectly flat: it steps up between 3,000 and 10,000 sites. We attribute this to the memory hierarchy rather "
  "than to extra algorithmic work (we did not profile cache misses directly): the "
  "<i>operation count</i> of the merge, which is independent of the machine, is flat (Figure 2(c)), while the "
  "working set grows from a few hundred kilobytes, which fits in cache, to over a hundred megabytes of boxed "
  "Python integers, which does not. We also note that <i>R</i>² for the linear model is marginally higher "
  "than for <i>n</i> log <i>n</i> when all seven sizes are used, which is the same step showing up in the fit; the "
  "data are consistent with Θ(<i>n</i> log <i>n</i>) and clearly exclude quadratic growth, but timing alone "
  "does not prove the logarithmic factor. The divide-and-conquer phase accounts for about %.0f%% of the time at "
  "<i>n</i> = %d; sorting is negligible."
  % (max(norm) / min(norm), min(norm), max(norm),
     (M[nmax]["total"] / nmax) / (M[sizes[0]]["total"] / sizes[0]),
     100 * M[nmax]["dc"] / M[nmax]["total"], nmax))
figure("fig_timing.png",
       "Figure 2. (a) Construction time for all trials with the fitted c·n log₂ n curve and an n² reference. "
       "(b) Time normalised by n log₂ n and by n. (c) Edges created plus edges deleted by all merges, divided by "
       "n log₂ n: the merge does a bounded amount of work per site per level, as Lemma 2 predicts.")
H2("5.3 Correctness")
P("The correctness log (<font name='Mono' size='8'>results/correctness_log.txt</font>) records %d checks, of which "
  "%d pass and %d fail. Its contents are summarised in Table 2. The main baseline is an independent "
  "<i>O</i>(<i>n</i>³) construction: for each of the <i>O</i>(<i>n</i>²) pairs of sites a linear scan finds "
  "the apex whose circle is empty, yielding the set of all Delaunay triangles by definition. For random inputs "
  "the set of triangles (equivalently, of Voronoi vertices with their three defining sites) produced by divide "
  "and conquer is <i>identical</i> to the brute-force set in every run, up to <i>n</i> = 200. In addition, every "
  "Voronoi vertex was checked against the definition suggested in the brief: its distances to its three sites "
  "agree to a relative error below 10<super>−13</super>, and no other site is closer."
  % (N_PASS + N_FAIL, N_PASS, N_FAIL))
table([["Check", "Runs", "Baseline", "Result"],
       ["Random sites, n = 10 … 200 (uniform and clustered)", "29", "O(n³) Delaunay by definition; DCEL invariants",
        "triangle sets identical"],
       ["Degenerate inputs (grids, cocircular, collinear, lattice, duplicates)", "11",
        "exact empty-circle test; O(n³) set of all valid triangles", "all valid"],
       ["Voronoi-vertex definition, n = 500 … 2000", "3", "O(V·n) equidistance / nearest-site scan",
        "0 violations"],
       ["Point location by walking the DCEL, 2000 queries", "1", "O(n) nearest-site scan", "0 wrong cells"],
       ["Closest pair from Voronoi edges, n = 100 … 2000", "3", "O(n²) all pairs", "equal"],
       ["EMST, n = 5 … 500 (random and degenerate)", "29", "O(n²) Prim on complete graph",
        "equal weight; equal edges"]],
      [6.2 * cm, 1.7 * cm, 5.4 * cm, 3.0 * cm],
      "Table 2. Summary of the correctness log. A further 25 unit tests (python -m unittest) cover predicates, small "
      "cases, Euler counts and ray directions.")
H2("5.4 Degeneracy handling")
P("Degenerate inputs were tested deliberately (Figure 3): square grids, in which every unit square is a cocircular "
  "quadruple and every row is collinear; 60 integer points lying <i>exactly</i> on a common circle, where all 58 "
  "Voronoi vertices coincide at the centre; the same points computed in floating point, which are a few units in "
  "the last place off the circle (the hardest case for inexact arithmetic); purely collinear sets in three "
  "orientations; duplicated sites; and coordinates of magnitude 10<super>12</super> and 10<super>−150</super>. "
  "In all cases the DCEL invariants hold and every triangle passes the exact empty-circle test. Where the Delaunay "
  "triangulation is not unique, the output is one of the valid triangulations. On uniformly random input the exact "
  "fallback is almost never needed: at <i>n</i> = %d a run makes about 1.9 million orientation and 2.9 million "
  "in-circle evaluations, of which %d and about %s respectively fall back to exact arithmetic. We checked that "
  "every one of those is a call in which the query site coincides with a site defining the circle, where the "
  "determinant is exactly zero; none is a genuine near-degeneracy. Robustness therefore costs under 1%% of the "
  "predicate calls on typical data."
  % (nmax, round(M[nmax]["exact_orient"]), "{:,}".format(int(round(M[nmax]["exact_incircle"], -2)))))
figure("fig_degenerate.png",
       "Figure 3. Degenerate inputs (Voronoi edges blue, Delaunay edges orange). (a) Grid: each degree-4 vertex is "
       "two coincident vertices; one diagonal is chosen per square. (b) Cocircular sites with a collinear row. "
       "(c) Collinear sites: the diagram is a set of parallel lines.", width=15.2 * cm)

# =============================== 6 ==============================================
H1("6. Critical Reflection")
H2("6.1 Divide-and-conquer versus Fortune's sweep line")
P("Both algorithms run in Θ(<i>n</i> log <i>n</i>) time and Θ(<i>n</i>) space, so the choice rests on constants "
  "and engineering. <b>Fortune's algorithm</b> [3] sweeps a line across the plane, maintaining the beach line of "
  "parabolic arcs in a balanced search tree and site and circle events in a priority queue. It is conceptually "
  "elegant and produces the Voronoi diagram directly, but each of the Θ(<i>n</i>) events costs "
  "<i>O</i>(log <i>n</i>) in pointer-chasing tree and heap operations, circle events must be invalidated when arcs "
  "disappear, and its predicates involve breakpoints of parabolas, i.e. square roots, which are much harder to "
  "evaluate exactly than our two polynomial determinants. <b>Divide and conquer</b> needs only a sort and array-"
  "based edge records; its inner loop is the in-circle test; its recursion works on contiguous index ranges and is "
  "naturally cache-friendly, and the two halves can be processed in parallel. In published comparisons Dwyer's "
  "variant of divide and conquer (alternating cut directions) is consistently among the fastest sequential methods, "
  "and it is the default algorithm of Shewchuk's <i>Triangle</i> for that reason [6, 8]. Its difficulties are the "
  "subtlety of the merge (the order of deletions and the handle updates are easy to get wrong) and that it is "
  "inherently offline.")
P("<b>Our choice for a production system</b> would be divide and conquer with exact adaptive predicates, in a "
  "compiled language, when all sites are known in advance and the output is needed as a whole — the common "
  "case in meshing, GIS and nearest-neighbour preprocessing. It has the smallest constants, the simplest "
  "predicates to make robust, and a straightforward parallelisation. We would choose Fortune's algorithm when the "
  "diagram must be produced in sweep order or with <i>O</i>(beach line) working memory (streaming output), or for "
  "generalised sites such as weighted points and segments, to which the sweep extends more naturally; and "
  "randomised incremental insertion when sites arrive online. In practice we would first consider a mature library "
  "(CGAL, Qhull, Triangle) before writing either.")
H2("6.2 Robustness")
P("The theory assumes <i>general position</i>: no three sites collinear and no four cocircular. This guarantees "
  "that every Voronoi vertex has degree three, that the Delaunay triangulation is unique, and that every predicate "
  "is non-zero. When the assumption fails, two different things can go wrong. With <i>exact</i> zero predicates the "
  "structure is merely ambiguous (which diagonal of a cocircular quadruple?), and a consistent tie-breaking rule "
  "suffices. With <i>rounded</i> predicates the danger is far worse: near-degenerate configurations return "
  "inconsistent signs, and the algorithm can delete an edge it later needs, build crossing edges, or loop forever. "
  "We measured exactly this by re-running our constructor with plain floating-point determinants on 11 inputs "
  "(<font name='Mono' size='8'>results/naive_predicates_log.txt</font>): it <b>failed on 6 of them</b>. On 300 and "
  "600 points computed on a circle the merge produced a face that is not a triangle and the run aborted; on 500 "
  "collinear points on an oblique line it reported 44 spurious sliver triangles; and on a rotated grid and on "
  "scaled lattice points it returned triangles that violate the exact empty-circle test. With exact predicates all "
  "11 inputs are correct. Our remedy (Section 2.5) is exact evaluation behind a floating-point filter, with strict comparisons "
  "throughout, lexicographic sorting for equal <i>x</i>-coordinates, and merging of duplicate sites.")
P("Limitations remain and should be stated. (i) Topology is exact but <i>geometry is not</i>: Voronoi vertex "
  "coordinates are circumcentres computed in floating point, and for nearly collinear triples they are "
  "ill-conditioned (far away and imprecise), so coincident vertices of a degenerate configuration may differ in "
  "the last digits. (ii) Degree-<i>k</i> vertices are represented by zero-length edges rather than merged; a "
  "client that needs true degree-<i>k</i> vertices must contract them. (iii) Duplicate sites are merged, so the "
  "DCEL has one face per distinct point. (iv) The exact fallback uses rational arithmetic, which is slow when it "
  "is needed often. A 100 × 100 integer grid costs the same as 10<super>4</super> random sites (0.9 s), because "
  "exact arithmetic on small integers is cheap, but 2000 nearly cocircular points take 0.5 s against roughly "
  "0.09 s for random sites. "
  "Shewchuk's adaptive expansions [6] would remove most of that penalty.")
H2("6.3 Scalability")
P("Time is not the binding constraint of this implementation; memory is. Measured with <font name='Mono' size='8'>"
  "tracemalloc</font>, peak memory is about <b>%.1f kB per site</b> (%.0f MB at <i>n</i> = %s), independent of "
  "<i>n</i>. The cause is Python's object model: each array slot is an 8-byte pointer to a separately allocated "
  "28-byte integer, and vertices are tuples of boxed floats; the quad-edge mesh and the DCEL coexist at the peak. "
  "Extrapolating, <i>n</i> = 10<super>6</super> needs roughly %.1f GB and about %.0f minutes, which is feasible, "
  "but <i>n</i> ≈ 7 × 10<super>6</super> needs about %.0f GB, the whole RAM of a 16 GB laptop, while the "
  "predicted running time is still only about %.0f minutes. The implementation therefore becomes <b>memory-bound "
  "at a few million sites</b>; well before that (from about 10<super>4</super> sites, Table 1) the constant "
  "factor rises, which we attribute to the working set leaving the CPU caches."
  % (bps / 1000, mem[big]["peak_bytes"] / 2 ** 20, "{:,}".format(int(big)),
     bps * 1e6 / 2 ** 30, c_fit * 1e6 * math.log2(1e6) / 60,
     bps * 7e6 / 2 ** 30, c_fit * 7e6 * math.log2(7e6) / 60))
P("For <i>n</i> &gt; 10<super>6</super> we would change the data structures as follows. "
  "(1) <b>Unboxed arrays:</b> store Onext and origins in typed 32-bit arrays; a quad-edge then costs 24 bytes "
  "and the whole mesh about 75 bytes per site, a reduction of more than an order of magnitude (and with it most of "
  "the cache misses). (2) <b>One structure at a time:</b> free the quad-edge mesh as soon as the DCEL is "
  "extracted, or keep only a compact triangle-based structure (three vertex and three neighbour indices per "
  "triangle, about 48 bytes per site) and derive Voronoi cells on demand. (3) <b>Compiled inner loop:</b> the "
  "predicates dominate the running time and would be one to two orders of magnitude faster in C or Rust. "
  "(4) <b>Locality and parallelism:</b> alternate vertical and horizontal cuts as in Dwyer's variant to keep "
  "merges short, and run the two recursive calls on separate cores; only the top few merges are sequential. "
  "(5) <b>Beyond main memory:</b> partition into vertical strips, triangulate each strip independently, and merge "
  "strips pairwise with the same linear merge, which touches only the edges near each chain. We already recycle "
  "the records of deleted edges, which reduced the number of allocated quad-edges by a factor of three.")

# =============================== 7 ==============================================
H1("7. References")
for r in [
    "[1] M. I. Shamos and D. Hoey. Closest-point problems. <i>Proc. 16th IEEE Symposium on Foundations of Computer "
    "Science (FOCS)</i>, pp. 151–162, 1975.",
    "[2] L. Guibas and J. Stolfi. Primitives for the manipulation of general subdivisions and the computation of "
    "Voronoi diagrams. <i>ACM Transactions on Graphics</i>, 4(2):74–123, 1985.",
    "[3] S. Fortune. A sweepline algorithm for Voronoi diagrams. <i>Algorithmica</i>, 2:153–174, 1987.",
    "[4] M. Ben-Or. Lower bounds for algebraic computation trees. <i>Proc. 15th ACM Symposium on Theory of Computing "
    "(STOC)</i>, pp. 80–86, 1983.",
    "[5] F. P. Preparata and M. I. Shamos. <i>Computational Geometry: An Introduction</i>. Springer, 1985.",
    "[6] J. R. Shewchuk. Adaptive precision floating-point arithmetic and fast robust geometric predicates. "
    "<i>Discrete &amp; Computational Geometry</i>, 18(3):305–363, 1997; and Triangle: engineering a 2D quality mesh "
    "generator and Delaunay triangulator. <i>Applied Computational Geometry</i>, LNCS 1148, pp. 203–222, 1996.",
    "[7] M. de Berg, O. Cheong, M. van Kreveld and M. Overmars. <i>Computational Geometry: Algorithms and "
    "Applications</i>, 3rd ed. Springer, 2008 (Chapters 7 and 9).",
    "[8] R. A. Dwyer. A faster divide-and-conquer algorithm for constructing Delaunay triangulations. "
    "<i>Algorithmica</i>, 2:137–151, 1987.",
    "[9] T. H. Cormen, C. E. Leiserson, R. L. Rivest and C. Stein. <i>Introduction to Algorithms</i>, 4th ed. MIT "
    "Press, 2022 (Master Theorem, Chapter 4; greedy algorithms, Chapter 15; minimum spanning trees, Chapter 21).",
]:
    story.append(Paragraph(r, ref))


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Body", 8)
    canvas.setFillColor(colors.HexColor("#718096"))
    canvas.drawCentredString(A4[0] / 2, 1.1 * cm, "%d" % doc.page)
    canvas.restoreState()


out = os.path.join(ROOT, "report", "Report.pdf")
doc = SimpleDocTemplate(out, pagesize=A4, leftMargin=2.1 * cm, rightMargin=2.1 * cm,
                        topMargin=1.9 * cm, bottomMargin=1.9 * cm,
                        title="Constructing and Applying Voronoi Diagrams via Divide-and-Conquer",
                        author="Term project team")
doc.build(story, onFirstPage=footer, onLaterPages=footer)
print("wrote", out, "-", doc.page, "pages")
