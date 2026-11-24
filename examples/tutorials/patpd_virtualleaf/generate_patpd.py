import math

# VirtualLeaf PATPD model on the rectangular corn-leaf tissue.
#
# This folder mirrors the professor's VirtualLeaf plugin
# (VirtualLeaf2021-main/src/Models/PATPD/PATPD.cpp) as closely as this simulator allows.
# All auxin / PIN / plasmodesmata chemistry is in ONE reaction, VirtualLeaf::PATPD
# (src/patpd.h, src/patpd.cc), and every parameter below uses the VirtualLeaf name and
# the value from the VirtualLeaf parameter dialog (same as data/leaves/Monocots/size1_v3_PATPD.xml).
#
# The older model in ../semicircle_leaf2 is untouched.
#
# Cell variables:
#   0 = volume tracker (for Division::ShortestPath2D, only used when GROWTH is on)
#   1 = cell type (0 = normal, 1 = source cluster, 2 = sink)
#   2 = Z  (VirtualLeaf chemical 2; precursor. Rises at aux_cons in every boundary cell;
#           a boundary cell makes auxin at aux1prod*Z once Z > f)
#   3 = A  (auxin, VirtualLeaf chemical 0)
#   4 = P  (cytoplasmic PIN, VirtualLeaf chemical 1)
#
# Wall variables (index 0 is the built-in rest length):
#   1, 2 = Pij, Pji  (membrane PIN on the cell1 face / cell2 face; VirtualLeaf Transporters(1))
#   3, 4 = Dij, Dij_mirror (plasmodesmata opening, kept equal; VirtualLeaf Transporters(0))
#
# What is the same as VirtualLeaf:
#   - every equation in PATPD.cpp (CelltoCellTransport, WallDynamics, CellDynamics, PINflux)
#   - every parameter value
#   - all starting values are 0, as in the VirtualLeaf leaf files (no auxin, PIN or PD at t=0)
#   - "boundary cells" = cells touching the outside of the tissue
#   - walls between two boundary cells of different type are frozen (no PD or PIN change)
#
# What is different, and why:
#   - Sources: VirtualLeaf gives every boundary cell a Z value; zones start at Z = 0
#     (active at once) or Z = -10 (inactive). Here the source clusters on the top row get
#     ZONE_Z offsets so they switch on one after another (corn-like staggering), and all
#     other boundary cells start at Z = -10 so they never switch on during a run.
#   - Sink: VirtualLeaf's sink formula (+leaf_tip_source - sam_auxin_breakdown*A, and
#     PIN removed at pin_breakdown_internal) is applied once per base-row cell. VirtualLeaf
#     applies it per flagged sink wall. Set SINK_BASE = False for no sink, like the
#     Monocots leaf files.
#   - Growth: VirtualLeaf grows cells by enlarging their target area, which this simulator
#     does not have. GROWTH = False keeps the tissue still so the chemistry can be compared
#     directly. GROWTH = True adds this repo's mechanical growth (rates need retuning for
#     this much slower time scale).
#   - abs(): set abs_mode = 1 to copy what happens if VirtualLeaf's abs(double) is the
#     whole-number abs (|phi| < 1 counts as 0). Default 0 = real absolute value.

N_SOURCES    = 5     # source clusters along the tip (top row)
SOURCE_WIDTH = 1     # columns per cluster
SINK_BASE    = True  # bottom row is the sink (VirtualLeaf sink formula)
GROWTH       = False # see note above

# Z at t=0 per source cluster (left to right). Z rises at aux_cons = 1e-4 per time unit,
# so -0.05 switches on at t = 500 and -0.1 at t = 1000.
#   Z1 (centre): on at once (VirtualLeaf zone value 0)
#   Z2 (flanking): t = 500
#   Z3 (outer): t = 1000
ZONE_Z = [-0.1, -0.05, 0.0, -0.05, -0.1]
Z_OFF = -10.0        # every other boundary cell (VirtualLeaf's inactive value)

T_END = 3000
N_PRINT = 150

params = {
    # Transport (VirtualLeaf: "Auxin transport and PIN1 dynamics")
    "D":                      0.8,     # PD diffusion, D[0]
    "transport":              1.0,     # PIN pump strength T
    "c":                      1.2,     # T is divided by c on boundary-to-interior walls
    "ka":                     1.0,     # pump saturation
    "leaf_tip_source":        0.01,    # auxin added in sink cells
    "sam_auxin_breakdown":    100.0,   # auxin removal in sink cells
    "pin_breakdown_internal": 100.0,   # PIN removal in sink cells
    # Plasmodesmata
    "van3prod":     1e-4,   # alpha: opening by flux^2
    "van3autokat":  0.0,    # opening by |flux|
    "van3sat":      0.03,   # beta: constant opening
    "sam_auxin":    0.0,    # opening by mean auxin
    "k2van3":       0.05,   # gamma: closing
    "k2_ceiling":   100.0,  # k[2]: PD stop changing once Dij reaches this
    # Auxin
    "aux1prod":     30.0,   # production in boundary cells: aux1prod * Z (when Z > f)
    "aux1prodmeso": 0.0,    # production in interior cells
    "aux1decay":    0.5,    # breakdown everywhere
    "aux_cons":     1e-4,   # Z rise per time unit in boundary cells
    "f":            0.0,    # Z threshold for auxin production
    # PIN
    "pin_prod":      0.005,
    "pin_breakdown": 0.01,
    "k1":  0.004,           # UTG rate
    "r":   100.0,           # UTG receptor max
    "kr":  100.0,           # UTG receptor half-saturation
    "km":  1.0,             # UTG PIN half-saturation
    "kap": 1.0,             # WTF PIN half-saturation
    "e":   5e-5,            # WTF flux^2 term
    "d":   0.004,           # WTF flux term
    "k2":  0.004,           # PIN removal from the wall
    "k3":  0.0,             # k[3]: constant PIN insertion
    # Options (not VirtualLeaf parameters)
    "abs_mode":  0,         # 0 = real |phi|, 1 = whole-number |phi|
    "sink_type": 2 if SINK_BASE else -1,
}

PAR_ORDER = [
    "D", "transport", "c", "ka", "leaf_tip_source", "sam_auxin_breakdown", "pin_breakdown_internal",
    "van3prod", "van3autokat", "van3sat", "sam_auxin", "k2van3", "k2_ceiling",
    "aux1prod", "aux1prodmeso", "aux1decay", "aux_cons", "f",
    "pin_prod", "pin_breakdown",
    "k1", "r", "kr", "km", "kap", "e", "d", "k2", "k3",
    "abs_mode", "sink_type",
]

growth_params = {
    "k_growth_x":    0.001,
    "k_growth_y":    0.004,
    "k_growth_wall": 0.048,
    "K_spring":      0.01,
    "K_adh":         1.0,
    "V_threshold":   1.5,
}


def source_ranges(nCols, n_sources=N_SOURCES, width=SOURCE_WIDTH):
    """Evenly spaced (start_col, end_col) source clusters."""
    gap = (nCols - n_sources * width) / (n_sources + 1)
    ranges = []
    for k in range(n_sources):
        start = round((k + 1) * gap + k * width)
        ranges.append((start, start + width - 1))
    return ranges


def create_rectangle(nRows, nCols, outputName, dx=1.0, dy=1.0):
    """nRows x nCols grid; y=0 is the leaf base (sink row), top row holds the sources."""
    x0 = -nCols * dx / 2.0

    def vert_idx(i, j): return j * (nCols + 1) + i
    def cell_idx(r, c): return r * nCols + c

    nVerts = (nRows + 1) * (nCols + 1)
    nCells = nRows * nCols
    verts = [(x0 + i * dx, j * dy) for j in range(nRows + 1) for i in range(nCols + 1)]

    walls = []
    for c in range(nCols):
        walls.append((-1, cell_idx(0, c), vert_idx(c, 0), vert_idx(c + 1, 0)))
    for r in range(nRows - 1):
        for c in range(nCols):
            walls.append((cell_idx(r, c), cell_idx(r + 1, c), vert_idx(c, r + 1), vert_idx(c + 1, r + 1)))
    for c in range(nCols):
        walls.append((-1, cell_idx(nRows - 1, c), vert_idx(c, nRows), vert_idx(c + 1, nRows)))
    for r in range(nRows):
        walls.append((-1, cell_idx(r, 0), vert_idx(0, r), vert_idx(0, r + 1)))
    for r in range(nRows):
        for c in range(1, nCols):
            walls.append((cell_idx(r, c - 1), cell_idx(r, c), vert_idx(c, r), vert_idx(c, r + 1)))
    for r in range(nRows):
        walls.append((-1, cell_idx(r, nCols - 1), vert_idx(nCols, r), vert_idx(nCols, r + 1)))

    sources = source_ranges(nCols)
    col_to_cluster = {col: k for k, (s, e) in enumerate(sources) for col in range(s, e + 1)}
    volume_init = dx * dy * 0.9

    def is_boundary(r, c):
        return r == 0 or r == nRows - 1 or c == 0 or c == nCols - 1

    with open(outputName, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"{nCells} {len(walls)} {nVerts}\n")
        for idx, (c1, c2, v1, v2) in enumerate(walls):
            f.write(f" {idx} {c1} {c2} {v1} {v2}\n")
        f.write(" \n")
        f.write(f" {nVerts} 2\n")
        for (x, y) in verts:
            f.write(f"{x:.6f} {y:.6f}\n")
        # 4 wall variables: Pij Pji Dij Dij_mirror, all 0 at t=0 (as in VirtualLeaf)
        f.write(f"\n{len(walls)} 1 4\n ")
        for (c1, c2, v1, v2) in walls:
            (x1, y1), (x2, y2) = verts[v1], verts[v2]
            rest = math.hypot(x2 - x1, y2 - y1)
            f.write(f"{rest:.6f} 0.0 0.0 0.0 0.0\n")
        f.write(f"\n{nCells} 5\n")
        for r in range(nRows):
            for c in range(nCols):
                is_source = (r == nRows - 1) and c in col_to_cluster
                is_sink = SINK_BASE and r == 0
                cell_type = 1 if is_source else (2 if is_sink else 0)
                if is_source:
                    z = ZONE_Z[col_to_cluster[c]]
                elif is_boundary(r, c):
                    z = Z_OFF
                else:
                    z = 0.0   # interior cells: Z is not used
                f.write(f"{volume_init} {cell_type} {z} 0.0 0.0\n")

    print(f"Written {outputName}: {nCells} cells, {len(walls)} walls, {nVerts} vertices")
    print(f"  Source clusters (top row, cols): {sources}, Z at t=0: {ZONE_Z}")
    print(f"  Sink: {'base row' if SINK_BASE else 'none'}; growth: {'on' if GROWTH else 'off'}")


create_rectangle(nRows=40, nCols=12, outputName="patpd_leaf.init")

# ---- model file ----
patpd_block = "VirtualLeaf::PATPD\n31 2 4 3\n" + \
    "\n".join(str(params[k]) for k in PAR_ORDER) + \
    "\n3\n4\n2\n1\n1\n3\n4\n"
#   cell indices: A=3, P=4, Z=2, type=1;  wall indices: Pij=1 (Pji=2), Dij=3, mirror=4

g = growth_params
growth_block = f"""GrowthForce::X
2 0
{g['k_growth_x']}
1
GrowthForce::Y
2 0
{g['k_growth_y']}
1
WallGrowth::Stress
4 2 1 1
{g['k_growth_wall']}
0.0
1
1
0
1
VertexFromWallSpring
2 1 1
{g['K_spring']}
{g['K_adh']}
0
CenterCOM 0 0
"""

division_block = f"""Division::ShortestPath2D
5 1 1
{g['V_threshold']}
1.0
0.1
1
1
0
"""

if GROWTH:
    model = f"6\n1\n0\n{growth_block}{patpd_block}{division_block}"
else:
    model = f"1\n0\n0\n{patpd_block}"

with open("patpd_leaf.model", "w", encoding="utf-8", newline="\n") as f:
    f.write(model)
print("Written patpd_leaf.model")

with open("patpd_leaf.solver", "w", encoding="utf-8", newline="\n") as f:
    f.write(f"RK5Adaptive\n0 {T_END}\n2 {N_PRINT}\n0.5 1e-4\n")
print("Written patpd_leaf.solver")
