"""Write the .init, .model and .solver files for the VirtualLeaf PATPD run.

Settings come from params.toml (edit it) and can be changed for one run on the
command line:

    python3 generate_patpd.py                         # use params.toml as it is
    python3 generate_patpd.py aux1decay=0.05 van3prod=0.001
    python3 generate_patpd.py --show                  # list every setting
    python3 generate_patpd.py --outdir results/test   # write the files somewhere else

A setting can be named alone (aux1decay) or with its section (auxin.aux1decay).
Values use TOML syntax: 0.05, 1e-3, true, [0, 0, 0, 0, 0].

VirtualLeaf PATPD model on the rectangular corn-leaf tissue (tissue.shape = "rectangle") or
the half-disc leaf of ../semicircle_leaf2 (tissue.shape = "semicircle"; see
params_semicircle.toml).

This folder mirrors the professor's VirtualLeaf plugin
(VirtualLeaf2021-main/src/Models/PATPD/PATPD.cpp) as closely as this simulator allows.
All auxin / PIN / plasmodesmata chemistry is in ONE reaction, VirtualLeaf::PATPD
(src/patpd.h, src/patpd.cc), and every model parameter uses the VirtualLeaf name. The
defaults in params.toml are the values from the VirtualLeaf parameter dialog (same as
data/leaves/Monocots/size1_v3_PATPD.xml).

The older model in ../semicircle_leaf2 is untouched.

Cell variables:
  0 = volume tracker (for Division::ShortestPath2D, only used when growth is on)
  1 = cell type (0 = normal, 1 = source cluster, 2 = sink)
  2 = Z  (VirtualLeaf chemical 2; precursor. Rises at aux_cons in every boundary cell;
          a boundary cell makes auxin at aux1prod*Z once Z > f)
  3 = A  (auxin, VirtualLeaf chemical 0)
  4 = P  (cytoplasmic PIN, VirtualLeaf chemical 1)

Wall variables (index 0 is the built-in rest length):
  1, 2 = Pij, Pji  (membrane PIN on the cell1 face / cell2 face; VirtualLeaf Transporters(1))
  3, 4 = Dij, Dij_mirror (plasmodesmata opening, kept equal; VirtualLeaf Transporters(0))

What is the same as VirtualLeaf:
  - every equation in PATPD.cpp (CelltoCellTransport, WallDynamics, CellDynamics, PINflux)
  - every parameter value (by default)
  - all starting values are 0, as in the VirtualLeaf leaf files (no auxin, PIN or PD at t=0)
  - "boundary cells" = cells touching the outside of the tissue
  - walls between two boundary cells of different type are frozen (no PD or PIN change)

What is different, and why:
  - Sources: VirtualLeaf gives every boundary cell a Z value; zones start at Z = 0
    (active at once) or Z = -10 (inactive). Here the source clusters on the top row get
    zone_z offsets so they switch on one after another (corn-like staggering), and all
    other boundary cells start at z_off = -10 so they never switch on during a run.
  - Sink: VirtualLeaf's sink formula (+leaf_tip_source - sam_auxin_breakdown*A, and
    PIN removed at pin_breakdown_internal) is applied once per base-row cell. VirtualLeaf
    applies it per flagged sink wall. Set sink_base = false for no sink, like the
    Monocots leaf files.
  - Growth: VirtualLeaf grows cells by enlarging their target area, which this simulator
    does not have. growth = false keeps the tissue still so the chemistry can be compared
    directly. growth = true adds this repo's mechanical growth (rates need retuning for
    this much slower time scale).
  - abs(): set abs_mode = 1 to copy what happens if VirtualLeaf's abs(double) is the
    whole-number abs (|phi| < 1 counts as 0). Default 0 = real absolute value.
"""
import argparse
import math
import os
import sys

try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11: tomli is the same parser as a package
    try:
        import tomli as tomllib
    except ModuleNotFoundError:
        sys.exit("generate_patpd.py needs Python 3.11 or newer, or the tomli package:\n"
                 "  sudo apt install python3-tomli   (or: pip install tomli)")

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_PARAMS = os.path.join(HERE, "params.toml")

# VirtualLeaf::PATPD parameter order (must match src/patpd.cc).
PAR_ORDER = [
    "D", "transport", "c", "ka", "leaf_tip_source", "sam_auxin_breakdown", "pin_breakdown_internal",
    "van3prod", "van3autokat", "van3sat", "sam_auxin", "k2van3", "k2_ceiling",
    "aux1prod", "aux1prodmeso", "aux1decay", "aux_cons", "f",
    "pin_prod", "pin_breakdown",
    "k1", "r", "kr", "km", "kap", "e", "d", "k2", "k3",
    "abs_mode", "sink_type",
]
MODEL_SECTIONS = ["transport", "pd", "auxin", "pin", "options"]


# ---------------------------------------------------------------- settings

def load_settings(path):
    with open(path, "rb") as fh:
        return tomllib.load(fh)


def find_key(settings, name):
    """Return (section, key) for 'key' or 'section.key'."""
    if "." in name:
        section, key = name.split(".", 1)
        if section in settings and key in settings[section]:
            return section, key
        raise KeyError(name)
    hits = [(s, name) for s, block in settings.items() if isinstance(block, dict) and name in block]
    if len(hits) == 1:
        return hits[0]
    if len(hits) > 1:
        raise KeyError(f"{name} is in several sections ({', '.join(s for s, _ in hits)}); "
                       f"write it as section.{name}")
    raise KeyError(name)


def parse_value(text):
    try:
        return tomllib.loads(f"v = {text}")["v"]
    except tomllib.TOMLDecodeError:
        if text.isidentifier():
            return text   # a bare word such as shape=semicircle
        raise ValueError(f"can't read value {text!r} (use 0.05, 1e-3, true or [1, 2])")


def coerce(old, new, name):
    """Keep each setting's type: an int typed for a float setting becomes a float."""
    if isinstance(old, bool):
        if not isinstance(new, bool):
            raise ValueError(f"{name} must be true or false")
        return new
    if isinstance(old, float):
        if isinstance(new, bool) or not isinstance(new, (int, float)):
            raise ValueError(f"{name} must be a number")
        return float(new)
    if isinstance(old, int):
        if isinstance(new, float) and new.is_integer():
            return int(new)
        if isinstance(new, bool) or not isinstance(new, int):
            raise ValueError(f"{name} must be a whole number")
        return new
    if isinstance(old, list):
        if not isinstance(new, list):
            raise ValueError(f"{name} must be a list like [0, -0.05, 0]")
        return [float(x) for x in new]
    if isinstance(old, str) and not isinstance(new, str):
        raise ValueError(f'{name} must be text in quotes, e.g. {name}="{old}"')
    return new


def apply_overrides(settings, overrides):
    changed = []
    for item in overrides:
        if "=" not in item:
            raise ValueError(f"{item!r}: write changes as name=value, e.g. aux1decay=0.05")
        name, text = item.split("=", 1)
        name = name.strip()
        try:
            section, key = find_key(settings, name)
        except KeyError as err:
            msg = err.args[0]
            if msg == name:
                msg = f"unknown setting {name!r}; run with --show to list them"
            raise ValueError(msg)
        old = settings[section][key]
        settings[section][key] = coerce(old, parse_value(text.strip()), name)
        changed.append(f"{section}.{key} = {toml_value(settings[section][key])} (was {toml_value(old)})")
    return changed


SHAPES = ("rectangle", "semicircle")


def check(settings):
    t = settings["tissue"]
    t.setdefault("shape", "rectangle")   # settings files from before shapes existed
    if t["shape"] not in SHAPES:
        raise ValueError(f"tissue.shape must be one of {', '.join(SHAPES)} (got {t['shape']!r})")
    if len(t["zone_z"]) != t["n_sources"]:
        raise ValueError(f"tissue.zone_z has {len(t['zone_z'])} values but n_sources = {t['n_sources']}")
    if t["n_sources"] * t["source_width"] > t["cols"]:
        raise ValueError("the source clusters don't fit in the top row / outer ring "
                         "(n_sources * source_width > cols)")
    if t["rows"] < 2 or t["cols"] < 2:
        raise ValueError("the tissue needs at least 2 rows and 2 columns")
    r = settings["run"]
    if r["t_end"] <= 0 or r["n_print"] < 1:
        raise ValueError("run.t_end must be > 0 and run.n_print >= 1")


def toml_value(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, list):
        return "[" + ", ".join(toml_value(x) for x in v) + "]"
    return repr(v)


def dump_settings(settings):
    lines = []
    for section, block in settings.items():
        lines.append(f"[{section}]")
        for key, value in block.items():
            lines.append(f"{key} = {toml_value(value)}")
        lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------- tissue (.init)

def source_ranges(nCols, n_sources, width):
    """Evenly spaced (start_col, end_col) source clusters."""
    gap = (nCols - n_sources * width) / (n_sources + 1)
    ranges = []
    for k in range(n_sources):
        start = round((k + 1) * gap + k * width)
        ranges.append((start, start + width - 1))
    return ranges


def create_rectangle(tissue, outputName, dx=1.0, dy=1.0):
    """rows x cols grid; y=0 is the leaf base (sink row), top row holds the sources."""
    nRows, nCols = tissue["rows"], tissue["cols"]
    x0 = -nCols * dx / 2.0

    def vert_idx(i, j): return j * (nCols + 1) + i
    def cell_idx(r, c): return r * nCols + c

    nVerts = (nRows + 1) * (nCols + 1)
    verts =[(x0 + i * dx, j * dy) for j in range(nRows + 1) for i in range(nCols + 1)]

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

    def is_boundary(r, c):
        return r == 0 or r == nRows - 1 or c == 0 or c == nCols - 1

    cells, sources = cell_values(tissue, nRows, nCols, is_boundary,
                                 is_sink=lambda r, c: r == 0, volume_init=dx * dy * 0.9)
    write_init(outputName, verts, walls, cells)
    print(f"Written {outputName}: {nRows}x{nCols} cells, {len(walls)} walls, {nVerts} vertices")
    print(f"  Source clusters (top row, cols): {sources}, Z at t=0: {tissue['zone_z']}")
    print(f"  Sink: {'base row' if tissue['sink_base'] else 'none'}; growth: {'on' if tissue['growth'] else 'off'}")


def create_semicircle(tissue, outputName, R_max=10.0):
    """Half-disc leaf, the same geometry as ../semicircle_leaf2 (createSemicircle).

    rows = rings from the flat base out to the arc, cols = cells around the arc.
    The sources sit on the outer ring (the arc). The sink is every cell whose centre is
    within half a ring of the flat base: ring 0 plus the cells along both straight
    edges, as in the 2026-10-02 semicircle_ythresh run.
    """
    nRings, nCols = tissue["rows"], tissue["cols"]
    radii = [R_max * (r + 1) / nRings for r in range(nRings)]
    angles = [i * math.pi / nCols for i in range(nCols + 1)]

    # Base vertices on a short flat segment at y = 0, then one arc of vertices per ring.
    verts = [(-(radii[0] * 0.1) + i * (2 * radii[0] * 0.1 / nCols), 0.0) for i in range(nCols + 1)]
    for R in radii:
        verts += [(-R * math.cos(a), R * math.sin(a)) for a in angles]

    def base_vert(i): return i
    def arc_vert(r, i): return (r + 1) * (nCols + 1) + i
    def cell_idx(r, c): return r * nCols + c
    def inner_vert(r, i): return base_vert(i) if r == 0 else arc_vert(r - 1, i)

    walls = []
    for c in range(nCols):
        walls.append((-1, cell_idx(0, c), base_vert(c), base_vert(c + 1)))
    for r in range(nRings - 1):
        for c in range(nCols):
            walls.append((cell_idx(r, c), cell_idx(r + 1, c), arc_vert(r, c), arc_vert(r, c + 1)))
    for c in range(nCols):
        walls.append((-1, cell_idx(nRings - 1, c), arc_vert(nRings - 1, c), arc_vert(nRings - 1, c + 1)))
    for r in range(nRings):
        walls.append((-1, cell_idx(r, 0), inner_vert(r, 0), arc_vert(r, 0)))
    for r in range(nRings):
        for c in range(1, nCols):
            walls.append((cell_idx(r, c - 1), cell_idx(r, c), inner_vert(r, c), arc_vert(r, c)))
    for r in range(nRings):
        walls.append((-1, cell_idx(r, nCols - 1), inner_vert(r, nCols), arc_vert(r, nCols)))

    sink_y = radii[0] / 2.0 + 0.05

    def centre_y(r, c):
        mid_r = radii[r] / 2.0 if r == 0 else (radii[r - 1] + radii[r]) / 2.0
        return mid_r * math.sin((c + 0.5) * math.pi / nCols)

    def is_boundary(r, c):
        return r == 0 or r == nRings - 1 or c == 0 or c == nCols - 1

    cells, sources = cell_values(tissue, nRings, nCols, is_boundary,
                                 is_sink=lambda r, c: centre_y(r, c) <= sink_y, volume_init=0.9)
    write_init(outputName, verts, walls, cells)
    n_sink = sum(1 for cell in cells if cell[0] == 2)
    print(f"Written {outputName}: semicircle, {nRings} rings x {nCols} cells, "
          f"{len(walls)} walls, {len(verts)} vertices")
    print(f"  Source clusters (outer ring, cols): {sources}, Z at t=0: {tissue['zone_z']}")
    print(f"  Sink: {f'{n_sink} cells within {sink_y:.2f} of the flat base' if tissue['sink_base'] else 'none'}; "
          f"growth: {'on' if tissue['growth'] else 'off'}")


def cell_values(tissue, nRows, nCols, is_boundary, is_sink, volume_init):
    """(type, Z) per cell, row by row. The last row (or outer ring) holds the sources."""
    sources = source_ranges(nCols, tissue["n_sources"], tissue["source_width"])
    col_to_cluster = {col: k for k, (s, e) in enumerate(sources) for col in range(s, e + 1)}
    zone_z, z_off = tissue["zone_z"], tissue["z_off"]
    cells = []
    for r in range(nRows):
        for c in range(nCols):
            is_source = (r == nRows - 1) and c in col_to_cluster
            sink = tissue["sink_base"] and is_sink(r, c)
            cell_type = 1 if is_source else (2 if sink else 0)
            if is_source:
                z = zone_z[col_to_cluster[c]]
            elif is_boundary(r, c):
                z = z_off
            else:
                z = 0.0   # interior cells: Z is not used
            cells.append((cell_type, z, volume_init))
    return cells, sources


def write_init(outputName, verts, walls, cells):
    with open(outputName, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"{len(cells)} {len(walls)} {len(verts)}\n")
        for idx, (c1, c2, v1, v2) in enumerate(walls):
            f.write(f" {idx} {c1} {c2} {v1} {v2}\n")
        f.write(" \n")
        f.write(f" {len(verts)} 2\n")
        for (x, y) in verts:
            f.write(f"{x:.6f} {y:.6f}\n")
        # 4 wall variables: Pij Pji Dij Dij_mirror, all 0 at t=0 (as in VirtualLeaf)
        f.write(f"\n{len(walls)} 1 4\n ")
        for (c1, c2, v1, v2) in walls:
            (x1, y1), (x2, y2) = verts[v1], verts[v2]
            rest = math.hypot(x2 - x1, y2 - y1)
            f.write(f"{rest:.6f} 0.0 0.0 0.0 0.0\n")
        f.write(f"\n{len(cells)} 5\n")
        for cell_type, z, volume in cells:
            f.write(f"{volume} {cell_type} {z} 0.0 0.0\n")


# ---------------------------------------------------------------- model and solver

def model_text(settings):
    params = {}
    for section in MODEL_SECTIONS:
        params.update(settings[section])
    params["sink_type"] = 2 if settings["tissue"]["sink_base"] else -1

    patpd_block = "VirtualLeaf::PATPD\n31 2 4 3\n" + \
        "\n".join(str(params[k]) for k in PAR_ORDER) + \
        "\n3\n4\n2\n1\n1\n3\n4\n"
    #   cell indices: A=3, P=4, Z=2, type=1;  wall indices: Pij=1 (Pji=2), Dij=3, mirror=4

    if not settings["tissue"]["growth"]:
        return f"1\n0\n0\n{patpd_block}"

    g = settings["growth"]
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
    return f"6\n1\n0\n{growth_block}{patpd_block}{division_block}"


def solver_text(run):
    return f"RK5Adaptive\n0 {run['t_end']}\n2 {run['n_print']}\n{run['step']} {run['tolerance']}\n"


# ---------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser(description="Write patpd_leaf.init/.model/.solver from params.toml.")
    ap.add_argument("changes", nargs="*", metavar="name=value",
                    help="change a setting for this run only, e.g. aux1decay=0.05")
    ap.add_argument("--params", default=DEFAULT_PARAMS, help="settings file (default: params.toml here)")
    ap.add_argument("--outdir", default=HERE, help="folder to write the files to (default: this folder)")
    ap.add_argument("--show", action="store_true", help="print every setting after changes, then stop")
    args = ap.parse_args(argv)
    if not os.path.exists(args.params) and os.path.exists(os.path.join(HERE, args.params)):
        args.params = os.path.join(HERE, args.params)   # e.g. --params params_semicircle.toml from anywhere

    try:
        settings = load_settings(args.params)
        changed = apply_overrides(settings, args.changes)
        check(settings)
    except (ValueError, OSError, tomllib.TOMLDecodeError) as err:
        sys.exit(f"generate_patpd.py: {err}")

    if args.show:
        print(dump_settings(settings), end="")
        return

    os.makedirs(args.outdir, exist_ok=True)
    for line in changed:
        print(f"  changed {line}")

    create = create_semicircle if settings["tissue"]["shape"] == "semicircle" else create_rectangle
    create(settings["tissue"], os.path.join(args.outdir, "patpd_leaf.init"))
    with open(os.path.join(args.outdir, "patpd_leaf.model"), "w", encoding="utf-8", newline="\n") as f:
        f.write(model_text(settings))
    print("Written patpd_leaf.model")
    with open(os.path.join(args.outdir, "patpd_leaf.solver"), "w", encoding="utf-8", newline="\n") as f:
        f.write(solver_text(settings["run"]))
    print("Written patpd_leaf.solver")
    if os.path.abspath(args.outdir) == HERE:
        return  # params.toml in this folder already records the settings
    with open(os.path.join(args.outdir, "params_used.toml"), "w", encoding="utf-8", newline="\n") as f:
        f.write("# Settings used for this run (params.toml plus command-line changes)\n")
        if changed:
            f.write("# Changed on the command line:\n" + "".join(f"#   {c}\n" for c in changed))
        f.write("\n" + dump_settings(settings))
    print("Written params_used.toml")


if __name__ == "__main__":
    main()
