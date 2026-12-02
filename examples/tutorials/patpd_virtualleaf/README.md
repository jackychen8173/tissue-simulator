# PATPD (VirtualLeaf) model

This folder runs the professor's VirtualLeaf **PATPD** model (PIN + plasmodesmata auxin transport, Holloway et al. 2025) in this simulator, on the rectangular corn-leaf tissue.

The equations come straight from `VirtualLeaf2021-main/src/Models/PATPD/PATPD.cpp` and are implemented as one reaction, `VirtualLeaf::PATPD` ([src/patpd.h](../../../src/patpd.h), [src/patpd.cc](../../../src/patpd.cc)). Parameter names and values match the VirtualLeaf parameter dialog (and `data/leaves/Monocots/size1_v3_PATPD.xml`). The older model in `../semicircle_leaf2` is unchanged.

## Build

Follow Installation in the [main README](../../../README.md): on Ubuntu or WSL, `sudo apt install build-essential git python3 libboost-all-dev`, then `cd src && make`. The scripts here need Python 3.11 or newer; on older systems such as Ubuntu 22.04 also run `sudo apt install python3-tomli`.

## Run and tune

Every setting (model parameters, tissue size, sources, run length) is in **`params.toml`**, with a comment on each. Run from WSL in this folder:

```bash
bash run.sh baseline                         # one run with params.toml as it is
bash run.sh slow_decay aux1decay=0.05        # change settings for this run only
bash run.sh small rows=10 t_end=500          # any setting in params.toml works
bash sweep.sh decay aux1decay=0.5,0.1,0.05   # one run per value, one after another
bash sweep.sh -j decay aux1decay=0.5,0.1,0.05   # the same, all at once
python3 generate_patpd.py --show aux1decay=0.05 # print every setting, write nothing
```

Each run gets its own folder, `results/<name>/`, holding the input files, `params_used.toml` (the exact settings, with any command-line changes listed at the top), `run.log`, and the VTK frames. In ParaView open `cells.pvd` (auxin, PIN in the cell) or `walls.pvd` (PIN on walls, plasmodesmata): each is one item with every time step, so Play runs through the whole run. `run.sh` writes them with `split_pvd.sh`; for an older run folder, `bash split_pvd.sh results/<name>`. `tissue.pvd` (the simulator's own index) puts cells and walls in one item and leaves out the last frame. `run.sh` refuses a name that already exists, so earlier runs are never overwritten. Sweep folders are named `<name>_<setting>-<value>`.

Settings can be named alone (`aux1decay`) or with their section (`auxin.aux1decay`). Values use TOML syntax: `0.05`, `1e-3`, `true`, `zone_z=[0,0,0,0,0]`. A misspelt name or a wrong type stops before anything runs.

### Semicircle leaf

`params_semicircle.toml` puts the same model on the half-disc leaf of `../semicircle_leaf2/results/2026-10-02_pinpd_t300_semicircle_ythresh`: 10 rings × 50 cells, 5 single-cell sources on the arc, sink = ring 0 plus the cells along both straight edges (92 cells), with growth and division on. The tissue is identical to that run's. The VirtualLeaf values run about 10 times slower than the old model, so this file uses t = 3000, sources switching on at t = 0, 500 and 1000 (old: 0, 50, 100), and growth rates a tenth of the old ones.

```bash
bash run.sh semi --params params_semicircle.toml
bash sweep.sh -j semi aux1decay=0.5,0.05 --params params_semicircle.toml
```

`shape = "semicircle"` works in any settings file: `rows` is then the number of rings and `cols` the number of cells around the arc.

`python3 generate_patpd.py` with no folder writes `patpd_leaf.init/.model/.solver` here, for running the simulator by hand.

A run to t = 3000 on the 40×12 tissue takes about 3 to 9 minutes. Time steps are small because the sink removes auxin at rate 100.

## What to look at in ParaView

| ParaView name | Meaning |
|---|---|
| `cell vector length` | auxin A |
| `cell variable 4` | cytoplasmic PIN P |
| `cell vector` (component 2) | precursor Z |
| `wall variable 0` | membrane PIN on each side of a wall (Pij) |
| `wall variable 1` | plasmodesmata opening Dij |

## Equations

For a wall between cells i and j, the net auxin flow from i to j is

```
phi_ij = D·Dij·(Ai − Aj) + T·Pij·Ai/(ka + Ai) − T·Pji·Aj/(ka + Aj)
```

T is divided by c on walls between a boundary cell and an interior cell.

| | Equation |
|---|---|
| Auxin | dA/dt = −Σ phi + aux1prod·Z (boundary cells with Z > f) or aux1prodmeso (interior) − aux1decay·A |
| Precursor | dZ/dt = aux_cons in boundary cells |
| PD | dDij/dt = van3prod·phi² + van3autokat·\|phi\| + van3sat + sam_auxin·(Ai+Aj)/2 − k2van3·Dij, while Dij < k2_ceiling |
| PIN (cell) | dP/dt = pin_prod·A − pin_breakdown·P − Σ dPij/dt |
| PIN (wall) | dPij/dt = k1·P·(r·Aj/(kr+Aj))/(km+P) + [phi_ij > 0]·P/(kap+P)·(e·phi² + d·phi) + k3 − k2·Pij |
| Sink cells | + leaf_tip_source − sam_auxin_breakdown·A, and − pin_breakdown_internal·P |

Walls between two boundary cells of different type don't change (no PD or PIN change), as in VirtualLeaf.

## Parameters

| Name | Value | Meaning |
|---|---|---|
| D | 0.8 | PD diffusion |
| transport | 1 | PIN pump strength T |
| c | 1.2 | T divider on boundary-to-interior walls |
| ka | 1 | pump saturation |
| leaf_tip_source | 0.01 | auxin added in sink cells |
| sam_auxin_breakdown | 100 | auxin removal in sink cells |
| pin_breakdown_internal | 100 | PIN removal in sink cells |
| van3prod | 0.0001 | α, PD opening by flow² |
| van3autokat | 0 | PD opening by flow |
| van3sat | 0.03 | β, constant PD opening |
| sam_auxin | 0 | PD opening by auxin level |
| k2van3 | 0.05 | γ, PD closing |
| k2_ceiling | 100 | VirtualLeaf k[2], PD stop changing above this |
| aux1prod | 30 | auxin production per unit Z |
| aux1prodmeso | 0 | auxin production in interior cells |
| aux1decay | 0.5 | auxin breakdown |
| aux_cons | 0.0001 | Z rise per time unit |
| f | 0 | Z threshold for auxin production |
| pin_prod / pin_breakdown | 0.005 / 0.01 | PIN made / broken down in the cell |
| k1, r, kr, km | 0.004, 100, 100, 1 | PIN placed toward the neighbour with more auxin (UTG) |
| kap, e, d | 1, 0.00005, 0.004 | PIN placed along the flow (WTF) |
| k2 | 0.004 | PIN taken off the wall |
| k3 | 0 | VirtualLeaf k[3], constant PIN placement |
| abs_mode | 0 | 1 = count \|phi\| < 1 as 0 (if VirtualLeaf's `abs` is the whole-number one) |
| sink_type | 2 | cell type used as sink (−1 = no sink) |

## Differences from VirtualLeaf

- **Sources.** Source clusters on the top row start at Z = −0.1, −0.05, 0, −0.05, −0.1 (left to right). They switch on at t = 1000, 500, 0, 500 and 1000. Every other boundary cell starts at Z = −10 and never switches on in a run.
- **Sink.** The VirtualLeaf sink formula is applied once per base-row cell. VirtualLeaf applies it per sink wall. Set `sink_base = false` for no sink, like the Monocots leaf files.
- **Growth.** Off in `params.toml` (`growth = false`), on in `params_semicircle.toml`. VirtualLeaf grows cells by target area, which this simulator doesn't have. Turning growth on uses this repo's mechanical growth, whose rates were tuned for the old model's much faster time scale.
- **Starting values.** Everything starts at 0, as in the VirtualLeaf leaf files.
