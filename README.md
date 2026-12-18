# sarcomere_geometries

Generates 2D meshes of a cell built from sarcomeres, with Z-lines, cytoskeleton, connections, 0–2 nuclei and an optional extracellular matrix (ECM) layer around the cell. The meshes are written as FEniCS (dolfin) HDF5 files with a subdomain marker for each region, together with the sarcomere and nucleus angles, and can be used directly in the [emimechanicalmodel](https://github.com/aashildte/emimechanicalmodel) simulations.

![Example geometries](examples.png)

*Example geometries. (Edit this caption to match the final image.)*

## Requirements

- Python 3 with `numpy`, `matplotlib` and `h5py` (for the statistics script)
- [FEniCS / dolfin](https://fenicsproject.org) (legacy)
- `gmsh` (Python API)
- [`gmshnics`](https://github.com/MiroK/gmshnics)

## Usage

```bash
python generate_geometry.py [options]
```

| Option | Default | Meaning |
|---|---|---|
| `-c`, `--cell-id` | `0` | Cell number; used in the filename only |
| `-n`, `--num-nuclei` | `1` | Number of nuclei: `0`, `1` or `2` |
| `-i`, `--idealized` | off | Idealized, regular geometry. Without it the geometry varies spatially |
| `-e`, `--ecm-width` | `1.0` | Thickness of the ECM layer around the cell. `0` = no ECM |
| `-a`, `--amp` | idealized: 0, otherwise random in 0–0.04 | Amplitude of the smooth sine variation of the sarcomere lengths. It bends the cell and sets the angle dispersion (0.01 gives a mean sarcomere angle of about 6°, 0.04 about 25°). If given, it is added to the filename |
| `-s`, `--seed` | none | Random seed. Without it every run is different. If given, it is added to the filename |

Examples:

```bash
python generate_geometry.py                                   # defaults: cell 0, 1 nucleus, spatially varying, ECM 1.0
python generate_geometry.py --idealized --num-nuclei 2
python generate_geometry.py -c 3 -n 0 -e 2.5                  # no nuclei, thicker ECM
python generate_geometry.py -c 3 -n 1 --seed 42               # reproducible
```

`script.sh` generates idealized and spatially varying cells with 0, 1 and 2 nuclei (six runs in parallel):

```bash
bash script.sh
```

## Geometry

- The cell grows toward positive x. Each row is a chain of sarcomeres separated by Z-lines. Rows are stacked in y, with a gap between them that is filled by cytoskeleton and connections (alternating along the row).
- **Idealized:** 50 sarcomeres per row, 15 rows, no variation (a straight cell, unless `--amp` is given).
- **Spatially varying:** 45–56 sarcomeres per row, 14–22 rows, with random variation in sarcomere length, and a random bend of the cell.
- **Nuclei:** one or two ellipses, placed in the middle row. They are meshed finer than the rest of the cell.
- **ECM:** a layer of the given thickness that follows the outline of the cell on all sides.
- Lengths are in units where a sarcomere is about 2 long.

## Output

Everything is written to `cell_geometries/`. For a cell with 1 nucleus and ECM width 1:

| File | Content |
|---|---|
| `cell_0_with_1_nuclei_ecm_1.h5` | Mesh (`mesh`) and subdomain markers (`subdomains`) |
| `cell_0_with_1_nuclei_ecm_1.pvd` (+ `.vtu`) | Same subdomains, for viewing in ParaView |
| `cell_0_with_1_nuclei_ecm_1_angles.npy` | Angle of each sarcomere (radians), in the order of the sarcomere IDs |
| `cell_0_with_1_nuclei_ecm_1_nuclei_angles.npy` | Dictionary with nucleus `angles`, `radi` and the `seed` used (`None` if none given) |

The filename holds the cell id, number of nuclei and ECM width (the decimal point is written as `p`, so 0.5 gives `ecm_0p5`). With `--ecm-width 0` the `_ecm_…` part is left out, and with `--seed` a `_seed_…` part is added.

### Subdomain IDs

| ID | Region |
|---|---|
| `0` | ECM |
| `1`, `2`, … | Sarcomeres, numbered row by row from the bottom row up, left to right within a row |
| `2000` | Z-lines |
| `3000` | Cytoskeleton |
| `4000` | Connections |
| `5001` | Nucleus 1 |
| `5002` | Nucleus 2 |

Only the sarcomeres and the nuclei have IDs that differ within a cell: each sarcomere has its own ID (1, 2, 3, …), and the two nuclei have 5001 and 5002. The other regions are fixed: all Z-lines have ID 2000, all cytoskeleton 3000, all connections 4000, and the ECM 0.

### Reading a geometry in FEniCS

```python
import dolfin as df

mesh = df.Mesh()
with df.HDF5File(df.MPI.comm_world, "cell_geometries/cell_0_with_1_nuclei_ecm_1.h5", "r") as f:
    f.read(mesh, "mesh", False)
    subdomains = df.MeshFunction("size_t", mesh, mesh.topology().dim())
    f.read(subdomains, "subdomains")
```

### Viewing in ParaView

```bash
paraview cell_geometries/cell_0_with_1_nuclei_ecm_1.pvd
```

Color by the cell data array to see the regions. Keep the `.pvd` and `.vtu` files together.

The default color map is not very useful here, since the IDs run from 0 to 5002. `paraview_region_colors.json` has two color maps with one flat color per region:

| Region | ID | `sarcomere_regions_paper` | `sarcomere_regions` |
|---|---|---|---|
| ECM | 0 | `#CFCFCF` light grey | `#D9D9D9` light grey |
| Sarcomeres | 1, 2, 3, … | `#060642` dark navy | `#3B6FB6` blue |
| Z-lines | 2000 | `#7290BA` steel blue | `#E69F00` orange |
| Cytoskeleton | 3000 | `#B4BAA2` beige-grey | `#009E73` green |
| Connections | 4000 | `#5FAB98` teal | `#CC79A7` pink |
| Nucleus 1 | 5001 | `#96A88A` sage green | `#D55E00` vermillion |
| Nucleus 2 | 5002 | `#96A88A` sage green | `#882255` wine red |

`sarcomere_regions_paper` uses the colors of the figures in the paper (the paper has no ECM, so a neutral light grey was chosen for it). All sarcomeres share one color, whatever their ID.

To use one: in the *Color Map Editor*, click the folder icon (*Choose preset*), then *Import*, and select `paraview_region_colors.json`. Select the preset in the list and click *Apply*. Then:

- Make sure **Discretize** (under *Color Discretization*) is **unchecked**. With it on, ParaView cuts the range into equal buckets and the regions get the wrong colors.
- Set the range with *Rescale to custom range* to **0** and **5002**. Without that, ParaView uses the range of the data (which starts at 1 when there is no ECM) and the color steps end up in the wrong places.

## Statistics

`plot_statistics.py` collects summary statistics (cell and nucleus dimensions, mean sarcomere and nucleus angles) over the generated cells and writes `cell_statistics.pdf`. It reads the older file names (`cell_<i>_with_<n>_nuclei`), so it needs adjusting for the `_ecm_…` names, and the cell length and width it computes from the mesh will include the ECM.
