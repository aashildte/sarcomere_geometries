# sarcomere_geometries

Generates 2D meshes of a cell built from sarcomeres, with Z-lines, cytoskeleton, connections, 0–2 nuclei and an optional ECM layer around the cell. The meshes can be used with the mechanical model in [emimechanicalmodel](https://github.com/aashildte/emimechanicalmodel).

![Example geometries](examples.png)

*Example geometries. Left: idealized cells. Right: spatially varying cells. From top to bottom: 0, 1 and 2 nuclei. All have an ECM layer (grey) around the cell.*

## Usage

```bash
python generate_geometry.py [options]
```

| Option | Default | Meaning |
|---|---|---|
| `-c`, `--cell-id` | `0` | Cell number (used in the filename) |
| `-n`, `--num-nuclei` | `1` | Number of nuclei: `0`, `1` or `2` |
| `-i`, `--idealized` | off | Regular, straight cell. Without it the cell varies spatially |
| `-e`, `--ecm-width` | `1.0` | Thickness of the ECM layer around the cell (a sarcomere is about 2 long). `0` = no ECM |
| `-a`, `--amp` | random in 0–0.04 (idealized: 0) | How much the cell bends (angle dispersion); larger means more bend |
| `-s`, `--seed` | none | Random seed. Without it every run is different |

```bash
python generate_geometry.py -c 3 -n 2 -e 0.5
python generate_geometry.py --idealized -n 0
```

`bash script.sh` generates idealized and spatially varying cells with 0, 1 and 2 nuclei (six runs in parallel).

## Output

Written to `cell_geometries/`, for example `cell_3_with_2_nuclei_ecm_0p5`:

| File | Content |
|---|---|
| `<name>.h5` | Mesh and subdomain markers |
| `<name>.pvd`, `.vtu` | Subdomains, for inspecting the geometry in ParaView (`paraview_region_colors.json` is a color map for them) |
| `<name>_angles.npy` | Angle of each sarcomere, in the order of the sarcomere IDs |
| `<name>_nuclei_angles.npy` | Nucleus angles and radii |

The name holds the cell id, number of nuclei and ECM width (`0p5` = 0.5). `--amp` and `--seed` add `_amp_…` and `_seed_…` when given.

## Subdomain IDs

| ID | Region |
|---|---|
| `0` | ECM |
| `1`, `2`, … | Sarcomeres |
| `2000` | Z-lines |
| `3000` | Cytoskeleton |
| `4000` | Connections |
| `5001`, `5002` | Nuclei |

Only the sarcomeres and the nuclei have IDs that differ within a cell: each sarcomere has its own ID (1, 2, 3, …), and the two nuclei have 5001 and 5002. The other regions are fixed: all Z-lines have ID 2000, all cytoskeleton 3000, all connections 4000, and the ECM 0.
