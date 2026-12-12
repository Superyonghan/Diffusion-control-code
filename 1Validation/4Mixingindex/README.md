# PRL mixing-index validation

This folder contains the final, self-contained validation package for the
composition field and mixing index against Blanchette (2010), *Physical
Review Letters* **105**, 074501, Fig. 2(b).

## Case definition

- Axisymmetric two-drop coalescence.
- `Oh = 0.02`, `R_sigma = 0.04`, `Sc = 100`.
- Initial bridge radius: `bridge/R = 0.05`.
- Initial concentration-transition width: `C_width/R = 0.05`.
- Domain size: `L0 = 8R`; final dimensionless time: `t = 12`.
- The transported conservative scalar is `comp = f*C1`; plotted composition
  is reconstructed as `C1 = comp/f` in the liquid.

The grid resolutions are:

| Case | R/dx_min | D/dx_min |
|---|---:|---:|
| Level 8 | 32 | 64 |
| Level 9 | 64 | 128 |
| Level 10 | 128 | 256 |
| Level 11 | 256 | 512 |

## Directory contents

- `reference/`: original PRL article and the extracted Fig. 2(b) reference
  panel used in the qualitative comparison.
- `simulation/Level8` ... `simulation/Level11`: final Basilisk C source and
  matching Slurm submission scripts. Generated binaries and Slurm logs are
  intentionally excluded.
- `data/vtk/Level*`: 13 directly readable VTK snapshots (`t = 0...12`) for
  each grid level.
- `data/logs/Level*`: mixing-index and scalar-dissipation histories.
- `code/render_prl_fig2b_composition.py`: ParaView renderer for all four grid
  levels. It mirrors the axisymmetric half-plane, reconstructs physical `C1`,
  uses a fixed `[0,1]` Basilisk `jet` colour scale, and draws the `f=0.5`
  interface.
- `code/plot_mixing_index_grid_convergence.py` and
  `code/publication_style.py`: regenerate the manuscript grid-independence
  plot with the physical legend `R/dx_min = 64, 128, 256`, and export both
  PNG and vector PDF.
- `figures/composition/Level*`: final full-drop composition images. These are
  losslessly PNG-compressed; their pixels and 2400 x 1600 resolution are
  unchanged from the original ParaView output.
- `figures/quantitative/`: final mixing-index convergence figure.
- `presentation/`: final L8--L11 qualitative-validation PowerPoint.

## Reproduce the figures

With ParaView installed, run the following command from this directory to
render all 52 composition snapshots. The script looks for `pvpython` on
`PATH` and also checks `/Applications` on macOS if needed.

```bash
python3 code/render_prl_fig2b_composition.py
```

Regenerate the mixing-index grid-independence plot with:

```bash
python3 code/plot_mixing_index_grid_convergence.py
```

The plotting code uses the physical resolution in the legend rather than the
internal Basilisk level number. The three plotted cases are Level 9--11,
corresponding respectively to `R/dx_min = 64, 128, 256`.

For an HPC rerun, enter the required `simulation/Level*` directory and submit
its `run.sh`. The scripts retain the original cluster environment path.

## Selection notes

- Only the final L8--L11 validation set is retained.
- The two Level 11 VTK directories in the working archive were verified to be
  byte-identical; only one copy is included here.
- Older PPT versions, duplicate VTK, GFS/dump files, compiled executables,
  videos, PPM previews, and Slurm output are deliberately omitted.
