# Field modelling of strip read-out glass RPCs for TRISHUL

Drift and weighting fields of a 2 mm single-gap glass resistive plate chamber (RPC) with strip read-out,
computed with three solvers in [Garfield++](https://garfieldpp.web.cern.ch/garfieldpp/), and their effect on
the induced signals, cluster size, timing and position resolution.

* **Elmer** – finite elements (Gmsh mesh, `ComponentElmer`)
* **neBEM** – boundary elements (`ComponentNeBem3d`)
* **ParaPlate** – analytic layered model (`ComponentParallelPlate`), plus a correction for the insulating gaps between strips

Six strip layouts with the same 8.8 cm active width are studied (`solvers/cases.csv`):

| Layout | V01 | V04 | V08 | V06 | V02 | V07 |
|---|---|---|---|---|---|---|
| strips × width (cm) | 3 × 2.8 | 5 × 1.6 | 9 × 0.8 | 7 × 1.0 | 3 × 2.6 | 7 × 0.7 |
| gap (cm) | 0.2 | 0.2 | 0.2 | 0.3 | 0.5 | 0.65 |

Mohammad Nizam, Xiamen University Malaysia, <https://astralab.xmu.edu.my/>

---

## Repository layout

```
solvers/                 simulations (Garfield++, Elmer, Gmsh); run from this folder
  run.sh, config.env     entry point and all settings
  cases.csv              the six layouts
  drift_elmer/           Elmer drift field and its mesh-convergence scan
  elmer/                 Elmer weighting fields: production, refined check, mesh ladder
  nebem/                 neBEM: panel ladder, production maps, drift field
  paraplate/             ParaPlate maps
  inputs/                geometry (RPCGeom.hh), grid and materials (RPCGrid.hh), signal program (step3.cc)
  signals/               paired-seed signal simulation
  analysis_v3/           packs the signal events into compact files
  common/, audit/        shared helpers and geometry checks
  gas/                   Magboltz gas table, ion mobility
analysis/
  convergence/           Elmer mesh ladder: observed order, Richardson error
  fields/                field comparisons between solvers, per region
  gapmodel/              2D model of the strip plane and the gap correction for ParaPlate
  signals/               charge, cluster size, timing (NINO), position, bootstrap errors, threshold scan
  common/                plot style
figures/                 draws every figure of the results
```

Field maps and signal events are not stored in git. Either regenerate them with steps 1–6 below, or download the
archived set from Zenodo (dataset DOI: [10.5281/zenodo.25080420](https://doi.org/10.5281/zenodo.25080420)) and start at step 7:

```bash
bash get_data.sh          # analysis inputs, about 0.5 GB to download (1.7 GB unpacked), into data/
bash get_data.sh --all    # also every production field map, needed only to rerun the signals (step 5)
```

---

## Quick start: reproduce the results from the archived data

Needs only Python 3 (no Garfield++, Elmer or Gmsh), about 2 GB of disk and 20 minutes.

```bash
git clone https://github.com/astralab-xmum/rpc_trishul.git && cd rpc_trishul
pip install -r requirements.txt
bash get_data.sh                    # downloads and checks the analysis inputs, unpacks them into data/
```

If Zenodo refuses downloads from the command line, the script lists the files to fetch in a browser; put them in
`downloads/` and run it again.

Then run steps 7 and 8 below. The results (`*.json`) appear next to the analysis scripts and the figures in
`figures/out/`.

---

## Requirements

* **Garfield++** with ROOT, built with neBEM
* **Elmer** (ElmerGrid, ElmerSolver) and **Gmsh** 4.x
* **Python 3** with the packages in `requirements.txt` (`pip install -r requirements.txt`)
* For the full study: 12 threads and 31 GB RAM were used; neBEM is limited by memory (dense matrix, ≈ 33 B × N²)

The study used Elmer 26.2. To record the versions of your installation:

```bash
root-config --version; gmsh --version; ElmerSolver -v | head -3; git -C /path/to/garfieldpp log -1 --format='%h %cd'
```

---

## Running the study step by step

All commands start in the repository root unless a `cd` is shown.

### Step 0 – environment (once per shell)

```bash
export GARFIELD_INSTALL=/path/to/garfieldpp/install        # and source ROOT (root-config on PATH)
export RPC_GAS_FILE=$PWD/solvers/gas/c2h2f4_95-5_ic4h10_4-2_sf6_0-3.gas   # used by step 1; run.sh sets these itself
export RPC_ION_FILE=$PWD/solvers/gas/IonMobility_C8Hn+_iC4H10.txt
# the analysis reads the solver outputs through data/ (see "Data layout" below)
mkdir -p data && ln -sfn ../solvers data/study && ln -sfn ../solvers/drift_elmer data/elmer_conv
cd solvers && ./run.sh setup && cd ..                       # checks tools, builds the samplers
```

### Step 1 – drift field (Elmer) and its mesh convergence

```bash
cd solvers/drift_elmer
for s in step1 step2; do cmake -S $s -B $s/build -DCMAKE_PREFIX_PATH=$GARFIELD_INSTALL && cmake --build $s/build; done
cp step1/build/step1_drift_elmer step2/build/step2_weighting_elmer .
# one element size at a time, the others at their base values (values used in the study)
PARAM=hGas     ./elmer_convergence.sh RPCGrid.hh RPCGeom.hh 0.10 0.07 0.05
PARAM=hGlass   ./elmer_convergence.sh RPCGrid.hh RPCGeom.hh 0.30 0.25 0.15 0.10 0.05
PARAM=hPick    ./elmer_convergence.sh RPCGrid.hh RPCGeom.hh 0.30 0.25 0.20 0.15
PARAM=hCentral ./elmer_convergence.sh RPCGrid.hh RPCGeom.hh 0.15 0.10 0.05
PARAM=pad      ./elmer_convergence.sh RPCGrid.hh RPCGeom.hh 8 16 24
PARAM=hEdge    ./elmer_convergence.sh RPCGrid.hh RPCGeom.hh 0.15 0.10 0.05 0.035 0.025   # strip edges, weighting field only
cd ../..
```

Each value gets its own folder `conv_elmer/<PARAM>_<value>/`; a scan replaces the folders of the values it repeats.
The drift map used for all signals is `solvers/drift_elmer/conv_elmer/hGas_0.05/Elmer_hGas0.05_drift_field_XYZ.dat`.
After each scan the script prints the `convergence_study.py` command that summarises it.

### Step 2 – Elmer weighting fields  *(production mesh 9–24 min per strip; ladder 1–32 min per strip)*

```bash
cd solvers
./run.sh elmer run    V01 V02 V04 V06 V07 V08      # production maps, every independent strip
./run.sh elmer refine V01 V02 V04 V06 V07 V08      # refined mesh, centre strip (check)
ELADDER_OUT=cases/elmer_ladder_timed bash elmer/run_ladder.sh V01 V02 V04 V06 V07 V08   # mesh ladder s = 1.4, 1.0, 0.7, 0.5, with timings
cd ..
```

### Step 3 – neBEM weighting and drift fields  *(longest step: several days; production 42–233 min per strip)*

```bash
cd solvers
bash nebem/run_v2.sh ladder V01 V02 V04 V06 V07 V08   # uniform panel ladder, centre strip (~26 h)
python3 common/ladder_analysis.py                     # -> cases/nebem_v2/ladder_metrics.csv
bash nebem/run_v2.sh prod   V01 V02 V04 V06 V07 V08   # all strips at the production panel size -> cases/nebem2/
bash nebem/run_v2.sh drift                            # drift field, h = 0.50 ... 0.24 cm
cd ..
```

`run_v2.sh` checks the predicted memory before each solve and skips what is already done, so it can be stopped and restarted.

### Step 4 – ParaPlate  *(about a minute per map)*

```bash
cd solvers && ./run.sh paraplate run V01 V02 V04 V06 V07 V08 && cd ..
```

### Step 5 – signal simulation with paired seeds  *(16 200 events, about 20 s and 0.5 GB each)*

Every solver sees the same events: the seed depends only on the event number and the track position, and all
solvers use the Elmer drift field.

```bash
cd solvers
export SIG_OUT=signals_v3 JOBS=10
export DRIFT_MAP_ELMER=$PWD/drift_elmer/conv_elmer/hGas_0.05/Elmer_hGas0.05_drift_field_XYZ.dat
./run.sh signals seedtest                                          # a fixed seed must reproduce Heed + Garfield
for m in elmer nebem2 paraplate; do
  ./run.sh signals $m paired V01 V02 V04 V06 V07 V08                # 7 positions x 100 events
  SIG_POSITIONS=uniform_x ./run.sh signals $m paired V01 V02 V04 V06 V07 V08   # 200 tracks, uniform across the strip
done
```

### Step 6 – pack the events  *(minutes)*

```bash
cd solvers && python3 analysis_v3/aggregate_v3.py && cd ..          # -> solvers/analysis_v3/agg_<method>.npz
```

### Step 7 – analysis  *(≈ 15 min; the 2D gap model takes most of it)*

Run in this order; each script writes its results (`*.json`) next to itself, and later scripts read them.
With the data from `get_data.sh` no environment variables are needed; otherwise set `RPC_DATA` (see "Data layout").

```bash
# convergence and field comparisons
python3 analysis/convergence/elmer_ladder_an.py      # observed order, Richardson error of the Elmer reference
python3 analysis/fields/cmp3.py                      # accuracy of every solver, per region
python3 analysis/fields/cmp4.py                      # the same, gap-centre region resolved for all gaps
# gap model for ParaPlate
python3 analysis/gapmodel/val.py                     # 2D FEM model of the strip plane vs the 3D maps (~8 min)
python3 analysis/gapmodel/gapfit.py                  # potential across the gap -> gap correction (~3 min)
# signals
cd analysis/signals
python3 an_charge.py         # paired charge differences
python3 an_cluster.py        # cluster size
python3 an_mapsig2.py        # field maps predict the charge: prints slope, r and rms per field measure
python3 an_mapsig_both.py    # the same for both field measures (for the figures)
python3 an_pos.py            # position response and resolution
python3 an_eta.py            # eta (charge-sharing) curves
python3 an_time.py           # timing, unshaped current
python3 an_nino.py           # NINO front end: leading edge, time over threshold
python3 an_boot.py           # bootstrap uncertainties, paired over solvers and layouts (~1 min)
python3 an_thr.py            # threshold scan (~1 min)
cd ../..
```

### Step 8 – figures

```bash
python3 figures/figs_main.py            # all blocks, or name some: drift3 conv sigt5 thr
python3 figures/figs_signals.py         # layouts, drift fields, currents, timing, position
python3 figures/figs_nebem_ladder.py    # neBEM panel ladder
python3 figures/figs_elmer_ladder.py    # Elmer mesh ladder and cost
python3 figures/figs_weighting.py       # weighting fields of all layouts
```

The figures are written to `figures/out/`.

---

## Data layout

The analysis finds all inputs under one folder, `$RPC_DATA` (default: `data/` in the repository root):

| Path | Produced by |
|---|---|
| `$RPC_DATA/study/cases/elmer/`, `elmer_ladder_timed/` | step 2 |
| `$RPC_DATA/study/cases/nebem_v2/`, `nebem2/` | step 3 |
| `$RPC_DATA/study/cases/paraplate/` | step 4 |
| `$RPC_DATA/study/analysis_v3/agg_*.npz` | steps 5–6 |
| `$RPC_DATA/elmer_conv/conv_elmer/` | step 1 |

With the links of step 0, `data/study` is `solvers/` and `data/elmer_conv` is `solvers/drift_elmer/`.
`get_data.sh` unpacks the Zenodo archive into `data/` in the same layout (set `RPC_DATA` to unpack elsewhere);
then run steps 7–8.

---

## Citation and licence

Please cite the archived versions of the code and the data (see `CITATION.cff`; GitHub shows a "Cite this repository" button).

* Code: DOI [10.5281/zenodo.25090017](https://doi.org/10.5281/zenodo.25090017)
* Data: DOI [10.5281/zenodo.25080420](https://doi.org/10.5281/zenodo.25080420)

Code: MIT licence. Data: CC BY 4.0.
