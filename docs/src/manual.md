# Nbody6Dynamics.jl — User Manual

## 1. Introduction

Nbody6Dynamics.jl drives [Nbody6PPGPU-beijing](https://github.com/nbody6ppgpu/Nbody6PPGPU-beijing) simulations from one `config.toml`: it clones and compiles the engine, optionally generates the initial conditions ([Multi-Cluster Merger Simulations](@ref)), runs and supervises the integration, reads the output into Julia structures, computes the diagnostics and draws the figures and GIF animations.

Every parsed key of the configuration and its default is listed below. The single entry point is:

```julia
cfg = load_config("config.toml")
results = run_pipeline(cfg)
```

The directory of that file is the project directory: every relative path in the configuration (`install.install_dir`, `simulation.input_file`, `simulation.runs_dir`, `postprocess.data_dir`, `merger.config_file`) resolves against it, and the engine tree and the run directories are created there. `load_config` records it as `cfg.config_dir`, which is the default `base_dir` of every entry point; a configuration built in memory takes the working directory. Nothing is written under the package's own tree, so an installation by URL (`Pkg.add(url = ...)`) and a checkout behave alike; the inputs the package ships are reachable either way through `example_input("N1k_quick.inp")`.

---

## 2. Prerequisites

- **Linux** (tested on Fedora and Ubuntu)
- **Julia 1.13+** through [juliaup](https://github.com/JuliaLang/juliaup), the version the package is developed and validated on. Manifests are not under version control: each environment resolves from its `Project.toml` on first activation, and every run stores the manifest it resolved as `environment_manifest.toml`
- **GCC toolchain**: `gcc`, `g++`, `gfortran`, `make`
- **Git** (for cloning the simulation code)

Optional, depending on config: MPI (`mpicc`, `mpif90`, `mpirun`), CUDA toolkit (`nvcc`), HDF5 development headers (`hdf5-devel` / `libhdf5-dev`) with `build.enable_hdf5 = true`.

---

## 3. Installation

```bash
cd Nbody6Dynamics.jl
julia activate.jl                                   # resolves, instantiates and precompiles the package environment
julia -e 'include("activate.jl"); Pkg.test()'
```

`activate.jl` activates and instantiates the package environment silently; `docs/activate.jl` and `bench/activate.jl` do the same for the documentation and benchmark environments, developing the package by a relative path. The scripts under `scripts/`, `docs/` and `bench/` include their environment's activation script, so they run without a project flag. The first `using Nbody6Dynamics` after an install or a source change precompiles the package together with a small workload (configuration parsing, the diagnostics reader, a merger initial-condition generation), so those paths run compiled in every later session.

---

## 4. Configuration Reference

Every key below is parsed by `load_config` (`src/config.jl`). Missing keys fall back to the defaults shown, which are those of the configuration structs. The constraints listed below are enforced when the file is loaded, unless a row says otherwise. A key the schema does not define, a value of the wrong type, a choice outside the enumerated ones or a number outside its bounds makes `load_config` raise an `ArgumentError` naming the offending `section.key` and the actual value, so a misspelt key is refused and does not run at its default. `save_config` writes a frozen snapshot of the full configuration into each run directory, with its paths made absolute.

### `[install]`

| Key           | Type   | Default | Description |
|---------------|--------|---------|-------------|
| `enabled`     | Bool   | `true`  | Enable the install/build phase |
| `source_url`  | String | `"https://github.com/PaulGoG/Nbody6PPGPU-beijing.git"` | Git repository to clone: the package's engine fork; the upstream repository `nbody6ppgpu/Nbody6PPGPU-beijing` also works |
| `ref`         | String | `"v2026.07.32"` | Commit, tag, or branch checked out after cloning (the default is the validated tag of the fork's `main` branch, on upstream v2026.07); `""` keeps the default branch. An existing source directory is left as is |
| `install_dir` | String | `"backend/Nbody6PPGPU-beijing"` | Source directory, relative to the project directory (the configuration file's directory); must be nonempty |
| `reinstall`   | Bool   | `false` | Delete and re-clone if `true` |
| `clean_build` | Bool   | `true`  | Run the engine's `make clean` (objects, libraries and the binary of `build/`) before building when the tree holds objects |

### `[build]`

| Key               | Type     | Default | Description |
|-------------------|----------|---------|-------------|
| `configure_flags` | [String] | `["--enable-mcmodel=large", "--with-par=b1m"]` | Flags passed to `./configure` |
| `enable_mpi`      | Bool     | `false` | Enable MPI parallelism |
| `enable_hdf5`     | Bool     | `false` | Add the HDF5 compiler and linker flags and `-DCONFIG_HDF5` to the engine Makefile, which needs the HDF5 development libraries; this engine version reads no `CONFIG_HDF5` symbol, so the binary writes the same output either way (see [HDF5 build patching](@ref)) |
| `enable_gpu`      | Bool     | `false` | Enable GPU acceleration (requires CUDA) |
| `cuda_path`       | String   | `""`    | CUDA installation path; empty = auto-detect |
| `cuda_arch`       | [String] | `[]`    | CUDA architectures compiled into the GPU kernels, `sm_<major><minor>` (`"sm_90"` H100/H200, `"sm_120"` RTX 50 series); native code for each plus PTX for the highest. Empty = the compute capabilities `nvidia-smi` reports, or the `nvcc` default target when no device is visible (see [GPU builds](@ref "GPU builds and target architectures")) |
| `nvcc_flags`      | [String] | `[]`    | Extra `nvcc` options appended to the GPU build flags, e.g. `["-allow-unsupported-compiler"]` or `["-ccbin", "gcc-14"]` when the host compiler is newer than the toolkit supports; entries must be nonempty. The build probes `nvcc` before `make` and settles the host compiler on its own where it can ([Host-compiler probe](@ref)) |
| `nproc`           | Int      | `0`     | Parallel `make` jobs; 0 = auto-detect; must be ≥ 0 |

### `[simulation]`

| Key             | Type   | Default | Description |
|-----------------|--------|---------|-------------|
| `run_test`      | Bool   | `true`  | Run the simulation phase |
| `input_file`    | String | `"input_files/engine/N1k_quick.inp"` | Path to the `.inp` input file, relative to the project directory (the shipped `config.toml` points at `input_files/engine/N1k_quick.inp`); must be nonempty |
| `runs_dir`      | String | `"runs"` | Base directory for run output, relative to the project directory; must be nonempty |
| `binary_name`   | String | `"nbody6++"` | Expected binary name |
| `mpi_ranks`     | Int    | `1`     | Number of MPI ranks; must be ≥ 1, and > 1 requires `build.enable_mpi = true` |
| `omp_threads`   | Int    | `0`     | OpenMP threads for the backend, exported as `OMP_NUM_THREADS`; must be ≥ 0. `0` leaves the OpenMP runtime default: an inherited `OMP_NUM_THREADS`, else every logical CPU. Oversubscription (`omp_threads × mpi_ranks` above the host's logical CPUs) warns at launch |
| `gpu_list`      | [Int]  | `[]`    | CUDA device indices the engine may use, exported as its `GPU_LIST` variable; empty = every visible device. Entries ≥ 0 and distinct, at most 4 per process (the engine's `MAX_GPU`); nonempty requires `build.enable_gpu = true` |
| `run_id_prefix` | String | `"run"` | Prefix for run directory names; must be nonempty |
| `monitor`       | Bool   | `false` | Live ADJUST ticker on stderr; interactive terminals only |
| `live_diagnostics` | Bool | `false` | With `monitor`: print in-terminal sparklines of the virial ratio and `log10 \|ΔE/E\|` against time every `live_interval` seconds (UnicodePlots; interactive terminals only, never in the log file) |
| `live_interval` | Float | `30.0` | Period of the sparkline panel [s]; must be ≥ 1 |
| `telemetry_interval` | Float | `5.0` | Sampling interval of the process-tree/GPU telemetry [s]; must be ≥ 0. `0` disables the sampler; the exact CPU accounting stays on |
| `startup_timeout` | Float | `0.0` | Start-up watchdog [s]; must be ≥ 0. When set, a run that reports no adjustment beyond t = 0 within this wall-clock time is terminated with an error, and the kill is recorded in `RUN_INFO.toml` (`segments[].watchdog`). `0` disables; large-N runs need a generous value. The known cause of such a hang is fixed in the generator; see [Troubleshooting](@ref "Run never advances past t = 0") for hand-written inputs |
| `stall_timeout` | Float | `0.0` | Stall watchdog [s]; must be ≥ 0. Armed after the first adjustment beyond t = 0: when neither the stdout capture grows nor a new restart dump appears for this wall-clock time, the engine is asked to stop (it writes a dump), it is terminated if it has not stopped the same time later, and the segment is recorded as `stalled` (`segments[].stalled`, `stop_requested = "stall"`); `resume_run` refuses such a run, since it would stall again. A value of several times the expected wall time of one `DTADJ` interval is safe; `0` disables |
| `exit_grace` | Float | `120.0` | Completion monitor [s]; must be ≥ 0. Once the stdout shows the engine's `END RUN` line, a process whose output directory has not changed for this long is terminated and the segment is recorded as `completed` with `terminated_after_completion = true`; a final COMMON dump still being written keeps it alive. `0` disables |
| `wall_budget` | Float | `0.0` | Wall-clock budget of one engine segment [s]; must be ≥ 0, `0` = none. At `wall_budget − stop_margin` the engine is asked to stop through a `STOP` file in its working directory; it writes a restart dump and exits, and the segment is recorded as `stopped`. An engine still running at `wall_budget` is terminated: a stop request first, a kill after the 15 s grace (`stopped` when it stops within the grace, else `killed`) |
| `stop_margin` | Float | `120.0` | Seconds the engine is given to act on a stop request [s]; must be ≥ 0 and smaller than a non-zero `wall_budget`. Also the time a terminated driver (SIGTERM) waits for its engine before it ends it. An engine still running at the budget, or 15 s after a termination, is killed with its process group (`killed`, exit status −9) |
| `checkpoint_keep` | Int | `0` | Periodic restart dumps (`comm.2_<t>`) kept while the engine runs; must be `0` (keep all) or ≥ 2. Older ones are deleted as new ones appear; the dumps written at the end of a run or at a stop request (`comm.1_<t>`) and the dump a restart started from are never deleted |

### `[postprocess]`

| Key                   | Type   | Default | Description |
|-----------------------|--------|---------|-------------|
| `enabled`             | Bool   | `true`  | Enable post-processing |
| `data_dir`            | String | `""`    | External data directory. Empty → use `run_dir/output/` from the simulation, or the most recent run under `runs/`. Set → read from this directory instead (any dir with Nbody6++ output) |
| `snapshot_format`     | String | `"conf3"` | Snapshot source. **Only `"conf3"` is supported** (see note below) |
| `snapshot_pattern`    | String | `"conf.3_*"` | Glob pattern for conf.3 files; must be nonempty |
| `parse_stdout`        | Bool   | `true`  | Parse simulation stdout for ADJUST diagnostics |
| `stdout_file`         | String | `"out1000"` | Name of the stdout capture file; must be nonempty when `parse_stdout = true` |
| `read_lagr`           | Bool   | `true`  | Read Lagrangian radii |
| `lagr_file`           | String | `"lagr.7"` | Lagrangian radii file name; must be nonempty when `read_lagr = true` |
| `read_escapers`       | Bool   | `true`  | Read escaper data |
| `escapers_file`       | String | `"esc.11"` | Escaper file name; must be nonempty when `read_escapers = true` |
| `read_stellar_evo`    | Bool   | `true`  | Read stellar evolution snapshots |
| `stellar_evo_pattern` | String | `"sev.83_*"` | Glob pattern for stellar evolution files (matches what this fork's `hrplot.F` writes: `sev.83_<time>`); must be nonempty when `read_stellar_evo = true` |
| `read_binary_evo`     | Bool   | `true`  | Read the regularised-binary snapshots |
| `binary_evo_pattern`  | String | `"bev.82_*"` | Glob pattern for the binary files (`bev.82_<time>`, written by `hrplot.F` alongside `sev.83`); must be nonempty when `read_binary_evo = true` |
| `pair_sum_max_n`      | Int    | `2000000` | Largest snapshot star count for which the diagnostics built on an exact O(N²) pair sum run: the snapshot integrals (`snapshot_integrals.csv`), the remnant diagnostics (`remnant_diagnostics.csv` and its figures), the per-cluster virial ratio and structure, and the bound-member density and velocity-dispersion profiles. Above it they are skipped with a warning naming the key and the number of pair evaluations; the readers and the energy, Lagrangian-radii, escaper, stellar and snapshot figures are unaffected; the binary figures' hard/soft scale is taken over the bound systems up to the same limit and over every system above it. `0` disables them |
| `snapshot_integrals`  | Bool   | `true`   | Compute the integrals of motion of every snapshot and write `snapshot_integrals.csv` (see [Snapshot integrals and bound sets](@ref)) |
| `bound_max_passes`    | Int    | `100`    | Limit on the unbinding passes of a bound-set selection; must be ≥ 1. The limit holds for each of the two starts. A selection still changing at the limit is reported as `pass_limit` with a warning |
| `bound_min_members`   | Int    | `10`     | Number of systems below which a bound set counts as dissolved and the iteration stops; must be ≥ 2 |
| `events_file`         | String | `"event.35"` | Name of the engine's counters file (one row per output time, written with stellar evolution on); must be nonempty when `mass_budget = true` |
| `energy_events`       | Bool   | `true`   | Localise the energy changes of the adjustment intervals: write `energy_intervals.csv` and `engine_events.csv` (see [Energy-jump localisation](@ref)) |
| `energy_jump_threshold` | Float | `1.0e-4` | Floor on \|DE\| for a flagged interval; must be ≥ 0 |
| `energy_jump_sigma`   | Float  | `5.0`    | An interval is flagged when \|DE\| ≥ max(`energy_jump_threshold`, `energy_jump_sigma` × 1.4826 × MAD of the run's DE); must be ≥ 0 |
| `mass_budget`         | Bool   | `true`   | Write `mass_budget.csv` and `energy_budget.csv`, the mass and the energy of the snapshots against the escapers, the stellar-evolution and the collision losses and the engine's corrections (see [Mass and energy budgets](@ref)) |
| `centre_n_stop`       | Int    | `1000`   | Stop count of the shrinking-sphere centre (`n_stop` of `shrinking_sphere_centre`); must be ≥ 1 |
| `centre_stop_fraction` | Float | `0.01`   | Stop fraction of the set for the shrinking-sphere centre (`stop_fraction`); must lie in (0, 1] |
| `centre_n_floor`      | Int    | `500`    | Floor of the shrinking-sphere stop count (`n_floor`); must be ≥ 1 |
| `centre_shrink`       | Float  | `0.025`  | Fractional reduction of the shrinking sphere per step (`shrink`); must lie in (0, 1) |
| `lagr_n_min`          | Int    | `100`    | Effective particles required inside and outside a radius of `lagrangian_grid` (`n_min`); must be ≥ 1 |
| `profile_nbins`       | Int    | `12`     | Maximum number of kinematic shells and number of logarithmic density shells before merging in `radial_profile` (`nbins`); must be ≥ 2 |
| `profile_n_min_sigma` | Int    | `50`     | Members below which a kinematic shell of `radial_profile` has no velocity dispersions (`n_min_sigma`); must be ≥ 2 |
| `profile_n_min_beta`  | Int    | `300`    | Members below which a kinematic shell has no anisotropy β (`n_min_beta`); must be ≥ `profile_n_min_sigma` |
| `profile_n_min_density` | Int  | `100`    | Least membership of a logarithmic density shell of `radial_profile`, shells merged outward (`n_min_density`); must be ≥ 1 |
| `density_neighbours`  | Int    | `6`      | Neighbour rank k of the Casertano–Hut local density (`local_density`), behind both core radii and the core density; must be ≥ 2 |
| `msr_n_tracer`        | Int    | `50`     | Size of the mass-segregation tracer class, the most massive systems of the first snapshot's bound set, a regularised pair counted at its centre of mass with its total mass (`mass_segregation`); must be ≥ 2 |
| `msr_scan`            | [Int]  | `[10, 20, 50, 100, 200]` | N_MST values of the mass-segregation scan; ≥ 2 each, increasing |
| `msr_n_random`        | Int    | `200`    | Random comparison sets per `N_MST` above `msr_n_small` (`n_random` of `mass_segregation`); must be ≥ 2 |
| `msr_n_random_small`  | Int    | `1000`   | Random comparison sets per `N_MST` up to `msr_n_small` (`n_random_small`); must be ≥ 2 |
| `msr_n_small`         | Int    | `20`     | Largest `N_MST` that draws `msr_n_random_small` sets (`n_small`) |
| `msr_seed`            | Int    | `0`      | Seed of the random comparison sets of the mass segregation and of the rotation nulls (a `MersenneTwister` stream: reproducible within one Julia version; Julia does not promise the same stream across versions) |
| `msr_threshold`       | Float  | `2.0`    | Level of Λ_MSR − σ above which the remnant counts as segregated; the first snapshot above it is the segregation time |
| `rotation_n_min`      | Int    | `1000`   | Least effective membership of a cylindrical shell of `rotation_analysis` (`n_min`); must be ≥ 2 |
| `rotation_nbins_max`  | Int    | `16`     | Maximum number of cylindrical shells of `rotation_analysis` (`nbins_max`); must be ≥ 1 |
| `rotation_n_null`     | Int    | `20`     | Sign-flip null draws of `rotation_analysis` behind the floors of `v_rot`, `λ_R` and `λ_P` (`n_null`); must be ≥ 0, `0` = no floors |
| `shape_n_min_shell`   | Int    | `3000`   | Members below which an ellipsoidal shell of `shape_tensor` is masked (`n_min_shell`); must be ≥ 1 |
| `shape_n_min_enclosed` | Int   | `7000`   | Particles inside the outer ellipsoid below which a shell of `shape_tensor` is masked (`n_min_enclosed`); must be ≥ 1 |
| `pair_k`              | Int    | `10`     | Nearest neighbours of a star searched for pair candidates by `snapshot_pairs` (`k`); must be ≥ 1 |
| `pair_tidal_factor`   | Float  | `1/3`    | Tidal filter of `snapshot_pairs`, `a(1 + e) < pair_tidal_factor × r_third` (`tidal_factor`); must be > 0 |
| `relaxation_gamma`    | [Float] | `[0.02, 0.11]` | The two Coulomb-logarithm factors γ of `relaxation_times`; each > 0; γN > 1 is checked when the relaxation time is evaluated |
| `angular_momentum`    | Bool   | `true`   | Write `angular_momentum.csv`: the angular-momentum budget of the stars, the rotation of the bound set inside its Lagrangian radii and per initial-mass class, and the elapsed relaxation times; for a run in a linearised tide (`kz14 = 1, 2`) on axes that do not rotate and from velocities of the non-rotating frame (a snapshot of such a run holds positions and velocities of the frame that rotates with the Galactic orbit), where `l_removed` and the residual are of the size of the angular-momentum content and no error measure: escapers are removed at twice the tidal radius, with the departed angular momentum split into the channels kick, ejection, evaporation and other (`l_removed_<channel>_x`, `_y`, `_z`, `n_removed_<channel>`) |
| `orientations`        | Bool   | `false`  | Write `escape_directions.csv`, `escape_direction_summary.csv`, `binary_orientations.csv` and `binary_orientation_summary.csv`: the directions of the escapers and the orbit normals of black-hole pairs (of every bound pair when no stellar types are read, `sev.83` and `bev.82`, with a warning for a run with stellar evolution) against the spin axis of the bound set and, under a linearised tide, against the axis of the Galactic orbit. The summaries hold the first two Legendre moments with the errors and the probability of an isotropic sample (from 10⁵ isotropic samples below 30 directions) and the error of the sample itself, the fraction of escapers that moved in the sense of the rotation with its binomial probability, and `λ_R` of the bound set inside its half-mass radius beside its floor: where the two agree the cluster has no measured axis. Escaping pairs are classed by the types of their components (`escbin.31`), apart from the single stars. The inner pairs of merged hierarchies, whose orbit the engine does not integrate, are marked and left out of the pair summary. Under a linearised tide escapers leave in the orbital plane and the frame adds to their sense: isotropy and an even split are not expected there whatever the rotation, so a departure from them shows alignment only beside a model without rotation. Requires `angular_momentum`, `bound_spans`, `parse_stdout`, `read_escapers` and `snapshot_integrals` |
| `orientation_max_angle_error` | Float | `0.1` | Largest single-precision uncertainty of an orbit normal [rad] that enters `binary_orientation_summary.csv`; > 0 |
| `ejection_energy_ratio` | Float | `1.0` | Excess energy of an escaper over the critical energy, in units of the mean specific kinetic energy of the cluster, from which its departure counts as an ejection and below which as evaporation in the channels of `angular_momentum.csv`; > 0. Default 1: in a tidal run of equal masses the excess has a single maximum (median 0.43) and no minimum that would set the boundary; in an isolated run it spreads from 0.01 to above 100 and most escapers come out as ejection; under `KZ(14)` = 3, 4, 5 the critical energy is unknown and every escaper without a kick is `other` |
| `mass_class_edges`    | [Float] | `[0.5, 5.0]` | Edges of the initial-mass classes [M☉]; > 0, strictly increasing |
| `mass_class_n_min`    | Int    | `100`    | Bound members a mass class or a radial subset needs for its rotation measure, and the shell membership of the class profiles; ≥ 2 |
| `equipartition`       | Bool   | `true`   | Write `equipartition.csv`: the Bianchini equipartition mass of the luminous bound stars within the half-mass radius |
| `equipartition_bin_width` | Float | `0.1` | Mass bin of the dispersion–mass relation [M☉]; > 0 |
| `equipartition_n_min` | Int    | `50`     | Stars a mass bin needs to enter the fit; a snapshot needs twice as many selected stars; ≥ 2 |
| `merger_tree`         | Bool   | `true`   | Write `merger_tree.csv` and `progenitor_budget.csv` for runs with initial clusters (`merger_summary.txt`) |
| `merger_min_members`  | Int    | `20`     | Members a progenitor needs in the global bound set, and in its self-bound subset, to be present for the merger epochs; ≥ 2 |
| `merger_contact_lagrangian` | Float | `0.9` | Mass fraction of the self-bound core whose Lagrangian radius is compared with its Roche-lobe radius (contact); 0 < f < 1 |
| `merger_core_delta`   | Float  | `2.0`    | Phase-space offset `δs = Δx/σ_x + Δv/σ_v` of the most-bound cores below which they coalesce (Han et al. 2018); > 0 |
| `merger_core_n`       | Int    | `200`    | Most-bound members per progenitor core; ≥ `merger_min_members` |
| `merger_dissolved_fraction` | Float | `0.1` | Self-bound fraction of the initial mass below which a progenitor counts as dissolved; 0 < f < 1 |
| `merger_coalescing_tcr` | Float | `5.0`  | Length of the `coalescing` regime after a core coalescence, in crossing times of the bound set; ≥ 0 |
| `binary_spans`        | Bool   | `false`  | Write `binary_spans.csv`: the engine-regularised binaries from the KS, few-body and GW lines of the stdout capture. Needs `parse_stdout = true` (a configuration without it is refused) and `KZ(10) ≥ 2` in the engine options, without which the engine writes no `END KSREG` lines (the stage warns and skips) |
| `span_n_periods`      | Float  | `2.0`    | Largest gap between two KS episodes of a pair that joins them into one span, in orbital periods of the earlier episode; > 0 |
| `bound_spans`         | Bool   | `false`  | Write `bound_spans.csv`: the physically bound pairs at the snapshots and their spans |
| `bound_gamma_max`     | Float  | `0.1`    | Largest apocentre perturbation `Σ 2(m_l/m_b)(a(1 + e)/d_l)³` of a bound pair by its nearest bodies; > 0 |
| `bound_n_miss`        | Int    | `1`      | Consecutive snapshots a pair that stays bound may fail the perturbation test within one span; ≥ 0 |
| `binary_population`   | Bool   | `false`  | Write `binary_population.csv`: number, star and mass binary fractions per radial shell, stellar class (from `sev.83`/`bev.82` when read) and census level (KS pairs; bound pairs) at every snapshot |
| `population_frame`    | String | `"lagrangian"` | Radial shells: `"lagrangian"` (0, 0.1, 0.25, 0.5, 0.75, 0.9, 1 of the system mass) or `"rh"` (0, 0.5, 1, 2, 4, ∞ times the half-mass radius of the systems), `"projected_rh"` (the same multiples of the projected half-mass radius) or `"milone"` (the three projected regions of Milone et al. 2012: inside the core radius, core to half-mass radius, one to two half-mass radii; no `population_edges`) |
| `population_projection_axis` | Int | `3` | Line of sight of the projected frames (1, 2 or 3 = z) |
| `population_r_tide_nb` | Float | `0.0` | Tidal filter: systems beyond this radius [NB] are left out of the population, pair-type and distribution series; `0` = off |
| `binary_pair_types`   | Bool   | `false`  | Write `binary_pair_types.csv`: pair-type composition (MS–MS, MS–evolved, MS–WD, WD–WD, NS–any, BH–BH, BH–star, other, untyped), hard/soft split against ⟨m⟩σ² inside r_h and median a, e, q per shell and census level |
| `binary_distributions` | Bool  | `false`  | Write `binary_distributions.csv`: histograms of log a [au], e, q and log |E_b|/⟨m⟩σ² per snapshot and census level |
| `gw_catalogues`       | Bool   | `false`  | Write `compact_binary_catalogue.csv`, `escaped_binary_catalogue.csv` and `gw_merger_catalogue.csv` (section 10 of the GW study schema): one row per Peters-application line, NS/BH BINARY line or `bev.82` record of a compact pair, per `BINARY ESCAPE` of a compact pair, and per merger of two compact bodies (the records of `coal.24` and of `coll.13`, where the engine writes the mergers by gravitational radiation when stellar evolution is on), with the Peters times, reference eccentricities, band residence times, the strains at 1 kpc and the 4-yr LISA SNR at 1 kpc (`snr_lisa_kpc`, Robson et al. 2019 curve). The merger catalogue also gives the escape speed of the cluster at each merger (`v_esc_cluster_kms`, from the potential of the last snapshot at or before it, at the centre of mass of the two bodies in that snapshot and without them and the bodies they absorbed before; not written for a run with the static black hole of `[merger.mbh]`, whose potential a snapshot does not hold) and the time at which the remnant appears in the escaper record (`t_remnant_escape_myr`). When the run has the hand-off records of the engine (`gwhand.47`, engine tags from `v2026.07.29`), `gw_handoff.csv` is written as well: the orbital state of each compact pair at the engine's coalescence test and at the first check above each decade of f₂₂ from 10⁻⁴ to 10 Hz, with the elements, the orientation of the orbital plane and the state of the centre of mass. Needs `parse_stdout = true` |
| `gw_band_hz`          | [Float] | `[1e-4, 1e-1]` | Gravitational-wave band of the residence times [Hz]; two increasing positive values |
| `collision_catalogue` | Bool   | `true`   | Write `collision_catalogue.csv`: every collision (`coll.13`) and coalescence (`coal.24`) with the progenitor cluster of each star (from `merger_summary.txt`), the primordial-pair, mixed-origin, kick-before and generation flags; written when either file exists and the stdout capture gives the time unit |
| `tde`                 | Bool   | `true`   | Write `tde_events.csv`: the full and partial disruptions and plunges at the static black hole of a `[merger.mbh]` run, read from the `TDE` lines of the engine stdout (`read_tde_events`) |
| `binary_survival`     | Bool   | `false`  | Write `binary_survival.csv` (Kaplan–Meier survival of the regularised binaries on the age axis, Greenwood variance, 95 % log–log interval, numbers at risk) and `binary_incidence.csv` (Aalen–Johansen cumulative incidence of each end class, the open ends censored); needs `binary_spans` |
| `imbh`                | Bool   | `true`   | IMBH diagnostics for every IMBH that `output/merger_ic.toml` records (`imbh.names`, up to 16 under the flag route), each product with an `imbh_name` first column: `imbh_trajectory.csv` (offset from the density centre of the reference stars and from the centre of mass of the frame stars, velocity of the IMBH and of the body, core and half-mass radii of the reference stars, KS partner, and what the reference was: `reference`, `bound_status`, `n_reference`, `n_frame`). The reference stars are the massive stars of the snapshot's bound set that are not IMBHs; in a run of several clusters, before their coalescence, those of them that belong to the IMBH's host cluster (`reference = host`, then `remnant`; `cluster` in a run of one; `system` before the coalescence when `merger_ic.toml` names no host, with a warning). Centre of mass and reference velocity are taken over the frame stars, the reference stars within ten half-mass radii of their density centre that are not the KS partner of an IMBH. The body is the IMBH with its KS partner at their centre of mass: the IMBH's own velocity (`vx_kms`, …) carries its reflex motion about a hard partner, the body's (`vx_body_kms`, …) does not, and the body's is the one to set against a Brownian prediction. Against the centre of mass of frame stars and body together the body's velocity is smaller by the factor `1 + M_body/M_frame`. A snapshot without a usable reference (a dissolved bound set, fewer than `bound_min_members` reference stars, or no bound set above `pair_sum_max_n`) keeps its row with empty cells; unbound bodies are never a reference. In a merged hierarchy the IMBH has no KS partner (`in_hierarchy`: a slot of the pair listing with a negative name, or any other member of such a hierarchy, which a snapshot lists among the singles or as a pair of its own); a snapshot does not mark the members of an active chain, so that the body's velocity is the IMBH's own in such rows, and an IMBH whose entry is a massless ghost (absorbed in a merger, a chain member whose data a file of an engine before `v2026.07.30` does not hold, or a member of a merged hierarchy of four or more bodies that an engine before `v2026.07.32` writes without its data) has no row for that snapshot. In the slot of a hierarchy of a hierarchy in a file of such an engine the first star stands for its whole inner system: an IMBH there has its row at that system's centre of mass with that system's mass; the name on the slot's second star carries the data of another member, and an IMBH under that name has no row. `imbh_wandering.csv` (⟨x²⟩, ⟨r²⟩ and kurtosis of the offsets, ⟨v²⟩ of the IMBH and of the body, the latter over the `n_body` rows of an IMBH that is not in a merged hierarchy), `imbh_companions.csv` (most bound two-body companion per snapshot with a, e, ε, Peters time and its perturbation γ by the other nearest stars, accepted only for γ < `bound_gamma_max`, and its stellar type `companion_kstar` from the last `sev.83`/`bev.82` epoch at or before the snapshot that holds the companion, with the time `companion_kstar_lag_myr` by which that epoch lies behind the snapshot; `-99` when unknown) and `imbh_events.csv` (tidal disruptions, collisions, coalescences, GW mergers and recoils, escape); `imbh_summary.csv` holds one row per IMBH (first column `imbh_name` as well), with the companion summary (bound fraction, exchanges, longest companion; fraction, first time, smallest a and smallest Peters time of black-hole companions; the fraction of companions of known type, the black-hole fraction among those and the largest lag of a type); `imbh_departure.csv` (one row per IMBH and snapshot: `inside` within `imbh_beyond_factor` half-mass radii, where no verdict is given, and beyond that radius `departed`, `bound` or `undetermined` with its reason, the group of bodies bound to the IMBH, the two bounds of the cluster's well as escape speeds, the speeds with their margins and the energies of the two tests) and `imbh_departure_summary.csv` (one row per IMBH: the verdict of the series, see "Departure of an IMBH from its cluster"); with two or more IMBHs also `imbh_pairs.csv` (separation, ε, a, e, Kepler period, Peters time and KS state of every IMBH pair per snapshot, with the influence radius enclosing twice the pair's mass in stars and the dispersion and density of the stars at that radius) and `imbh_pair_hardening.csv` (hardening rate d(1/a)/dt with its standard error, de/d ln(1/a) and the dimensionless rate H = s σ/(G ρ) at the influence radius, for every pair with three or more bound snapshots); the stellar estimators of `remnant_diagnostics.csv` leave the IMBHs out; the wandering and companion figures are drawn per IMBH (suffixed by its name when there are several); inert otherwise |
| `imbh_beyond_factor`  | Float  | `10.0`   | Number of half-mass radii of the cluster beyond which an IMBH is judged by the departure test; finite, ≥ 5 |
| `gw_t_now_myr`        | Float  | `0.0`    | Observation epoch [Myr] at which the escaped pairs' present state (f, e, time to merger) is evaluated; `0` = none |
| `ldc_export`          | Bool   | `false`  | Write `ldc_galactic_binaries.csv`: the last record of every compact pair with e ≤ `ldc_e_max` as a row of the LDC galactic-binary table (Sangria, LDC manual Tab. 3: sky position, amplitude, f₂₂, circular ḟ, orientation angles, observation span and cadence); the LDC waveform is circular, so eccentric pairs are left out. Needs `gw_catalogues` |
| `ldc_distance_kpc`    | Float  | `8.0`    | Distance assumed for every exported source [kpc]; > 0 |
| `ldc_e_max`           | Float  | `0.01`   | Largest eccentricity of an exported pair; 0 < e_max < 1 |
| `ldc_seed`            | Int    | `1`      | Seed of the isotropic sky positions and orientation angles of the export |
| `gw_observer`         | Bool   | `false`  | Write `gw_observer_catalogue.csv`, the observer-dependent columns of the last record of every compact pair: luminosity distance and Planck 2018 redshift, drawn ecliptic position, inclination, polarisation and phase, observed f₂₂ and the LISA SNR at that inclination (Robson et al. 2019 curve with confusion noise). Needs `gw_catalogues` |
| `gw_observer_distance_kpc` | Float | `8.0` | Luminosity distance of every pair [kpc]; > 0 |
| `gw_observer_t_obs_yr` | Float | `4.0`   | LISA observation time [yr]; one of 0.5, 1, 2, 4 (the confusion-noise fits) |
| `gw_observer_seed`    | Int    | `1`      | Seed of the drawn sky positions and orientation angles |
| `gw_retention`        | Bool   | `false`  | Write `bh_merger_retention.csv`: for every merger of two black holes in the merger catalogue, the probability that the remnant stays in the cluster at the escape speed `v_esc_cluster_kms` of that merger, by Monte Carlo over spin directions and merger phase with the fits of the engine's recoil routine. One row per natal spin model (`zero`, `fuller`, `mesa`, `geneva`) and orientation (isotropic, aligned) for a first-generation merger, and one row with the spins the engine stored; a merger of a later generation in a run without recoil is flagged `upper_limit`. Needs `gw_catalogues = true` |
| `gw_retention_draws`  | Int    | `20000`  | Draws of spin directions and merger phase per row; ≥ 1 |
| `gw_retention_seed`   | Int    | `1`      | Seed of these draws; ≥ 0 |
| `gw_retention_metallicity` | Float | `0.001` | Metallicity Z of the natal spin models; ≥ 0 (set it to `merger.stellar.zmet` of the run the table describes) |
| `population_q_min`    | Float  | `0.5`    | Mass-ratio limit of the q-restricted fraction; 0 < q_min < 1 |
| `population_m1_min`, `population_m1_max` | Float | `0.47`, `0.76` | Primary-mass window of the q-restricted fraction [M☉], by default that of Milone et al. (2012, doi:10.1051/0004-6361/201016384); 0 ≤ `m1_min < m1_max` |
| `population_edges`    | [Float] | `[]`    | Shell edges replacing the frame's default: mass fractions from 0 to 1 (`"lagrangian"`) or multiples of `r_h` from 0 (`"rh"` and `"projected_rh"`, `inf` allowed); at least two, strictly increasing; empty for `"milone"` |
| `validity`            | Bool   | `true`   | Write `validity.toml` and `validity_snapshots.csv`, the validity record of the run (section 9) |
| `validity_interval_de` | Float | `1.0e-4` | Per-interval relative energy change above which an adjustment interval is flagged; > 0 |
| `validity_cumulative_de` | Float | `1.0e-3` | `\|DETOT\| / max(ZKIN, \|E\|)` at the start above which the run is flagged; > 0 |
| `validity_mass_tolerance` | Float | `1.0e-6` | Relative mass-budget residual above which an interval is flagged; > 0 |
| `validity_settle_tcr` | Float  | `5.0`    | Length of the violent-relaxation window after the start, in crossing times; ≥ 0 |
| `validity_pericentre_tcr` | Float | `2.0` | Half-width of the window around a pericentre, in crossing times of the denser progenitor; ≥ 0 |
| `validity_window_tcr` | Float  | `5.0`    | Window of the stationarity tests, in crossing times; > 0 |
| `validity_virial_tolerance` | Float | `0.05` | `\|2T/\|W\| − 1\|` of a virialised bound set; > 0 |
| `validity_rate_tolerance` | Float | `0.05` | Largest change per window of a stationary series (`ln r_10`, λ_R); > 0 |
| `validity_bias_tolerance` | Float | `0.05` | Largest relative calibrated bias of an estimator that is not masked; > 0 |

!!! note "HDF5 snapshots are not read"
    `snapshot_format = "hdf5"` is refused. `KZ(46)` H5Part files are detected
    and reported by `scan_output`, not read.

### `[visualization]`

| Key          | Type    | Default | Description |
|--------------|---------|---------|-------------|
| `enabled`    | Bool    | `true`  | Enable plot generation |
| `format`     | String  | `"pdf"` | Static plot format; one of `"pdf"`, `"svg"`, `"png"` (animations are always GIF) |
| `dpi`        | Int     | `300`   | Least resolution of raster output at the printed width; must be ≥ 72 (raster exports are never coarser than 4 pixels per layout unit) |
| `export_width` | Float | `6.5`   | Printed width of an export in inches; must be > 0. Figures are composed on canvases fixed by their type (a single panel is 900 × 600 layout units) and exported so that the canvas width becomes this width, text and line weights scaling with it; the export enters a document at native size |
| `column`     | String  | `""`    | Journal target, one of `""`, `"single"` (3.4 in), `"double"` (7.05 in): exports at that column width instead of `export_width` |
| `units`      | String  | `"physical"` | Axis units; one of `"physical"`, `"nbody"` |
| `output_dir` | String  | `"plots"` | Plot directory, relative to each run directory |

### `[visualization.style]`

Presentation knobs collected in the `PlotStyle` struct (`cfg.visualization.style`). These are stylistic only; data-validity cutoffs (e.g. BSE placeholder filtering in HR diagrams) remain named constants in the plot code.

| Key                   | Type  | Default   | Description |
|-----------------------|-------|-----------|-------------|
| `marker_budget`       | Float | `27000.0` | Scatter marker size is `clamp(marker_budget/N, marker_min, marker_max)`; must be > 0 |
| `marker_min`          | Float | `6.0`     | Lower clamp bound for the scatter marker size [layout units]; must satisfy `0 < marker_min ≤ marker_max` |
| `marker_max`          | Float | `30.0`    | Upper clamp bound for the scatter marker size [layout units]; must be ≥ `marker_min` |
| `q_log_threshold`     | Float | `10.0`    | Switch virial-ratio axes to log scale when `max(Q)` exceeds this; must be > 0 |
| `q_floor`             | Float | `1e-3`    | Clamp floor for the virial ratio on *log-scale* axes only; must satisfy `0 < q_floor < 1` |
| `zoom_frac`           | Float | `0.15`    | Extent-ratio threshold for adaptive per-panel zoom in snapshot evolution plots and cluster animations; must satisfy `0 < zoom_frac ≤ 1` |
| `anim_fps`            | Int   | `0`       | Animation frame rate; `0` selects automatically from frame count; must be ≥ 0 |
| `anim_target_seconds` | Float | `12.0`    | Target GIF duration used by the automatic FPS selection; must be > 0 |
| `anim_px_per_unit`    | Float | `1.4`     | Pixels per layout unit of animation frames (a single-panel canvas is 900 × 600 units); must be > 0 |
| `snapshot_render`     | String | `"auto"` | Particle projections (snapshot figures, their evolution montage and the cluster animation) as a mass-coloured scatter or as the projected surface mass density; one of `"auto"`, `"scatter"`, `"density"`; `"auto"` renders density from `density_min_n` particles on |
| `density_min_n`       | Int   | `20000`   | Particle count from which `"auto"` renders surface density; must be ≥ 1 |
| `density_bins`        | Int   | `400`     | Grid cells per axis of a surface-density panel; must satisfy `16 ≤ density_bins ≤ 4096` |
| `density_decades`     | Float | `4.0`     | Colour range of a surface-density map below its maximum [dex]; must be > 0 |
| `density_mass_frac`   | Float | `0.99`    | Mass fraction whose projected extent sets the limits of a surface-density panel, so that escapers do not set the scale; must satisfy `0 < density_mass_frac ≤ 1` |

### `[merger]`

| Key           | Type   | Default | Description |
|---------------|--------|---------|-------------|
| `enabled`     | Bool   | `false` | Generate merger ICs before the simulation phase |
| `config_file` | String | `""`    | Path to the merger cluster TOML (e.g. `"input_files/mergers/merger_demo_small.toml"`); relative paths resolve against the project directory; must be nonempty when `enabled = true` |

The merger TOML schema itself (clusters, profiles, IMFs, orbit, output, seed) is documented in the Input File Reference (see [Merger TOML schema](@ref)).

### `[cluster]`

The batch-scheduler layer: one queue job per engine segment, chained until the run reaches its end time ([Batch jobs under Slurm](@ref)). The keys are type-checked on load; their values are used and validated only when `enabled = true`.

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | Bool | `false` | Submit runs as scheduler jobs (`submit_run`, `scripts/run_cluster.jl`) instead of running them in the calling process. Requires `simulation.wall_budget > 0` |
| `scheduler` | String | `"slurm"` | The scheduler; `"slurm"` is the only value |
| `partition`, `account`, `qos` | String | `""` | The corresponding `sbatch` options; empty = not passed |
| `job_name` | String | `""` | `--job-name`; empty = the run id |
| `time_limit` | String | `"36:00:00"` | `--time`, in Slurm's time format (`minutes`, `mm:ss`, `hh:mm:ss`, `d-hh`, `d-hh:mm`, `d-hh:mm:ss`). One segment must fit: `wall_budget + stop_margin + overhead ≤ time_limit` |
| `partition_limit` | String | `""` | The partition's maximum time limit, same format; when nonempty, `time_limit` must not exceed it |
| `nodes`, `ntasks`, `cpus_per_task` | Int | `1`, `1`, `8` | The corresponding `sbatch` options; each ≥ 1 |
| `mem` | String | `""` | `--mem`, a size with an optional K, M, G or T suffix (`"64G"`); empty = the scheduler's default |
| `gres` | String | `""` | `--gres`, e.g. `"gpu:1"`; empty = none |
| `exclusive` | Bool | `false` | Pass `--exclusive` |
| `sbatch_options` | [String] | `[]` | Further `#SBATCH` options, verbatim without the `#SBATCH` prefix (`["--hint=nomultithread"]`); entries nonempty, no leading `#` |
| `prologue` | [String] | `[]` | Shell lines run in the job before Julia starts (module loads, depot paths) |
| `julia` | String | `""` | The Julia executable the job runs; empty = the one that submits |
| `julia_threads` | Int | `0` | `JULIA_NUM_THREADS` of the job; `0` = `cpus_per_task` |
| `chain` | String | `"resubmit"` | `"resubmit"`: each job submits its successor while the run is short of its end time. `"dependency"`: `max_segments` jobs submitted at once, each `--dependency=afterok` on the one before |
| `max_segments` | Int | `0` | Segments the chain may run; `0` = until the run completes (`resubmit` only); `dependency` requires ≥ 1 |
| `overhead` | Float | `1800.0` | Wall-clock seconds of the job outside the engine's wall budget (Julia start-up, initial-condition generation, post-processing); ≥ 0 |
| `sbatch` | String | `"sbatch"` | The submission executable; nonempty |

### `[cost]`

The cost model ([Cost estimate at launch](@ref)): at every engine launch the wall time, the number of segments and the disk are estimated from a table of seconds per N-body time unit against particle number, logged, written into the segment record and compared with a budget.

| Key | Type | Default | Description |
|-----|------|---------|-------------|
| `enabled` | Bool | `true` | Estimate at every launch |
| `table` | [[Float]] | `[]` | Rows `[N, s_per_nb]` replacing the built-in table (one H200 NVL device, 8 host threads, GPU build, single cluster; `cost_rate`); at least two rows, strictly increasing `N`, positive entries. Empty = the built-in table |
| `merger_factor` | Float | `2.0` | Factor applied to the rate of a configuration of more than one cluster, whose time unit is set by the whole configuration; > 0. A single cluster generated through the merger stage is not charged it |
| `budget_hours` | Float | `0.0` | Wall-time budget of one run [h]; ≥ 0, `0` = no check |
| `on_exceed` | String | `"warn"` | `"warn"` or `"refuse"` when the estimate exceeds the budget; a refusal is an `ArgumentError` before anything is launched |

---

## 5. Pipeline Modes

`run_pipeline` executes up to five phases, each controlled by config flags:

| Phase              | Controlled by           | Notes |
|:-------------------|:------------------------|:------|
| 1. Install/Build   | `install.enabled`       | Clone + compile Nbody6++ |
| 1.5 Merger ICs     | `merger.enabled`        | Generate `dat.10` + `merger.inp` into a new `runs/merger_<prefix>_.../output/` directory |
| 2. Simulation      | `simulation.run_test`   | Run the N-body integration (with merger ICs when phase 1.5 ran) |
| 3. Post-process    | `postprocess.enabled`   | Readers, diagnostics, derived tables and the validity record |
| 4. Plots           | `visualization.enabled` | Static plots + GIF animations |

Common configurations:

1. **Full pipeline:** `install.enabled=true`, `simulation.run_test=true`
2. **Simulate only:** `install.enabled=false`, `simulation.run_test=true`
3. **Postprocess only:** `simulation.run_test=false`, `postprocess.data_dir="/path/to/output"`
4. **Re-plot latest run:** `simulation.run_test=false`, `postprocess.data_dir=""`; the most recent run under `runs/` (plain or merger) is post-processed
5. **Merger ICs:** `merger.enabled=true`, `merger.config_file="input_files/..."` (with `run_test=false` to only generate)
6. **Merger + simulate:** `merger.enabled=true`, `simulation.run_test=true`; the binary runs inside the merger output directory so `dat.10` is found in its working directory

A simulation phase that ends on a stop request (`simulation.wall_budget`, or a signal to the driver) ends the pipeline there: phases 3 and 4 belong to the completed run, and post-processing a large run once per segment would cost more than the segment's margin. `resume_pipeline(run_dir)`, or `julia scripts/run_resume.jl <run_dir>` from a shell, starts the next segment from the configuration frozen in the run directory and, once the run has reached its end time, performs the remaining phases and stamps the pipeline as complete. It can be called any number of times: a job per queue segment needs no knowledge of how many segments the run will take, and a call on a finished run does nothing.

For output produced entirely outside this project there is also the config-free path:

```julia
results = postprocess_external("/scratch/sim42/output")   # scan + read + plot
```

---

## 6. Build Phase Details

The corrections the build makes to the engine source, its treatment of the HDF5 flag and the probe that settles the CUDA host compiler are described in the [Implementation notes](@ref).

### CUDA auto-detection

When `enable_gpu = true` and `cuda_path` is empty, the build searches in order:

1. Environment variables: `CUDA_HOME`, `CUDA_PATH`, `CUDA_ROOT`
2. Standard paths: `/usr/local/cuda`, `/usr/local/cuda-12`, `/usr/local/cuda-11.8`, …
3. `nvcc` location on `PATH`

### GPU builds and target architectures

The engine's `./configure` finds `nvcc` but emits no architecture flag, so on its own `nvcc` compiles the kernels for its default target and the driver JIT-compiles the embedded PTX at the first launch on any newer device. The build phase therefore resolves the targets itself and passes them to `make` as a `CUFLAGS` override (the configure-generated value plus one `-gencode` entry per architecture and PTX for the highest):

| Device | Compute capability | `cuda_arch` entry | Toolkit |
|--------|--------------------|-------------------|---------|
| RTX 5070 Ti, RTX 5090 (consumer Blackwell) | 12.0 | `"sm_120"` | CUDA ≥ 12.8 |
| H100, H200 (Hopper) | 9.0 | `"sm_90"` | CUDA ≥ 11.8 |
| A100 (Ampere) | 8.0 | `"sm_80"` | CUDA ≥ 11.0 |

With `cuda_arch` empty the build queries `nvidia-smi --query-gpu=compute_cap` and compiles for every distinct capability it reports; a build host without a visible device keeps the `nvcc` default (a warning says so), which still runs by JIT. A binary meant for several machines lists all of their architectures. `nvidia-smi` reports the capability of the devices and `nvcc --list-gpu-arch` the architectures the toolkit compiles for. The install phase reads both and stops before `make`, naming the release and the missing architecture, when the toolkit cannot compile for a target.

Other facts of the GPU build:

- The binary is named after the configure options: `nbody6++.avx.gpu` (and `nbody6++.avx.mpi.gpu` with MPI). CPU and GPU binaries may coexist in `build/`; the launcher picks the variant whose suffix tags match `enable_gpu`/`enable_mpi`. Switching one source tree between CPU and GPU builds requires `clean_build = true`, because the Fortran objects are compiled with `-D GPU` in one case only and `make` does not track the flag change.
- `BUILD_INFO.toml` is written next to the binary (date, host, backend commit, configure arguments, switches, CUDA path, compiled architectures, `nvcc` release). Every run copies it into its output directory and merges it into `RUN_INFO.toml` as the `[build]` table.
- One engine process drives at most four devices (`MAX_GPU` in the kernel source): with `gpu_list` empty it takes every visible device, otherwise those listed, and splits the regular-force j-range evenly across them by one OpenMP thread per device. The kernels compute in single precision on every architecture.
- The GPU library reports the devices it initialised on stderr; the run summary records them as `run.gpu_devices`, and the kernel throughput profile carries the label `GPU Reg.F` in `telemetry.force_kernel_gflops.kernel`, so a run that silently fell back to the CPU path is visible.
- The upstream advice to use the GPU build only above a few 10⁴ bodies does not hold on the hosts measured (Validated hardware, below): any crossover lies below N ≈ 2×10⁴. `bench/gpu_scaling.jl` measures it on a new host.

### Validated hardware

The GPU path has been validated end to end on five hosts spanning four NVIDIA generations and two toolchain eras:

| GPU | Compute capability | CUDA | Host CPU | OS, glibc, GCC |
|---|---|---|---|---|
| RTX 5090, 32 GiB | 12.0 | 13.1 | Ryzen 9 9950X | Fedora 44, 2.43, 16.2.1 |
| RTX 5070 Ti, 16 GiB | 12.0 | 13.1 | i9-13900KS | Fedora 44, 2.43, 16.2.1 |
| RTX 2080 Super Max-Q, 8 GiB | 7.5 | 13.1 | i7-10750H | Fedora 44, 2.43, 16.2.1 |
| Tesla T4, 15 GiB | 7.5 | 11.8 | EPYC 7551P | Ubuntu 20.04, 2.31, 9.4 |
| H200 NVL, 2 × 141 GiB (Slurm node) | 9.0 | 13.3 | EPYC 9755 | RHEL 9 family, 2.34, 11.5 |

No host needed a package change. The `nvcc` host-compiler probe selected the plain toolchain on the Ubuntu 20.04 host and `-ccbin g++-15 -U_GNU_SOURCE -D_DEFAULT_SOURCE` on the Fedora ones on its own; the configuration file was the same on all five hosts.

Measured against the AVX build of the same engine on the same host, for two King clusters merging on a Kepler orbit, the CUDA build is ahead at every size measured:

| N | Host threads | RTX 5090 | RTX 5070 Ti | RTX 2080 Super Max-Q |
|---|---|---|---|---|
| 19 638 | 4 | 2.00 | 1.95 | 1.84 |
| 19 638 | 8 | 1.46 | 1.39 | 1.69 |
| 49 226 | 4 | 3.38 | 3.38 | 2.93 |
| 49 226 | 8 | 2.62 | 2.54 | 2.75 |
| 98 426 | 4 | 4.55 | 4.61 | 4.02 |
| 98 426 | 8 | 3.26 | 3.52 | 3.77 |

There is no size below which the CPU build is the better choice; any crossover lies under N ≈ 2×10⁴, where a run costs seconds either way. Beyond that the gain depends little on the card. Force-kernel throughput spans a factor 5.7 across these three cards at N ≈ 10⁵ (4.2, 15.2 and 23.9 TFLOP s⁻¹), while the end-to-end speed-up spans only 4.02 to 4.61, and the 2019 mobile card reaches 87 % of what the RTX 5090 delivers. The pipeline is bound by the irregular force, which stays on the host: it takes 47 % to 89 % of the engine's accounted time in the 50 Myr merger runs, where mean device utilisation is 6 % to 16 %; on none of the five hosts did it exceed 22 %. Peak device memory is under 0.6 GiB at N = 10⁵, so an 8 GiB card suffices. Below N ≈ 10⁵ the throughput therefore rises with more concurrent jobs per card and with faster host cores; a faster card adds little.

Halving the host threads costs almost nothing on the GPU path. A four-thread CUDA job reaches 79 %, 81 % and 98 % of the corresponding eight-thread wall time on the three hosts above, and the speed-up over the AVX build is larger at four threads on all three.

The device computes the regular force in single precision and returns it as `double`. Over a 50 Myr merger of 2 × 25 000 stars, the cumulative energy errors on the five hosts of the table above run from −3.4×10⁻³ to +2.5×10⁻³ and the largest per-step excursion from 4.7×10⁻⁴ to 1.6×10⁻³, all well within what `qe = 0.01` tolerates, with no systematic separation between the CUDA and AVX builds. The same case ends with 47 023 to 47 119 of 47 999 bodies bound across all hosts, a 0.20 % spread, the chaotic divergence expected under a different summation order. Results are reproducible to the last digit for a fixed host, binary and thread count, and only statistically so across hosts, so an energy error should be quoted with the machine that produced it. A study needing tighter energy conservation should use the CPU build or a shorter regular-force timestep.

### Recipe for a CUDA host

Shipped under `input_files/gpu/`: `gpu_pipeline.toml` clones and builds the engine with CUDA into `backend/Nbody6PPGPU-beijing-gpu` (architectures from `nvidia-smi`, HDF5 off) and runs `merger_50k.toml`, two King clusters of 25 000 stars, on device 0 with eight host threads; `cpu_pipeline.toml` builds the AVX engine into the default tree and runs the same merger, so the two are comparable binary against binary. The order on a fresh host:

```bash
git clone https://github.com/PaulGoG/Nbody6Dynamics.jl.git && cd Nbody6Dynamics.jl
julia activate.jl
julia scripts/run_gpu_validation.jl        # under tmux or nohup: the CPU reference of the 2 × 25k merger is the long stage
```

`run_gpu_validation` runs the logged stages as separate Julia processes and collects everything to pull back under `runs/gpu_validation_<machine>_<timestamp>/`: `HOST_INFO.toml` (GPU, driver, compute capabilities, CUDA path, `nvcc`, `gcc`, `gfortran`, glibc, the host compilers found for `-ccbin` and the verdict of the host-compiler probe, Julia, package commit), `suite.log` (the test suite with `NBODY6_GPU_TESTS=1`: CUDA build in a temporary tree, N = 1000 on one device, then on two when present), `gpu.log` (`gpu_pipeline.toml`), `cpu.log` (`cpu_pipeline.toml`), `bench.log` with the benchmark CSV and the `RUN_INFO.toml` and `telemetry.csv` of every benchmark run, and `VALIDATION.toml` (status, exit code and duration per stage, the run directories created). A failed stage does not stop the later ones; the benchmark stage is skipped, with the reason recorded, when a build tree it needs is missing. The four probes above 5 × 10⁵ bodies are stages too, `gpu_merger_600k`, `gpu_single_600k`, `cpu_merger_600k` and `cpu_single_600k` (`input_files/gpu/<stage>.toml`), not in the default list and skipped when the tree their binary needs is missing. `--stop-on-failure` turns the stage list into a gated chain: a failed or incomplete stage skips every later one, and a host whose compiler probe did not pass runs nothing that needs `nvcc`; with it, a whole validation series is one invocation under `nohup`.

A pipeline stage that exits zero is recorded `incomplete`, with the reason, unless it also left a run directory carrying the `[pipeline] completed` marker and an engine segment that reached `END RUN`: the run summary is written the moment the engine exits, so a process killed during post-processing or plotting leaves a directory that would otherwise pass inspection, and the pipeline also completes on the partial output of an engine that halted.

A stage killed by a signal is recorded with that signal, separately from its exit code. Whether it is run again is a policy with three settings: `max_retries` (default 1), `retry_signals` (default the crash signals SIGILL, SIGABRT, SIGBUS, SIGSEGV = 4, 6, 7, 11) and `retry_stages` (default the test suite only); on the command line `--max-retries=`, `--retry-signals=` and `--retry-stages=`. With the defaults the suite is rerun once after a crash signal, such as a compiler crash during JIT, and a pipeline stage is not repeated; a SIGKILL or SIGTERM comes from an operator, the out-of-memory killer or a session teardown and is not retried. The output of every retried attempt is kept as `<stage>.attempt<k>.signal<N>.log`, the signals are listed under `retried_signals`, and the policy in force under `[retry]` in `VALIDATION.toml`. A retried pipeline stage starts from a clean run directory; the crashed attempt's `runs/<run_id>` is kept as `runs/<run_id>.attempt<k>.signal<N>`.

`<machine>` is the hostname followed by compact CPU and GPU tags, as `[hardware] machine` in every run summary and host record; cloned workstations share a hostname, and the tags keep their data sets apart. `--dry-run` writes the host record and the planned commands only; `--stages=suite,gpu` selects stages; `--stop-on-failure` gates them as above; `--n=`, `--threads=`, `--gpus="0;0,1"` and `--tcrit=` set the benchmark grid (the GPU lists default to device 0, plus devices 0 and 1 when two are visible). The same stages by hand:

```bash
NBODY6_GPU_TESTS=1 julia -e 'include("activate.jl"); Pkg.test()'
julia scripts/run_setup.jl input_files/gpu/gpu_pipeline.toml
julia scripts/run_setup.jl input_files/gpu/cpu_pipeline.toml
NBODY6_GPU_BACKEND=backend/Nbody6PPGPU-beijing-gpu julia bench/gpu_scaling.jl 20000,50000,100000 4,8 "0" 0.25   # "0;0,1" with two devices
```

Above 5 × 10⁵ bodies the same folder holds the probes that show the device's advantage at the scale a workstation cannot reach on its CPU alone: `merger_600k.toml`, two King clusters of 300 000 stars on the orbit of `merger_50k.toml`, and `single_600k.toml`, one King cluster of 600 000 stars at rest, each integrated for two N-body time units, and the four pipeline configurations that run them on the trees built above, `gpu_merger_600k.toml`, `cpu_merger_600k.toml`, `gpu_single_600k.toml` and `cpu_single_600k.toml` (device 0, eight host threads). Their install phase is off, so `gpu_pipeline.toml` and `cpu_pipeline.toml`, or the `:gpu` and `:cpu` stages of the validation driver, must have built the two trees first. The merger files raise `merger.virial_max_n`, because the generator otherwise refuses to virialise a cluster above 2 × 10⁵ stars, and the pipelines set `postprocess.pair_sum_max_n = 100000`, so the O(N²) integrals, remnant and per-cluster diagnostics are skipped with a warning and the two binaries are compared on the engine time, `run.elapsed_seconds` in `RUN_INFO.toml`. Start Julia with threads: the virialisation of 6 × 10⁵ bodies is a threaded pair sum of about 100 s on twelve threads and ten times that on one. The benchmark reaches the same regime directly, running the CPU and the GPU binary at equal N and threads for a quarter of a time unit each.

```bash
julia -t auto scripts/run_setup.jl input_files/gpu/gpu_merger_600k.toml
julia -t auto scripts/run_setup.jl input_files/gpu/cpu_merger_600k.toml
julia -t auto scripts/run_setup.jl input_files/gpu/gpu_single_600k.toml
julia -t auto scripts/run_setup.jl input_files/gpu/cpu_single_600k.toml
grep -H '^elapsed_seconds' runs/merger_*600k_*/RUN_INFO.toml
julia scripts/run_gpu_validation.jl --stages=bench --n=600000,1000000 --threads=8 --gpus=0   # "0;0,1" with two devices
julia scripts/run_gpu_validation.jl --stop-on-failure --stages=suite,gpu,cpu,bench,gpu_merger_600k,gpu_single_600k,cpu_merger_600k,cpu_single_600k --n=100000,600000,1000000 --threads=8 --gpus=0   # the whole campaign, gated
```

The toolkit need not be on `PATH`: the build looks at `CUDA_HOME`, `/usr/local/cuda` and the other standard locations, or at `cuda_path`, and exports the toolkit's `bin` and `lib64` to `configure`, `make` and the launch script; `configure` also receives `--with-cuda=<path>`. CUDA 13 toolkits work: the engine's own copy of `helper_cuda.h` reads `cudaDeviceProp` fields that CUDA 13.0 removed, so the build places the package's `deps/cuda` (NVIDIA's current samples headers) ahead of it in the `nvcc` include path. A host compiler newer than the toolkit supports (CUDA 13.x accepts GCC up to 15; Fedora 44 ships GCC 16) needs a compatible one for the CUDA host code only. Install the distribution's side-by-side compiler (`sudo dnf install gcc15 gcc15-c++` on Fedora, which provides `g++-15`; `gcc14-c++` likewise) and the build picks it up through `-ccbin` on its own, or point `nvcc_flags = ["-ccbin", "<path>"]` at any supported `g++`. Fortran and the rest of the engine still compile with the system toolchain. A glibc newer than the toolkit supports is the other obstacle: glibc 2.42 and later (Fedora 43/44, Ubuntu 26.04, Debian 13) declare `rsqrt` and `rsqrtf` with an exception specification that CUDA 13.1's `crt/math_functions.h` lacks, and `nvcc` then rejects every host compiler with "exception specification is incompatible". The probe recognises the message and adds `-U_GNU_SOURCE -D_DEFAULT_SOURCE`, which keeps glibc's GNU-extension declarations out of the CUDA sources; the engine's GPU sources use none of them. The alternative is to patch `<toolkit>/targets/x86_64-linux/include/crt/math_functions.h`, adding `noexcept(true)` to the two declarations, which needs root and is undone by a toolkit update.

Each run's `RUN_INFO.toml` carries the build record (`[build]`: architectures, `nvcc` release), the devices the engine initialised (`run.gpu_devices`), the GPU telemetry summary and the kernel label of the throughput profile; the benchmark prints the GPU speed-up over the CPU binary at equal N and threads and writes `bench/results/gpu_scaling_<timestamp>.csv`. To use one binary on several machines set `cuda_arch = ["sm_90", "sm_120"]` explicitly; `gpu_list = [0, 1]` puts two devices in one process.

### Fedora h5pfc workaround

On Fedora the HDF5 parallel Fortran wrapper `h5pfc` may carry an erroneous `/openmpi-x86_64` suffix in its `includedir`, preventing `hdf5.mod` from being found. Nbody6Dynamics detects this and prints the fix:

```bash
sudo sed -i 's|/openmpi-x86_64||g' /usr/lib64/openmpi/bin/h5pfc
```

---

## 7. Simulation Execution

### Run ID system

Each run gets a unique ID `{prefix}_YYYYMMDD_HHMMSS_{4hex}` (e.g. `run_20260325_143022_a1f3`); merger runs are prefixed `merger_` (e.g. `merger_run_20260325_143022_a1f3`). Run directory layout:

```
runs/run_20260325_143022_a1f3/
├── config.toml               # frozen snapshot of the configuration used, with its paths made absolute
├── environment_manifest.toml # the resolved manifest of the environment the run used
├── RUN_INFO.toml             # run summary: identity/timing/thread layout, commits, hardware fingerprint, telemetry summary, file inventory, pipeline completion
├── telemetry.csv             # hardware telemetry time series (when telemetry_interval > 0)
├── telemetry_<k>.csv         # telemetry of segment k of a resumed or restarted run
├── stellar_census.csv        # stars per class and epoch (runs with sev.83 output)
├── snapshot_integrals.csv    # integrals of motion and bound set per snapshot
├── energy_intervals.csv      # engine DE per adjustment interval with its correction channels
├── engine_events.csv         # stamped event lines of the stdout capture
├── mass_budget.csv           # mass per snapshot against escapers, stellar and collision losses
├── energy_budget.csv         # energy per snapshot against escapers and engine corrections
├── angular_momentum.csv      # angular-momentum budget, rotation by radius and mass class
├── equipartition.csv         # Bianchini equipartition mass per snapshot
├── remnant_diagnostics.csv   # remnant structure, rotation, segregation (runs with initial clusters)
├── progenitor_budget.csv     # mass split of every progenitor (runs with initial clusters)
├── merger_tree.csv           # persistent joins of the progenitors (two or more initial clusters)
├── merger_epochs.csv         # contact, core coalescence, dissolution (runs with initial clusters)
├── pair_separation.csv       # density-centre separation of every cluster pair with its regime
├── binary_spans.csv          # engine-regularised binary spans (binary_spans = true)
├── bound_spans.csv           # bound pairs and their spans (bound_spans = true)
├── binary_census.csv         # union of both span levels per pair (both span stages on)
├── binary_population.csv     # binary fractions per shell, class and level (binary_population = true)
├── validity.toml             # validity record of the run
├── validity_snapshots.csv    # per-snapshot part of the validity record
├── nbody6dynamics.log        # teed pipeline log
├── output/                   # all simulation artefacts
│   ├── nbody6++.avx          # binary copy under its build name (reproducibility)
│   ├── BUILD_INFO.toml       # build record copied from beside the binary
│   ├── _launch.sh            # generated bash launch script
│   ├── out1000               # captured stdout
│   ├── err1000               # captured stderr
│   ├── conf.3_*              # particle snapshots
│   ├── lagr.7                # Lagrangian radii
│   ├── esc.11                # escaper events
│   ├── sev.83_*              # stellar evolution snapshots
│   ├── bev.82_*              # regularised-binary snapshots
│   ├── comm.1_<t>            # COMMON dump at the end of the run, at a stop or at a halt
│   └── comm.2_<t>            # COMMON dump at every adjustment (checkpoint = true)
└── plots/                    # post-processing plots & GIF animations
```

Runs from generated initial conditions additionally contain `dat.10`, `merger.inp`, `merger_summary.txt`, and `merger_ic.toml` in `output/`, and the remnant diagnostics and the progenitor budget (with the merger tree from two clusters on) in the run directory. A run with snapshots gets `snapshot_integrals.csv` while `postprocess.snapshot_integrals` is on and no snapshot holds more than `pair_sum_max_n` stars. A run with a stdout capture gets `energy_intervals.csv` and `engine_events.csv`; one with the snapshot integrals and a stdout capture gets `mass_budget.csv`, `energy_budget.csv`, `angular_momentum.csv` and `equipartition.csv`, each under its `[postprocess]` switch. The binary tables are written when their `[postprocess]` stages are on, the validity record unless `validity = false`; each table is written only when its stage ran. All derived tables are written by the pipeline itself, with or without a figure backend.

A run directory that already holds a `RUN_INFO.toml` is never started again: `run_pipeline` with an explicit `run_id`, `run_simulation` and `submit_run` refuse it with an `ArgumentError`, and such a run is continued with `resume_run` or `resume_pipeline`.

### Launch script

The generated `_launch.sh` sets `ulimit -s unlimited` (Fortran stack), `OMP_STACKSIZE=4096M`, `OMP_NUM_THREADS` when `simulation.omp_threads > 0`, `GPU_LIST` when `simulation.gpu_list` is nonempty, CUDA environment variables (if GPU enabled), and `stdbuf -oL` for line-buffered output where available. The script stays the parent of the engine and turns a SIGTERM into a stop request ([Signals and interrupts](@ref)). The record carries both ids: `pid` is the script, the process a stop request (SIGTERM) is addressed to, `engine_pid` the engine. A SIGKILL of the script alone cannot be trapped and orphans the engine; the package kills the process group instead, and an operator who must kill by hand kills `engine_pid`. The backend takes its thread count from the OpenMP runtime alone (there is no input parameter for it) and echoes it at start-up; that echoed value is recorded as `run.omp_threads_reported` in `RUN_INFO.toml` next to the configured `run.omp_threads`, `run.mpi_ranks` and `run.gpu_list`; the devices the GPU library initialised appear as `run.gpu_devices`, and the binary's build record as the `[build]` table.

### Choosing the thread count

The backend's OpenMP parallelism saturates early for the particle numbers a workstation handles: on a 22-thread machine the two-cluster benchmark (`bench/thread_scaling.jl`) reaches its shortest wall time at four threads for N ≤ 2×10⁴, while more threads only add CPU time (efficiency 0.38 at 22 threads). Parameter sweeps and ensembles are therefore best run as several four-thread jobs in parallel; the benchmark script sweeps thread count and N on your hardware and reports the fitted cost, using the telemetry of each run.

### Choosing the GPU devices

`bench/gpu_scaling.jl` runs the same two-cluster case with the CPU and the GPU binary over a grid of N, thread counts and `GPU_LIST` values, and prints the GPU speed-up at equal N and threads together with the backend's regular-force share and the kernel throughput. The regular force grows as N² against `N⟨N_nb⟩` for the neighbour force, so its share, and with it the gain from the GPU, rises with N; at N = 2×10⁴ it is two thirds of the backend CPU time on the reference workstation, which bounds the gain there at about 3×. Two devices in one process (`gpu_list = [0, 1]`) halve only the regular-force term, so they pay off later in N than the first device. Under MPI every rank on a host applies the same `gpu_list`; per-rank device slicing is not provided. `bench/gpu_cells.jl` is the device-side counterpart for large cells: a grid of (cell, N, host threads, `GPU_LIST`, MPI ranks) points, the single cell being one King cluster at rest and the dual cell the two-cluster case, run with post-processing off and read back into one CSV row per run (wall time, the backend timing table, kernel throughput, GPU utilisation, power and memory, host RSS and CPU efficiency, the machine identity and the run ID); a failed run is recorded and the grid continues. `julia bench/gpu_cells.jl --cells=single,dual --n=1000000 --threads=8 --gpus="0;0,1" --tcrit=2.0` is a strong-scaling pair on a two-device node; `--cpu` adds the AVX rows and `--mpi-ranks=2` runs the device rows on an MPI+CUDA tree. `bench/gpu_cells_figures.jl` draws two figures from any set of those CSVs: the multi-device scaling of the machine that ran with two devices (strong scaling as speed-up against the device count for the regular-force share and the wall time, weak scaling with N ∝ D, host-thread scaling) and the cross-hardware chart of every card (wall time on a log axis with a tick at the regular-force share, and the kernel rate as a fraction of the FP32 peak from a `--cards` table, which also sets the axis order and the datacenter / consumer divider). The backend timers are summed over threads, so the figures use their shares of the wall time. `--synthetic` fabricates a data set to rehearse the layout.

The indices of `gpu_list` are those of `nvidia-smi`, the PCI-bus order: with a non-empty list the launch script exports `CUDA_DEVICE_ORDER=PCI_BUS_ID` next to `GPU_LIST`, so the engine and the telemetry mean the same device by an index. Without that setting the CUDA runtime numbers the devices fastest first, which differs from the `nvidia-smi` order on a host with unlike devices. The GPU columns of the telemetry cover the devices of the list only; with an empty list they average and sum over every device of the host.

### Real-time monitoring

During execution, ADJUST summaries are echoed live, with the elapsed wall time in the brackets:

```
[3m 12s]  t_NB=0.0500  t_Myr=0.4  N=9998  |ΔE/E|=1.23e-06  Q_vir=0.987
```

### Completion detection

The engine prints `END RUN` (with the final timing tables) when its termination criterion is met, and normally exits right after. In tidal-field runs it can print everything and then fail to exit, which blocks the pipeline. With `simulation.exit_grace > 0` a monitor watches the last 64 KiB of the stdout capture for that line and, once no file of the output directory has changed for the grace period with the process still alive, terminates it. The engine writes its final COMMON dump after `END RUN` when `KZ(1) > 0`; that write keeps the directory changing, so a dump of any size is never interrupted. The segment then carries `completed = true`, `terminated_after_completion = true` and the signal exit status, post-processing proceeds, and the sweep summary counts the point as completed (`completed` column) even though its exit status is nonzero. The monitor acts only on a run that printed `END RUN`.

**Stopping a run.** The engine runs in its own session (`detach`), so the hangup of a terminal closing above the pipeline never reaches it; for the same reason the terminal's Ctrl-C never reaches it either, and the pipeline forwards an interrupt itself: SIGINT to a pipeline process (`kill -INT <pid>`, or Ctrl-C in the foreground) raises `InterruptException`, the handler asks the engine to stop (SIGTERM to the launch script, which the script turns into a `STOP` file; SIGKILL of the engine's process group 15 s later if it has not exited), closes the segment record with what the stdout shows (`stopped` with the dump when the engine stopped as requested, else `killed`; `stop_requested = "interrupt"`), writes nothing further and re-raises. A SIGTERM of a pipeline process asks its engines to stop and waits for them ([Wall budget and stop requests](@ref)). A SIGKILL runs no handler and leaves the engine running as an orphan: to end a whole tree at once, signal the engines by name as well, for example `pkill -KILL -f 'run_gpu_validation.jl|run_setup.jl|gpu_scaling.jl|nbody6[+][+]'`, and confirm with `pgrep -af 'nbody6[+][+]'`. A SIGTERM sent to the engine process itself is ignored (the launch script starts it so); a stop by hand is `kill -TERM <pid of _launch.sh>` or a `STOP` file in the output directory. The record's `package_commit` and `backend_commit` are captured at launch; a `git pull` on the host during a run does not change them.

### Stellar-evolution options at start-up

The engine's `READSE` (`input.F`) sets the SSE/BSE/collision parameters of the input's `Level`, then reads the `&INSSE`, `&INBSE` and `&INCOLL` groups over them and prints the resulting set (`SSE FLAGS`, `BSE PARAMS`, `COLL PARAMS`). A group it cannot read (an unknown name, a non-numerical value) is reported by one line, `insse: invalid Namelist format`, and the run goes on with the Level's values. Every segment, the first and every restart (`MODIFY` calls `READSE` again), therefore compares the echo with the input file it ran from (`check_stellar_echo`): the Level table and the assignments of the three groups give the requested set, integers must agree exactly and reals to the echo's three significant digits. On a mismatch or an invalid group the engine's process group is killed at once, before it integrates beyond t = 0 (the start-up dump at t = 0 may exist; a resume from it is checked again, since `MODIFY` reads the groups anew), and the stage raises after the record is written. The segment records the outcome as `stellar_echo` (`"passed"`, `"mismatch"`, `"invalid_namelist"`, `"absent"` when the engine exited before the echo, `"not_applicable"` for Level `'0'`) with `stellar_echo_mismatches`.

### Wall budget and stop requests

A queue with a time limit ends a job whether or not the integration has reached a restart dump. With `simulation.wall_budget` set, the runner creates the file `STOP` in the output directory `stop_margin` seconds before the budget expires. The engine polls for that file every few seconds of wall time; when it finds it, it finishes the current block, writes a dump `comm.1_<t>` at the time it has reached and exits. The segment is recorded with `status = "stopped"`, `stop_requested = "wall_budget"`, the dump name (`stop_dump`) and the time (`t_end`), and the run continues from that dump in a later segment. The dump of a stop is written only if the input has `NCOMM = 1` or no periodic dumps (`KZ(2) < 1`): the engine counts every dump call and writes one in `NCOMM`, the one at a stop included.

The same request is made by a signal. SIGTERM is what a batch scheduler sends at the time limit and on cancellation, to the driver and, with a plain `scancel`, to every process of the job. Either way the engine is asked to stop with a dump; the driver terminates one that has not exited within `stop_margin` seconds and records `stop_requested = "signal"` ([Signals and interrupts](@ref)). A stop request left in the output directory is removed when the next segment starts. An operator interrupt (Ctrl-C) makes the same request and records `stop_requested = "interrupt"`.

Set `wall_budget` below the scheduler's time limit, so that the run stops at the budget and the signal is not needed. A SIGTERM that reaches the driver in the first seconds after its start-up can block its exit; the run is then continued from the dump like one that crashed ([Signals and interrupts](@ref)).

With `checkpoint = true` in `[merger.nbody6]` the engine also writes a dump at every adjustment, which is what a run that was killed resumes from. Each is of the order of 1 kB per body (642 MB at 6×10⁵ bodies) and the engine never removes one, so a long run accumulates as many as it has adjustments; the generator prints the total. `simulation.checkpoint_keep = k` deletes all but the newest `k` while the engine runs. Two is the minimum because a dump being written when the engine dies is incomplete.

### Live sparklines

With `simulation.live_diagnostics = true` (and `monitor = true` on an interactive terminal) the monitor prints, every `live_interval` seconds, two in-terminal sparklines built with UnicodePlots from the ADJUST records so far: the virial ratio `Q = T/|W|` and `log10 |ΔE/E|` against time (Myr when the scaling is known). The panel is written to stderr below the log lines, the spinner resumes underneath, and nothing of it reaches `nbody6dynamics.log`. Runs that print fewer than two adjustments show no panel.

### Resuming and restarting a run

`resume_run(run_dir)` continues an interrupted run to its end time: `TCRIT` of its original input, or the later end a restart segment was given (`t_start + tcrit_extra` of any `restart` segment), so an extension persists through the resumes of its chain and a shorter restart does not shorten the run. It reads the last segment's status from `RUN_INFO.toml`: a `completed` run is left alone, so the call can be repeated safely; a run that was `stopped` at its wall budget, `killed`, ended by an engine error (`failed`), or left by a restart at the end of a span short of the run's end time (`span_end`) gets one more segment from the last complete dump that was not written during a triple, quad or chain regularization (the subsystem counter `NSUB` in the dump header is zero; the engine cannot restart from any other dump, and builds before `v2026.07.6` wrote such dumps at the end of a run and at an energy-check halt). After a stop that dump is the one the engine wrote on request, and the join is exact. After a kill it is the last periodic dump of a checkpointed run, and everything the dead segment wrote after it is first moved to `output/discarded/segment_<k>/`: the tail of the stdout capture, the later records of `lagr.7`, `global.30`, `esc.11` and `event.35`, the later snapshots and dumps. The series the package reads are then single-valued again. The engine's other appended files (`coll.13`, `sediag.38`, …) cannot be cut by time; they keep the dead interval, and the new segment's record names them (`discarded.uncut`) with the interval. A `halted` run, one ended by the start-up `watchdog` and one `stalled` by the stall watchdog are refused, and so is a run whose engine is still alive. A record left `running` (its driver was killed) is checked by the processes it names (`pid`, the launch script, and `engine_pid`), which are looked up on this host. From another host (a login node, for a segment of a compute node) they cannot be seen, and `resume_run`, `restart_simulation` and `submit_restart` refuse the run: a second engine in the output directory would corrupt it. `confirm_segment_ended(run_dir)` (from the shell: `julia scripts/run_resume.jl <run_dir> --confirm-ended`) closes such a record on the caller's statement that the engine has ended, with the end the stdout capture shows, and keeps the statement as `end_confirmed`. Make sure of that end first, as the docstring of the function says: the processes are gone from the host the record names, or its Slurm job has ended on a cluster that tracks a job's processes by cgroup. The engine runs in a session of its own, and the other trackers [can leave it behind](https://slurm.schedmd.com/slurm.conf.html#OPT_ProctrackType) when `squeue` no longer lists the job. A host that has changed its name still finds a live engine of its own, and needs the call for one that has ended. Do not rename the directory of a live run, nor continue it through another mount path: the engine is recognised by that path.

Every call that continues or settles a run first takes its launch claim, the file `<run_dir>.claim` beside the run directory, and removes it when it returns: `resume_run`, `restart_simulation`, `resume_pipeline`, `restart_pipeline`, the worker of a sweep point, the `cluster_segment` of a job, `submit_restart` and `confirm_segment_ended`. A second process that enters the same run meanwhile is refused with the holder's process, host and entry point, whatever the segment record says. Two drivers that reach a run at the same moment can therefore not both find it resumable and start two engines in its output directory, also not in the minutes in which the initial conditions of a sweep point are generated and no segment record exists yet. A claim whose process has ended is replaced when it is of this host (the process is identified by its pid and start time). That judgement needs the holder's process to be inspectable from the calling process: it is looked up by its pid and its start time. A holder that cannot be inspected is not taken as ended: the process of another user on a host that mounts `/proc` with `hidepid`, whose entry is hidden, and a process in another PID namespace, as in a container that shares the host name and the file system (the claim records the namespace of its holder). The run is then refused until `confirm_segment_ended(run_dir)` has removed the claim on the caller's statement that its holder has ended. A claim of another host cannot be checked, like a record left `running` there: the call is refused until `confirm_segment_ended(run_dir)` has removed the claim on the same statement. Every removal of a claim that is not the holder's own happens while the removing process holds a second file, `<run_dir>.claim.break`, which only its creator removes; a process that dies inside those few file operations leaves it behind, and the run is then refused, with that file named, until it is removed by hand. That is needed after a process was killed without a chance to clean up (an out-of-memory kill, a node failure, a hang-up of the terminal that started it: Julia runs no exit hook on SIGHUP, so start long calls detached, with `setsid nohup`); an interrupt or a termination signal (SIGINT, SIGTERM) removes the claim with the exit, when the exit completes (a Julia process whose standard output is a pipe was seen to hang in its exit after SIGTERM, under Julia 1.13; it keeps the claim until it is killed, and a claim of this host whose process is gone is replaced by the next call). `run_pipeline`, `run_simulation` and `submit_run` take the claim as well when they are given a run id, and the post-processing phases of any pipeline take it for the run they write to, so a pipeline that only post-processes the latest run is refused while that run is being continued. A job waits up to a minute for the claim (the call that submitted it may still hold it) and, when it is refused, writes a ledger row `ended` with the status `refused` and the holder in its note. A restart request records how many segments the run had; a job that finds more leaves the request and marks it `refused`. The claim is one of the process: two tasks of one Julia process are not kept apart by it.

```julia
resume_run("runs/merger_demo_20260907_181355_2b7f")
```

The engine saves its state in COMMON dumps: `output/comm.1_<t>` when a run ends (`END RUN`, a stop request, an energy halt) and, with `checkpoint = true` in `[merger.nbody6]`, `output/comm.2_<t>` at every adjustment. The time in a file name is rounded to the digits of `dtadj`; the exact time of each dump is on the engine's ` MYDUMP` line in the stdout capture. For anything else (a chosen dump, more time than the original input asked for), `restart_simulation(run_dir; tcrit_extra = 5.0)` continues the run from the latest dump (or a chosen one, `dump = "comm.2_20.0"`) for `tcrit_extra` more N-body time units. The dump is copied to `output/comm.1`, which `KSTART = 2` reads, as a working copy that is removed when the engine exits. The original input recorded in `RUN_INFO.toml` (`run.input_file`, copied into `output/` at launch) supplies the `&ININPUT` block of the restart input, with `TCRIT` set to the increment the engine adds to the saved time, and its `&INSSE`, `&INBSE` and `&INCOLL` blocks, which the engine reads again at a restart (without them non-default stellar, binary-evolution and collision parameters would revert to the Level defaults). The termination time in Myr can be raised with `tcrtp0`. The engine runs in the same output directory with stdout and stderr appended, so the diagnostics, Lagrangian-radii, and escaper files continue and the time-stamped snapshot and stellar-evolution files carry on; post-processing reads the concatenated run as one. `RUN_INFO.toml` keeps one entry per launch in `segments` (kind, dump, extra time, elapsed, exit status), `run.elapsed_seconds` accumulates, and each segment's telemetry goes to `telemetry_<k>.csv`. Each entry carries a `status`: `running` from the launch until the engine exits, then `completed` (`END RUN` printed), `stopped` (ended at a stop request; resumable), `halted` (the engine's energy check stopped the run), `watchdog`, `stalled` (stopped by the stall watchdog), `killed` (ended by a signal, or the end was not witnessed) or `failed` (the engine exited by itself without any of these, as after a runtime error); `run.status` repeats that of the last segment. The entry is written when the engine starts, with the launch time, host, process id, package commit, the N-body time it starts from (`t_start`), the byte length of the stdout capture at that moment (`stdout_offset`) and those of `coll.13` and `coal.24` (`record_offsets`), and for a restart whether it repeats an interval the run had written (`rerun`: `false` when it continues on the dump a stopped or completed segment ended on); it is completed at exit with `t_end`, the elapsed time and the exit status. Post-processing uses the offsets and `rerun` to drop the collision and coalescence records a restart writes a second time; for segments recorded before 0.11.0, without them, the duplicates are inferred from time stamps that fall back.

```julia
restart_simulation("runs/merger_demo_20260907_181355_2b7f"; tcrit_extra = 5.0)
```

Two keywords change what the restarted engine does. `kz` writes option overrides into the restart input only, never into the original input; the engine re-reads `&ININPUT` at `KSTART = 2`, so a run can continue with few-body regularisation switched on (`kz = Dict(15 => 2, 18 => 1, 26 => 2)`). The restart input holds the groups of the original one that the engine reads, with these values replaced where they stand. A hand-written input is refused, before anything is written, when one of these groups holds something else than plain entries of its own variables (a comment inside the group, a repeat count, `&END` in place of `/`, an exponent letter other than `E` or `D`), or when an overridden option is not assigned by one `KZ` entry alone (`KZ(15)=2` beside `KZ(11:20)=…`). Comments belong before or between the groups. The first launch warns, with the reason, when its input is one of these; what depends on the call is found at the call: an option that no single entry assigns, a `tcrtp0` for an input without a `TCRTP0` entry. An override is any 32-bit value, negative ones included (`KZ(27) = -1`). `engine = :backend` replaces the run's binary copy by the build of the configured backend: the previous copy is kept as `nbody6++.avx.<commit>` and `BUILD_INFO.toml` is refreshed, so a run halted by an engine defect continues on a newer tag once `install.ref` is bumped and the backend rebuilt. Both are recorded in the segment (`kz_overrides`, `engine`).

```julia
restart_simulation("runs/merger_demo_20260907_181355_2b7f"; tcrit_extra = 5.0,
                   kz = Dict(15 => 2, 18 => 1, 26 => 2), engine = :backend)
```

Every new engine segment, resume or restart, clears the pipeline's completion stamp (`[pipeline] completed = false`, `reopened` with the time) before the engine starts: the products it certified belong to the output the segment changes. `restart_pipeline(run_dir; tcrit_extra, dump, kz, engine)` is the pipeline form of `restart_simulation`: it post-processes and draws the figures when the restart reaches the run's end time, and leaves a stopped restart to `resume_pipeline`. So it does a restart for a span that ends before the run's end time: the engine prints `END RUN` at the end of that span, the segment is recorded as `span_end` instead of `completed`, the run is neither post-processed nor stamped, and `resume_run`, `resume_pipeline`, a re-entered sweep and a job chain continue it to its end time. A run that is to end there for good is post-processed where it stands, by the pipeline with `simulation.run_test = false` and `postprocess.data_dir` on its output, instead of being resumed.

### Hardware telemetry

Every run records the exact CPU consumption of the backend process tree from `getrusage(RUSAGE_CHILDREN)` deltas: `cpu_user_s`, `cpu_system_s`, `threads_total` (effective OpenMP threads × MPI ranks), and `cpu_efficiency = (user + system) / (elapsed × threads_total)`, the fraction of the reserved CPU capacity the integration actually used. These land in the `[telemetry]` table of `RUN_INFO.toml`.

With `simulation.telemetry_interval > 0` (default 5 s) an asynchronous sampler additionally writes `runs/<run_id>/telemetry.csv`, one row per interval, with the columns of `TelemetrySample`: elapsed time, process count, resident memory and high-water mark summed over the tree (from `/proc/<pid>/status`), cumulative CPU time and the derived cores-busy rate (from `/proc/<pid>/stat`), the 1-minute load average, and, when `build.enable_gpu` is set, one `nvidia-smi --query-gpu` sample per interval over the devices of `simulation.gpu_list` (every device when the list is empty) of utilization, memory utilization, memory used, power and temperature (mean, sum, or maximum over devices). The summary adds `peak_rss_mib`, `mean_cores_busy`, `peak_cores_busy`, `peak_load_1min`, and the GPU means and peaks when GPU samples exist. Sampling is Linux-only; a failing `nvidia-smi` disables GPU sampling for the rest of the run after one warning, and a sampler failure never aborts the run.

The backend's own performance report is captured as well. The last timing table it prints to stdout (one per `DTADJ`, cumulative CPU seconds per code section: regular and irregular force, prediction, KS, adjust, output, communication, …) becomes the `[telemetry.backend_timing]` sub-table with lower-case keys (`total`, `reg`, `irr`, `ks`, `reg_gpu_s`, …), and the `Perf.(Gflops)` lines of the AVX/SSE or GPU regular-force profiles on stderr are summarised as `[telemetry.force_kernel_gflops]` (`samples`, `mean`, `peak`).

### Cost estimate at launch

With `[cost] enabled = true` (the default) every engine launch, first segment or restart, is preceded by an estimate: `estimate_cost` reads `N`, `NNBOPT`, `TCRIT`, `DTADJ` and `DELTAT` from the input file (a restart passes the remaining span), takes the rate in seconds per N-body time unit from the table at that `N` (`cost_rate`: log–log interpolation between the rows, extrapolation with the exponent of the nearest segment; a configuration of more than one cluster, as the record of the initial conditions beside the input counts them, is multiplied by `merger_factor`), and derives the wall time, the number of segments the wall budget implies (`wall_s / (wall_budget − stop_margin)`, rounded up) and the disk the run will take: the restart dumps (one per adjustment unless `checkpoint_keep` bounds them, at the size `_checkpoint_dump_bytes` gives), the `conf.3` snapshots (40 bytes per body per output) and the stellar and binary text outputs (about 130 bytes per star per output). The estimate is logged and written into the segment record (`cost_wall_s`, `cost_segments`, `cost_disk_bytes`, `cost_rate_s_per_nb`, `cost_basis`). When `budget_hours > 0` and the wall time exceeds it, the launch warns or, with `on_exceed = "refuse"`, raises an `ArgumentError` before anything is written.

The built-in table is the September 2026 measurement of the GPU build on one NVIDIA H200 NVL with 8 host threads, single King cluster at rest (`bench/gpu_cells.jl`, `bench/gpu_scaling.jl`): 64 s per unit at N = 10⁵ (over 0.25 units, start-up included: an upper bound), 281 s at 5×10⁵ and 1087 s at 10⁶ (2.0 units each). The two-cluster cells cost 1.85–1.99 times the single cell at equal N, hence the merger factor. Thread count changes the rate by less than 15 % and is not modelled. Replace the rows through `[cost] table` once your own device has been measured; a one-row table is refused because nothing can be interpolated from it. A CPU build (`build.enable_gpu = false`) without a table of its own is still estimated from the H200 rows, and the logged basis says so; give it measured rows before setting `on_exceed = "refuse"`.

### Batch jobs under Slurm

A run longer than the queue's time limit is a chain of engine segments, one job each: the first job starts the pipeline, every later one resumes it ([Resuming and restarting a run](@ref)), and the job that reaches the end time post-processes and draws the figures. With `[cluster] enabled = true`:

```bash
julia scripts/run_cluster.jl config.toml                # submit the chain
julia scripts/run_cluster.jl config.toml --dry-run      # render the job script and the submission commands only
```

`submit_run` fixes the run id (`--run-id=<id>` or generated as `run_pipeline` would), creates `<runs_dir>/<run_id>/cluster/` with the frozen configuration (`config.toml`, absolute paths) and the generated job script `job.sbatch`, and submits. The script is generated at submission from the `[cluster]` keys: the `#SBATCH` lines (job name, partition, account, qos, nodes, tasks, CPUs, memory, gres, exclusive, time limit, the extra options), `--signal=B:TERM@<stop_margin>`, `--output=<run_dir>/cluster/slurm_%j.out`, the prologue lines, `JULIA_NUM_THREADS`, and `exec julia --project=<project> -e '… cluster_segment(ARGS[1])' <run_dir>`, where `<project>` is the environment the run was submitted from (CairoMakie is loaded in the job when the submitting session has it, and a run with `[visualization] enabled` is refused from a session without it). The `exec` makes the Julia driver the batch-step process, so the scheduler's signal before the limit reaches the driver, whose exit hook stops the engine with a dump; a job-wide SIGTERM (`scancel`) is handled by the launch script ([Wall budget and stop requests](@ref)). The wall budget stays the normal path: `simulation.wall_budget` is required, and `wall_budget + stop_margin + overhead` must fit `time_limit`, which in turn must not exceed `partition_limit` when that is given; a configuration that does not fit is refused by `load_config`.

There are two chain modes. `chain = "resubmit"` submits one job; at the end of its segment the job submits its successor with `--dependency=afterany` on itself while the run is short of its end time and below `max_segments` (`0` = no cap), so the chain grows as needed and a run that completes early submits nothing further. `chain = "dependency"` submits `max_segments` jobs at once, each `--dependency=afterok` on the one before (`--kill-on-invalid-dep=yes`); a run that completes earlier leaves the remaining jobs to exit at once with nothing to do. A run halted by the engine's energy check, terminated by the start-up watchdog or stopped by the stall watchdog ends the chain in both modes, since a resume would refuse it. A resubmit chain also stops after a segment that ended `failed` or `killed` without progress, or after the second failed segment in a row, with a warning and a `chain_stopped` row in the ledgers.

Inside the job, `cluster_segment(run_dir)` runs the segment (`run_pipeline` on the first job, `resume_pipeline` afterwards), keeps `scontrol show jobid -dd` of the job in `cluster/job_<id>.txt`, and appends to the ledgers: `cluster/jobs.csv` in the run directory and `cluster_jobs.csv` in `runs_dir`, one row per event (`submitted`, `started`, `ended`, `chain_stopped`) with the time, run id, job id, the job it depends on, the segment count, the run status, the host and a note (the submission command, or the reason of a stop). `read_job_ledger` reads either as a `Vector` of `NamedTuple`s with nine `String` fields. The segment records of `RUN_INFO.toml` carry the job id as well (`slurm_job_id`). A dry run writes the script and prints the submission commands with placeholders for the job ids, and writes no ledger row.

A run that has ended is continued by a restart job: `submit_restart(run_dir; t_end, t_end_myr, tcrit_extra, dump, kz, engine, dry_run)`, or from the shell

```bash
julia scripts/run_cluster.jl <run_dir> --restart --t-end-myr=680        # extend a completed run
julia scripts/run_cluster.jl <run_dir> --restart --dump=comm.2_812.5 --kz=15:2,26:2   # a halted run from an earlier dump
julia scripts/run_cluster.jl <run_dir> --restart --t-end=80 --dry-run   # render only
```

The run's frozen `config.toml` must have `[cluster] enabled = true`. The end of the restart is `t_end` [NB], `t_end_myr` [Myr] (with the time unit of `global.30`) or `tcrit_extra` after the dump, and by default the run's end time; an end before the run's end time does not shorten the run, whose chain continues from there with resumes; the dump is the one a resume would take unless given. Both are resolved and checked at submission (dump complete, `NSUB = 0`, end after the dump, valid option overrides, the last segment not left `running` by a live engine or by another host, no other request pending) and written to `cluster/restart.toml` with status `pending`; one job is submitted with the run's job script, and the ledger row's note names the dump and the end time. A segment left `running` by another host cannot be checked at submission: the request is refused until `confirm_segment_ended(run_dir)` has closed it (see `resume_run` above). A job that still finds the last segment `running` ends with that error and marks the request `refused`; request the restart again with `submit_restart`. A consumed or refused request is kept as `cluster/restart#k.toml` when a later restart is submitted. The job's `cluster_segment` marks the request `consumed` with its job id before it starts the engine, runs `restart_pipeline`, and continues the chain as for any run: a job cut during the restart segment is continued by a resume of it, and the restart is not run a second time. A dry run writes `cluster/restart_preview.toml` and the restart input `cluster/restart_preview.inp` and submits nothing.

On a Slurm GPU node the keys typically read `partition = "GPU"`, `gres = "gpu:1"`, `cpus_per_task = 8`, `mem = "64G"`, `sbatch_options = ["--hint=nomultithread"]`, with a prologue that sets the Julia depot and puts the CUDA toolkit on `PATH`; `input_files/gpu/gpu_single_600k.toml` carries such a block, disabled.

## 8. Parameter sweeps

A sweep runs the merger pipeline over a Cartesian grid of merger-TOML values times a set of seeds, one directory per point:

```toml
[sweep]
name = "demo"                              # letters, digits, "_", "-"
pipeline_config = "../config.toml"         # base pipeline config, relative to this file
merger_config = "merger_demo_small.toml"   # base merger config, relative to this file
seeds = [11, 12]                           # merger.seed at every grid point; distinct integers
concurrency = 5                            # simultaneous jobs; ≥ 1
omp_threads = 4                            # OpenMP threads per job; ≥ 1
runs_dir = "../runs"                       # sweep root: runs_dir/sweep_<name>_<timestamp>/
poll_interval = 2.0                        # seconds between job checks; > 0
controls = false                           # isolated single-cluster control companion per point
devices = []                               # CUDA devices the points are distributed over; [] = none; requires build.enable_gpu
engines_per_device = 1                     # engines admitted on one device at a time; ≥ 1

[sweep.grid]                               # dotted merger-TOML keys → arrays; Cartesian product
"merger.orbit.eccentricity" = [0.0, 0.6]
"merger.cluster2.N" = [500, 1000]
```

```bash
julia scripts/run_sweep.jl input_files/sweeps/sweep_demo.toml            # run
julia scripts/run_sweep.jl input_files/sweeps/sweep_demo.toml --dry-run  # prepare only
julia scripts/run_sweep.jl input_files/sweeps/sweep_demo.toml --sweep-dir=runs/demo --resume   # enter or re-enter
```

Axes address the merger TOML from its root; the parent table must exist in the base file (add `[merger.tidal]` with `kz14 = 0` to sweep the tidal field), and `merger.seed` is reserved for `seeds`. Axes are processed in key order with the first varying fastest; point directories read `<index>_<axis>=<value>_…_seed=<seed>`.

`prepare_sweep` writes each point's `merger.toml` and `config.toml` (the base pipeline config with the install phase disabled, an absolute backend path, the point directory as run root, the derived merger file and the sweep's `omp_threads`) and loads both back through the regular parsers, so an invalid point fails before anything runs. `run_sweep` then executes the points as separate worker processes (`continue_sweep_point`, which starts a new point with `run_sweep_point`, at most `concurrency` at a time, each logging to `<point>/sweep_point.log`, the run itself in `<point>/run/`). It rewrites `sweep_index.toml` on every state change (`pending`, `running`, `done`, `failed` with exit status and elapsed time; a point counts as `done` only when its run completed, and the ensembles use completed runs only), and writes `sweep_summary.csv`: index, id, seed, the axis values, status, elapsed time, exit status, and the final time, star count, pair count, energy error and virial ratio from the last ADJUST record. `sweep_figures` draws the half-mass Lagrangian radius and |ΔE/E| of every completed run on common physical axes, coloured by the value of one grid axis (the first by default; seeds share the colour), into `<sweep>/plots` with the base config's `[visualization]` settings. Four threads per job saturate the backend for N ≲ 2×10⁴ on the reference workstation, so five concurrent four-thread jobs use it fully.

On a GPU node the engine is host-bound (device utilisation of 14–33 % at the largest N measured), so several engines share one device. With `devices = [0, 1]` and `engines_per_device = k` the launcher assigns each point, when it starts, the device with the fewest engines running (ties to the lowest index), writes `simulation.gpu_list = [device]` into the point's frozen `config.toml`, and admits at most `k` engines per device in addition to the `concurrency` cap; the index statuses and the summary carry the `device` column (`-1` without device assignment). The base pipeline config must set `build.enable_gpu = true`, since the CPU binary ignores `GPU_LIST`. The device indices are those of `nvidia-smi` ([Choosing the GPU devices](@ref)).

**Re-entry.** A sweep whose driver was ended (a job cut at its time limit, a cancelled job, a crash) is continued by `resume_sweep(cfg, sweep_dir)`, or by `run_sweep.jl` with `--sweep-dir=<dir> --resume`, which prepares the directory when it does not exist and re-enters it otherwise, so one job script serves the first job of a sweep and every job that continues it. The index of an interrupted driver still lists its points as `running`, so the re-entry reads every point's state from its own run record: a completed and post-processed point is skipped, a `halted`, `watchdog` or `stalled` point keeps that status (`restart_simulation` or a restart job continues it explicitly), and every other point is launched again through the same worker entry, `continue_sweep_point`, which resumes a stopped or killed run from its last dump (`resume_pipeline`), post-processes a completed one that was not, and starts a point that never ran. The sweep configuration must describe the indexed points (number, ids, seeds, kinds); `concurrency`, `devices` and `engines_per_device` are taken from it anew, so a continuation may run with other resources. The index header counts the driver entries (`entries`), every launched point records the entry that ran it, and the point logs are appended. A Slurm job's early signal (`--signal=B:TERM@<s>`) reaches the batch shell, which in a sweep job is the driver. A driver that receives SIGTERM passes it to its workers and waits for them up to `stop_margin` plus twice the kill grace; each worker's own exit hook stops its engine with a dump and closes the segment, so the points of a cut job are `stopped` and resume exactly. Give a sweep job's early signal at least that long before its time limit. A driver killed outright leaves its points `running`. On the host that ran them they are continued once their processes are gone; from another host the re-entry is refused before a worker starts until `confirm_segment_ended` has closed each record (`<sweep_dir>/<point id>/run`; see `resume_run` in section 7).

**Arms.** `[sweep.arms.<name>]` tables bundle overrides that change how the same initial conditions are integrated, the arms of the calibration programme: numerical keys, the build, the thread count, a perturbed twin, a restart-chained arm. Their keys are quoted dotted keys addressing the merger TOML (`"merger.…"`) or the point's pipeline TOML (`"pipeline.…"`, applied after the sweep's own overrides; `install.install_dir` and `simulation.input_file` resolve against the base pipeline file's directory like its own paths). The seed and the grid axes may not be set by an arm, nor any merger key the generator reads (an arm may set `merger.nbody6.*`, `merger.stellar.*`, `merger.mbh.*`, the output intervals `merger.output.tcrit`, `dtadj`, `deltat` and their `_myr` forms, and the twin keys; every other `merger.…` key would change the initial conditions the arms share), nor the structural pipeline keys `simulation.runs_dir`, `merger.config_file` and `merger.enabled`. The arms form the outermost axis (point ids `<index>_arm=<name>_…_seed=<seed>`), every arm runs every grid point and seed, the index and the summary carry the `arm` column, and an arm's points are generated from the same seed as the other arms', so their `dat.10` coincide bit for bit (recorded as `meta.dat10_sha256` in `merger_ic.toml`) and the arms are paired.

```toml
[sweep.arms.base]                              # an empty arm: the base configuration

[sweep.arms.twin]                              # chaos floor: one body displaced by 1e-10
"merger.output.twin_amplitude" = 1e-10

[sweep.arms.avx]                               # FP64 CPU build against the CUDA build
"pipeline.build.enable_gpu" = false
"pipeline.install.install_dir" = "../../backend/Nbody6PPGPU-beijing"

[sweep.arms.chained]                           # restart-chained: three segments per run
"pipeline.simulation.wall_budget" = 1200.0
```

A point whose configuration has `build.enable_gpu = false` takes no device slot. With `max_segments = k` in `[sweep]` a point stopped by its wall budget, with progress and a worker that exited cleanly, is launched again at once ([`Nbody6Dynamics.continue_sweep_point`](@ref), a resume from its stop dump) until it completes or its record holds `k` segments, which makes a restart-chained arm a sweep like the others; the default `1` leaves a stopped point to the next entry.

**Paired comparison.** `paired_comparison(sweep_dir; reference = "base")` is the calibration table of a sweep with arms: for every grid point, observable (`r10`, `r50`, `r90`, `energy`, `n_stars`, `n_pairs`) and arm, the points are paired with the reference arm's points of the same seed (identical initial conditions, verified by `meta.dat10_sha256` except for twin points), the difference of the two series is averaged over the window from `t_settle_myr` to the end of their common interval, and the seeds are the samples: the arm's shift with its standard error and (1 − 2α) interval, the equivalence test against a margin (two one-sided t tests) and the difference test, both with Holm's correction over the table, and a verdict (`equivalent`, `different`, `inconclusive`). The chaos floor is the standard deviation over seeds of the twin arm's window-mean difference; the default margin is twice that floor, else 1 % of the reference value, and `margins` sets `("chaos", κ)`, `("relative", f)` or `("absolute", ε)` per observable. An arm is accepted only by a significant equivalence test; the absence of a significant difference does not accept it, and with few seeds the verdict stays `inconclusive`. `write_paired_comparison` writes the table as CSV.

**Block collector.** A block of runs submitted as independent chains has no sweep directory; its members are a run list, a vector of named tuples `(; arm, seed, run_dir)` with an optional `grid` text (runs of different grid points are never paired). `block_runs(ledger_csv, runs_root; block = "A")` reads the rows of a campaign ledger (columns `block`, `arm`, `seed`, `run_id`, `status`; the selected statuses default to `completed`) and resolves every `run_id` to `runs_root/run_id`, refusing a missing directory; `sweep_runs(sweep_dir)` gives the completed points of a sweep in the same form. `block_comparison(runs; reference, observables, t_settle_myr, margins, α)` is the table of `paired_comparison` over such a list, with the same pairing rules, statistics and columns (the run list of a sweep gives the sweep's rows exactly), and `block_ensembles(runs)` the percentile ensembles of `ensemble_statistics` per arm, grid point and observable. `write_block_tables(out_dir, runs)` writes `block_comparison.csv`, `block_ensembles.csv` (long form, `write_block_ensembles`) and the member sidecar `block_members.csv`, keeping existing files as `#k` backups. The collector reads `output/lagr.7`, the engine's stdout capture and `output/merger_ic.toml` of each run, never dumps or snapshots.

**Calibration report.** `paired_difference_series(sweep_dir)` (or a run list) gives, per grid point, observable and arm, the mean paired difference arm − reference over the seeds with its standard error on `n_grid` nodes of the interval all pairs cover, the settling interval included: the time-resolved counterpart of the window-mean shift. `plot_paired_differences(series, rows, cfg; observable)` draws it, mean and ±SE band per arm, over the margin ±ε of the table as a grey band, a dashed zero line and the shaded interval before `t_settle_myr`; arms whose difference vanishes at every node are named in the annotation. `plot_paired_shifts(rows, cfg; observable)` is the forest plot of the table: per arm the window-mean shift with its (1 − 2α) interval against ±ε, the verdict encoded by marker shape and colour (circle, green: `equivalent`; diamond, vermillion: `different`; square, grey: `inconclusive`) and the Holm-adjusted p-value of the equivalence test on the right-hand axis. `calibration_figures(rows, series, cfg)` draws both for every observable with one colour per arm. `write_calibration_table(path, rows; α)` writes the table as a booktabs LaTeX `tabular` (observable, arm, n, shift ± SE, the (1 − 2α) interval, margin, verdict; the standard error to two significant digits and the shift and interval to the same decimal place, the shift to three significant digits at most, powers of ten factored out), for `\input` into a manuscript with `\usepackage{booktabs}`.

A sweep without `[sweep.grid]` is a seed ensemble of the base merger configuration (points `001_seed=11`, …). Whenever a sweep has more than one seed, `sweep_ensembles` groups the completed points by grid values and `ensemble_statistics` interpolates every member's series onto a common time grid (the interval covered by all members) and takes the median and the central 68 % and 95 % intervals per node (type-7 quantiles). `plot_sweep_ensemble` draws the median line with the two bands for `:lagrangian`, `:energy`, `:n_stars` or `:n_pairs`, one colour per value of the chosen axis with the other axes held at `fixed` values (their first value by default, annotated); `sweep_figures` adds the Lagrangian-radius and energy-error ensembles automatically.

With `controls = true` every point gets a companion `<index>_…_control` whose merger TOML is the isolated equivalent of the point's configuration (`control_merger_dict`): one cluster at rest with the summed `N`, the `N`-weighted mean half-mass radius, the merger's expected total mass, and cluster 1's model, IMF and binary population (clusters of different mean stellar mass need a total mass stated in cluster 1, `mass_total` or `imf.target_mass`, or equal masses; otherwise the control is refused), with the `nbody6`, `stellar` and `tidal` sections kept verbatim; intervals given in Myr (`tcrit_myr`, `dtadj_myr`, `deltat_myr`, `dtplot_myr`) carry over unchanged, and intervals given in N-body units (`tcrit`, `dtadj`, `deltat`, `dtplot`) are multiplied by `(RBAR_est / r_h,control)^{3/2}` so the control spans about the merger's physical time. The index and summary carry `kind` and `control_of`; the comparison and ensemble figures use the merger points only, and `plot_control_comparison` draws every merger (solid) against its control (dashed). `write_control_merger_config` derives a control file from any merger TOML outside a sweep; the control is a single-mode configuration (`orbit_mode = "single"`). The control is not truncated (single mode ignores `truncate_jacobi`), whereas the clusters of the merger are cut at their Roche lobes by default: the control then holds the stars the merger loses at its start, 25 to 35 % more in the showcase sweep (995–999 bodies against 737–802 per merger). Compare the two with this difference in mind, or give the merger `truncate_jacobi = false`.

**N ladder.** `n_ladder(base_merger, output_dir; n_total, seeds, sweep)` writes the rungs of a ladder in `N` at fixed mass, size and orbit: per rung a merger TOML `<name>_n<N>.toml`, the base with the cluster sizes replaced (several clusters split `n_total` exactly in the base's ratio), and a sweep TOML `<name>_n<N>_sweep.toml`, the seed ensemble of that rung with the `[sweep]` keys of `sweep` (relative paths resolve against `output_dir`; arms are allowed), so the ensembles may differ in size along the ladder. The base gives its equal-mass bodies by the cluster mass (`imf = "equal"` with `mass_total`, or `target_mass` in the structured table), so the body mass is `M/N` on every rung while the cluster masses, half-mass radii, profiles and the orbit stay those of the base in physical units. The following are refused, each because the rungs would differ in more than `N`: a body mass given as `particle_mass`, any other IMF, stellar evolution (`kz19 ≠ 0`), primordial binaries, a seeded IMBH and the complex mode; explicit `rs0`, `rmin` and `dtmin` are kept on every rung with a warning. The N-body units then agree between rungs up to sampling: `RBAR` is the realised half-mass radius of the configuration. For a single cluster it equals the input `r_h`; for clusters on an orbit it depends on the realisation and scatters by about `0.7 N^{−1/2}` (relative; two Plummer spheres of mass ratio 3 at an apocentre of ten half-mass radii, 20 seeds), and `T* ∝ RBAR^{3/2}` with it, so an interval in N-body units spans the same physical time to that accuracy. Observables that coincide between rungs in `t/t_cr` are collisionless, those that coincide in `t/t_rh` collisional.

Block B of the validation campaign's V3 (`input_files/campaign/validation/v3_b/`) is such a ladder: an isolated King `W0 = 6` cluster, `M = 10⁵` M☉, `r_h = 1` pc, no stellar evolution, escapers kept, 50 N-body units, rungs from 2.5×10⁴ to 8×10⁵ with 8, 4, 4, 2, 1 and 1 seeds, each seed in a base and a twin arm (`twin_amplitude = 1e-10`). Its rung files are the output of the following call in that folder, which `test/test_n_ladder.jl` repeats and compares:

```julia
n_ladder(
    "v3_b_king.toml",
    ".";
    n_total = [25_000, 50_000, 100_000, 200_000, 400_000, 800_000],
    seeds = [3211:3218, 3221:3224, 3231:3234, 3241:3242, [3251], [3261]],
    sweep = Dict{String,Any}(
        "pipeline_config" => "v3_b_pipeline.toml",
        "runs_dir" => "../../../../runs/campaign/v3_b",
        "concurrency" => 8,
        "omp_threads" => 8,
        "poll_interval" => 10.0,
        "devices" => [0, 1],
        "engines_per_device" => 4,
        "arms" => Dict(
            "base" => Dict{String,Any}(),
            "twin" => Dict{String,Any}("merger.output.twin_amplitude" => 1.0e-10),
        ),
    ),
)
```

## 9. Post-processing

### Snapshots (conf.3, Fortran binary)

```julia
snap = read_conf3("path/to/conf.3_0")
snap.header        # SnapshotHeader with AS(1:20) parameters
snap.pos           # 3 × N matrix (Float32)
snap.vel           # 3 × N matrix (Float32)
snap.mass          # N-element vector (Float32)
snap.name          # particle identifiers (Int32)
snap.npairs        # regularised pairs; their components are stars 1:2npairs
snap.pair_name     # names of the pairs' centre-of-mass entries (negative: hierarchy)
Nbody6Dynamics.pair_indices(snap) # [(1, 2), (3, 4), …], one tuple per pair

snaps = read_all_conf3(run_out, "conf.3_*")              # ordered by the time suffix
snaps = read_all_conf3(run_out; threaded = true)         # chunked over Threads.@spawn
snap.rho, snap.phi # local density / potential (empty if unavailable)
Nbody6Dynamics.nparticles(snap)
```

The reader auto-detects the bulk-array format (one record with AS params + all particle arrays) and the legacy per-particle record format (32- or 44-byte records; the extended form carries `rho`/`phi`). Corrupt files are skipped with a warning. The engine writes NTOT = N + NPAIRS entries: the N stars, the components of regularised pair k at positions 2k − 1 and 2k, followed by one centre-of-mass entry per pair carrying the pair's mass. The reader keeps the N stars and drops the centre-of-mass entries, so that sums over a snapshot count every star once; `snap.header.ntot` remains the engine's NTOT. While a chain regularisation is active the engine writes its members with their own mass, position and velocity. Engine tags before `v2026.07.30` wrote the slot of the member that stands for the chain in the engine's arrays under the name 0. That slot holds one member: of the member it belongs to, the members whose own slots come before it and a tight pair that the chain holds as one body, the last in the chain's order; those earlier slots and the components of such a pair are written as massless ghosts. `read_conf3` keeps the star named 0, which is no name. `read_all_conf3` gives it its name back from the nearest snapshots without such a star: the name absent from the snapshot, or that of a massless ghost of it, whose mass there is the mass of the unnamed star (the ghost then takes the absent name when exactly one name is absent, and is left out otherwise); without a match, the one absent name of a snapshot that has no such ghost, for a body whose mass changed in between. A star that no name fits is left out of its snapshot, since the products go by name and a body of unknown name, which can be an IMBH, would enter them as an ordinary star; one log line gives the counts. The data of a member that such a file holds as a ghost are not recoverable; files of `v2026.07.30` and later carry every member under its name. For a hierarchical merger (negative `pair_name`) star 2k − 1 is an inner-binary component and star 2k the outer body, when that is a star, or the other inner component, when the outer body is a pair with a slot of its own. The other members of a merged hierarchy are ghosts in the engine's arrays. The engine from fork tag `v2026.07.32` on restores every member for the snapshot, at any level of the hierarchy, with its own mass, position and velocity in the place of its name; the members of an inner system are placed about its centre of mass with the relative position and velocity they had when the hierarchy formed (the engine does not advance the inner orbits while the hierarchy lasts), and the entry of the slot has the mass of the whole hierarchy. The rest of this paragraph concerns files of earlier engines, which do so for a triple only (its second inner component stands among the single stars). In a quadruple of two pairs the second inner component is written into the slot's second column with its mass, but at the position and velocity of the outer pair's centre of mass and under that pair's centre-of-mass name, while its own name stands on the outer pair's entry; the stars of the outer pair are complete. For a hierarchy of a hierarchy (a quartet of a triple and a star, and everything above it; the slot's name is then not minus the name of its first star) the engine writes masses and no positions, and the masses are not those of the members: the slot's first star carries its inner system or a part of it at that system's centre of mass, the second star keeps its name, that of the outer body of the first level, and carries mass and position of the body that joined last, the other members are written at the ghost coordinate (first coordinate 10⁶ N-body lengths, at rest; shifted by the centre-of-mass correction when `KZ(31) > 0`), most of them with a mass, and a pair among them inconsistently: its stars with a mass at the place and with the velocity the pair had when it was absorbed beside an entry without mass, or massless stars beside an entry that carries the mass of another member. `read_all_conf3` brings such a snapshot to the form the hierarchy has in the engine's arrays. An entry with a mass within 10³ lengths of the ghost coordinate and slower than one N-body velocity unit, and a star of a pair whose entry carries no mass, are read as massless ghosts; the slot's first star is given the mass of its inner system, the mass of the slot's entry less the second star (`pair_mass` of the snapshot holds the masses of the pair entries); a hierarchy that another one has absorbed keeps its name as a ghost and is left as it is. The sum of the masses is then that of the bodies, and the centre of mass of every hierarchy is in place; one log line gives the counts. The data of the single members are not in such a file. A product that follows a body by name has no row for a member that is a ghost; the slot's first star stands for its inner system (an IMBH there has its row, with the mass of that system and `in_hierarchy` set); the name on the slot's second star carries the data of another member (an IMBH under that name counts as absent). `read_conf3` keeps the file as written.

### Snapshot integrals and bound sets

Every energetic quantity of a snapshot uses the exact Newtonian potential, `pair_potential` (``Φ_i = −Σ_j m_j/r_{ij}``, `G = 1`, no softening, Float64), an O(N²) sum over the CPU threads of the session; a subset form gives the potential at given points of given sources, which updates a kept potential when bodies leave or enter a set. The engine's own `phi` column is not used: it is single precision, excludes a regularised component's companion and is zero for the ghosts of hierarchical systems.

Regularised pairs enter the energetics as their centres of mass (`reduce_pairs`, `SystemSet`). With the companion's potential included, a component's internal binding outweighs the energy of the pair's centre of mass, so a hard pair that escapes would otherwise stay bound. The stars of a hierarchical merger (negative `pair_name`) stay single.

`bound_set` selects the self-bound subset by iterative energetic unbinding. A system belongs to the set when ``½|V − v_\mathrm{ref}|² + Φ < 0``, with Φ the potential of the current set and ``v_\mathrm{ref}`` its mass-weighted mean velocity. Every system is tested at every pass, so one removed in an early pass returns when it is bound to the set that the later passes arrive at; the potential is kept for all systems and updated by those that left and entered. A pass removes the unbound members and admits the bound outsiders, both at once only when that lowers the energy `T + W` of the set in its own frame, so the iteration ends, at a set that a further pass leaves unchanged (`status = :converged`: no member with a non-negative energy, no other system with a mass and a negative one). A massless system is never a member and enters neither start velocity: in a snapshot it is a ghost, the entry of a body that the engine integrates inside a merged hierarchy or a chain and keeps at rest 10⁶ lengths away, where the energy test would admit it whenever the cluster moves slower than the escape speed at that distance. The first pass needs a reference velocity from outside the set. Two are tried, the mean velocity of all systems and that of the more strongly bound half by potential; of the two results a converged one is preferred to one at the pass limit and that to a dissolved one; of two with the same status the one of lower energy is taken, and the first when both reach the same set or both dissolve. The first is the frame of a bound pair of clusters and of a small system. The second is not moved by unbound bodies that carry momentum: on a run that keeps its escapers the cluster recoils against them, and after a merger the ejecta do the same, so that an unbinding which starts in the mean velocity of every body and never takes a system back strips bound stars (the routine before 0.14.2 did). A snapshot can hold more than one such set, two self-bound objects for instance; the routine returns the one of lower energy among those its two starts reach, which for two clusters on a bound orbit is the pair. A close pair that is not regularised at the time of the snapshot stays in the set or leaves it as a whole. The criterion holds system by system and bounds the energy of the set only by `T < 2|W|`: a converged set can have `T + W > 0`, as the stars of a progenitor that a merger has spread over the remnant do, and `T` and `W` of the result tell. `bound_max_passes` (per start) and `bound_min_members` end the iteration otherwise (`:pass_limit`, with a warning, or `:dissolved`). The result carries the bound stars, the pass count, the reference velocity and the bound set's `T` and `W`. On a subset of a snapshot (one initial cluster) a pair with one component outside the subset is left out and listed in `excluded`.

```julia
b = bound_set(snap)                      # whole snapshot, pairs reduced
b = bound_set(snap, idx; max_passes = 200)
s = snapshot_integrals(snap)             # SnapshotIntegrals
write_snapshot_integrals("snapshot_integrals.csv", snapshot_integrals(snaps))
```

`snapshot_integrals` gives, per snapshot and in the engine frame: mass, centre of mass and its velocity, linear momentum, angular momentum about the origin and about the centre of mass, the stars' kinetic energy, the kinetic and potential energy of the reduced system (the engine's `EKIN` and `−POT` of the ADJUST line), the internal energy of the regularised pairs (`EBIN`), the potential energy of a linearised external field, `tidal_potential` (``−½ Σ m (T₁x² + T₃z²)`` over the stars, from the field `TIDAL(1:4)` passed as the `tidal` keyword, `diag.tidal` in the pipeline; zero without a field), and the bound set with its mass, energies and angular momentum. `snapshot_integrals.csv` adds `L_removed = L(t₀) − L(t)`, the angular momentum carried off by escapers and stellar mass loss together, and writes the tidal term as `w_tidal` and the Jacobi integral as `e_jacobi = e_total + w_tidal`, equal to `e_total` without an external field. The snapshot positions are single precision, so the internal energy of the tightest pairs is resolved only to a few per cent; the centre-of-mass energetics agree with the engine's double-precision values to the four digits the ADJUST line prints.

**Tidal runs.** `tidal_mode(diag)` classifies the engine's external-field option `KZ(14)` of the options echo (`:none` when the capture lacks the echo). `:none` (0) is an isolated run. `:linearised` (1, 2) is a static field in the rotating frame. An engine built without the `tidal-energy-total` amendment never adds its potential energy to the total ([Source amendments](@ref)): the ADJUST `DE` is then a drift, not an error, `ETIDE` prints as zero, the energy check halts a run with a tight `QE`, and the Jacobi integral `e_jacobi` of the snapshots is the conserved quantity. With the amendment in effect (`source_amendments` of the build record) `ETIDE` is evaluated at every adjustment and `DE` measures the error of the Jacobi integral. Under `:orbit` (3, 5) the engine accumulates the work of the field in `ETIDE` (`regcor_gpu.F`), so its `DE` is an error measure, while the snapshot energies are not comparable with the engine's total; the Milky-Way mode `KZ(14) = 5` needs the fork from `v2026.07-campaign.4` on; `:external` (4) is neither. `engine_energy_valid(mode)` is true for `:none` and `:orbit`, and for `:linearised` with `tidal_energy_amended = true`. The pipeline passes it to `energy_intervals`, so no interval is flagged under a linearised field on a build without the amendment, and logs the mode.

### Estimators and their static test models

The estimators below take a particle set in N-body units (`G = 1`); the remnant diagnostics apply them to the bound set of every snapshot with the thresholds of the `[postprocess]` keys named in each paragraph. Each is checked against a static model whose answer is known (`test/test_static_models.jl`).

**Centre.** `shrinking_sphere_centre(pos, mass)` is the shrinking-sphere iteration of Power et al. (2003, DOI 10.1046/j.1365-8711.2003.05925.x): the centre is the centroid of the current set, the set is reduced by 2.5 % per step (`shrink`) to the particles closest to that centre, and the iteration stops at `n_f = max(min(n_stop, ⌈stop_fraction N⌉), min(n_floor, ⌈N/2⌉))`, that is at 1000 particles or 1 % of the set, whichever is smaller, with a floor of 500 particles or half the set. The centroid is number-weighted by default (`weights = :number`), because with a broad mass spectrum a mass-weighted centre locks onto the few massive stellar remnants instead of the stellar density maximum. The result carries the `centre`, the `radius` of the final set (distance to its farthest particle), `n_final`, and `sigma = radius/√(5 n_eff)`, the per-axis standard error of the centroid of a uniform sphere, with `n_eff = n_final` under number weighting and `(Σm)²/Σm²` under mass weighting. `sigma` is a lower bound on the centre noise: in a flat core the fixed point of the iteration itself wanders by about `sigma (a/R_f)²`, with `a` the scale radius of the core and `R_f` the final radius. The keys are `centre_n_stop`, `centre_stop_fraction`, `centre_n_floor` and `centre_shrink`.

**Core radius.** `core_radius(pos, rho)` returns the density-weighted centre and the core radius `√(Σ ρ_i² |r_i − r_d|² / Σ ρ_i²)` of Casertano & Hut (1985, DOI 10.1086/163589), the definition behind the engine's `RC`. For a Plummer sphere of scale radius `a` it gives `√0.3 a ≈ 0.548 a` with exact densities; with sixth-neighbour number densities the calibration table finds it unbiased from N ≈ 3×10⁴ on and 1–2 % high below, with sixth-neighbour mass densities and a Kroupa spectrum between 2 % low and 6 % high, with three to six times the scatter. The remnant diagnostics evaluate it with two densities of rank `k = density_neighbours`: the mass density, the mass of the `k − 1` nearest neighbours over the sphere reaching the `k`-th (the engine's density column when most of its entries are positive, otherwise `local_density` with `weighting = :mass`), written as `r_core`, and the number density `(k − 1)/(4π r_k³/3)` (`weighting = :number`), written as `r_core_number`. The number variant exists because the mass density of a star carries the masses of its few neighbours: for a Kroupa mass function its noise is about 180 % per star, while the number density, the proxy behind the engine's `XNDBL`, is free of the mass spectrum. `rho_core` is the density-weighted mean `Σρ_i²/Σρ_i` of the local mass densities of the bound members (Casertano & Hut 1985); the engine's density column, `M₅/r₆³` without the factor `4π/3`, is converted to the package's convention `M₅/(4π r₆³/3)`.

**Lagrangian grid.** `lagrangian_grid(pos, mass, centre)` returns the radii enclosing the 18 fractions of the engine's `lagr.7`, either of the mass (`weights = :mass`, `N_eff = (Σm)²/Σm²`) or of the particle count (`weights = :number`, `N_eff = N`). An entry is used only when `f·N_eff ≥ n_min` and `(1 − f)·N_eff ≥ n_min`, i.e. with at least `n_min` (`lagr_n_min`) effective particles on either side of the radius; the others are masked (`masked`, radius `NaN`). The 100 % radius is the maximum order statistic of the radial distribution and is never used. The enclosed fraction is binomial (Giersz & Heggie 1994, DOI 10.1093/mnras/268.1.257), so the noise of a radius is `σ(ln r_f) = [(1 − f)/(f N_eff)]^{1/2} / (d ln M/d ln r)` (`sigma_log`), the slope taken as the central difference between the nearest unmasked neighbouring fractions.

**Profiles.** `radial_profile(pos, vel, mass, centre)` returns a `RadialProfile` on two shell sets out to the radius enclosing 99 % of the mass. The kinematic shells are of equal membership, `max(1, min(nbins, N_used ÷ n_min_sigma))` of them, so that the statistical error is the same in every shell. Each carries its member-median radius `r`, its density `rho`, the radial dispersion `σ_r` and the one-dimensional tangential dispersion per component `σ_t` (`σ_t² = ½⟨|v_t − ⟨v_t⟩|²⟩`), both about the shell's mean flow, the anisotropy `β = 1 − σ_t²/σ_r²`, and the errors `δσ/σ = (2(n − 1))^{−1/2}` (`sigma_err`) and `σ_β = (1 − β)(3/n)^{1/2}` (`beta_err`). The dispersions need `profile_n_min_sigma` members and `β` needs `profile_n_min_beta`; about 300 members give `β` to ±0.1 near isotropy. The logarithmic density shells start from `profile_nbins` log-spaced edges and are merged outward until each holds at least `profile_n_min_density` members, with the mass-weighted mean radius `r_log`, the density `rho_log` and the membership `n_log`. The density and velocity-dispersion figures draw the kinematic shells (`r`, `rho`, `sigma_r`, `sigma_t`, `beta`); the logarithmic shells are not drawn.

**Relaxation and crossing times.** `relaxation_times(pos, vel, mass, centre)` returns the half-mass relaxation time `t_rh = 0.138 N^{1/2} r_h^{3/2} / (m^{1/2} ln γN)` (Spitzer 1987), with `m = M/N`, and, given the core density and the one-dimensional core dispersion, the core relaxation time `t_rc = 0.338 σ_c³/(m ρ_c ln γN)` (Giersz & Heggie 1994, DOI 10.1093/mnras/268.1.257). Both are given for the two factors of `relaxation_gamma`: `γ = 0.11` is calibrated for equal masses (Giersz & Heggie 1994), `γ ≈ 0.02` is adopted for a mass spectrum (Vesperini et al. 2013, DOI 10.1093/mnras/sts434), and neither is calibrated for a Kroupa spectrum with stellar remnants, so the pair brackets the uncertainty. The crossing time is `t_cr = 2 r_h/σ_3D`, with `σ_3D² = Σ m |v − v̄|²/M` about the mass-weighted mean velocity; the energy-based convention `G M^{5/2}/(2|E|)^{3/2}` differs from it by a factor of order unity. `local_relaxation_time(rho, sigma_1d, m_mean, N, gamma)` evaluates the same `0.338` form for a shell of a profile.

**Mass segregation.** `mass_segregation(pos, mass; tracer, n_mst)` compares the Euclidean minimum spanning tree (MST) of a tracer class with those of random sets of the same size. The remnant diagnostics fix the class by identity: the `msr_n_tracer` most massive systems of the first snapshot's bound set (a regularised pair at its centre of mass, so that the edge between its components does not shorten the tracer tree), followed by the names of their members through the run (the inner binary of a stable hierarchy, which the engine stores as a merged pair, still enters as two points), since the most massive stars by present mass change identity as massive stars become remnants. At every snapshot the ratios are evaluated for each `N_MST` of `msr_scan` that the surviving tracers fill, against `msr_n_random` random sets, `msr_n_random_small` for `N_MST ≤ msr_n_small`, drawn with the seed `msr_seed`. Three ratios are reported: `Λ_MSR`, the mean length of the random trees over that of the tracer tree (Allison et al. 2009, DOI 10.1111/j.1365-2966.2009.14508.x); `Λ̃_MSR`, the same with the median edge length, insensitive to single long edges to outlying tracers (Maschberger & Clarke 2011, DOI 10.1111/j.1365-2966.2011.19067.x); and `Γ_MSR`, the ratio of geometric-mean edge lengths (Olczak, Spurzem & Henning 2011, DOI 10.1051/0004-6361/201116902). The headline values are those at `N_MST = 20`, or at the largest `N_MST` when 20 is not part of the scan. Without segregation `Λ_MSR` exceeds unity by more than its error in about one case in six, so a single 1σ excess is no detection; the segregation time is the first snapshot with `Λ_MSR − σ > msr_threshold`.

**Coalescence.** `coalescence_time(snaps, cluster_ranges)` reduces every initial cluster (tag of `cluster_ranges`) at every snapshot to its members in the bound set of the whole system (not to a bound set of the tag alone: after the merger the stars of the smaller cluster are bound to the remnant, not to each other), with the shrinking-sphere density centre of those members and their half-mass radius `r_h` about the centre; a cluster with fewer than 20 such members is absent at that snapshot. Two present clusters are merged when their centres are closer than `min(r_h,i, r_h,j)`, and `n_distinct` counts the connected components of the merged pairs (union–find). The clusters have coalesced at the first snapshot from which a single group of at least two present clusters persists at every later snapshot, so a pericentre passage that separates again does not count (Fellhauer et al. 2002, DOI 10.1023/A:1014597702936). `separation` and `threshold` are the pair-by-snapshot matrices of the centre distances and of `min(r_h,i, r_h,j)`, in the pair order `(1, 2), (1, 3), …, (2, 3), …`. Member centres of mass closer than the sum of the initial RMS radii do not serve as the criterion: the RMS radius of a Plummer sphere diverges logarithmically with the truncation radius, and the member centre of mass follows the stripped debris rather than the cluster. This centre coalescence is kept beside the merger epochs of the next section, which refine it; the pipeline evaluates it once and hands the result to the epochs, the merger tree and the remnant diagnostics.

**Rotation.** `rotation_analysis(pos, vel, mass)` takes the spin axis from the angular momentum `L` of the particles within `2 r_h` of the shrinking-sphere centre, about their own mean velocity, so that loosely bound outer stars and tidal debris do not tilt it. The profile, a `RotationProfile`, uses cylindrical shells of equal membership, `max(1, min(rotation_nbins_max, ⌊N/rotation_n_min⌋))` of them. Each shell carries the mass-weighted mean azimuthal velocity `v_rot`, the one-dimensional dispersion `sigma` about the shell's mean streaming velocity in cylindrical components, the azimuthal dispersion `sigma_phi`, and the debiased amplitude `sign(v̄_φ) [max(v̄_φ² − σ_φ²/n_eff, 0)]^{1/2}` (`v_rot_debiased`) with `n_eff = (Σm)²/Σm²` of the shell, which removes the noise bias of a mass-weighted mean. From the shells follow `λ_R` (Emsellem et al. 2007, DOI 10.1111/j.1365-2966.2007.11752.x) and, with the angular momentum and the energy of the whole set, the Peebles spin `λ_P = |L| |E|^{1/2}/(G M^{5/2})` (Peebles 1969, DOI 10.1086/149876). The sign-flip null reverses the azimuthal velocity of every particle with probability ½ in `rotation_n_null` draws, keeping the shells and `E` and taking `σ` about the reversed streaming, and its rms values are the floors `v_rot_floor`, `lambda_r_floor` and `lambda_peebles_floor` (after Sollima, Baumgardt & Hilker 2019, DOI 10.1093/mnras/stz505); for uncorrelated signs the analytic floor of the Peebles spin of an isotropic Plummer sphere is `λ_P = 0.295/√N_eff`, a guide to the order of magnitude for other models. `v_peak` and `r_peak` fit the rotation curve `V(R) = 2 V_pk (R/R_pk)/(1 + (R/R_pk)²)` of Bianchini et al. (2018, DOI 10.1093/mnras/sty2365) to the shells within `3 r_h`, weighted by membership.

**Shape.** `shape_tensor(pos, centre)` returns one `ShapeShell` per shell, the intrinsic axis ratios from the iterative shape tensor of Zemp et al. (2011, DOI 10.1088/0067-0049/197/2/30) with fixed semi-major axis. The shells are seeded at the radii enclosing 10 %, 50 % and 90 % of the particle count. At each iteration the members are the particles with elliptical radius `(x_a² + x_b²/q² + x_c²/s²)^{1/2}` inside the shell, the unweighted tensor `S = (1/n) Σ x xᵀ` of their positions is diagonalised, and its sorted eigenvalues `a² ≥ b² ≥ c²` give `q = b/a ≥ s = c/a` and the new frame, until both ratios change by less than 10⁻³. The tensor is unweighted because the `r⁻²`-weighted form biases the result towards rounder shapes (Allgood et al. 2006, DOI 10.1111/j.1365-2966.2006.10094.x). A shell with fewer than `shape_n_min_shell` members, or fewer than `shape_n_min_enclosed` particles inside its outer ellipsoid, returns `q = s = NaN`; a spherical sample of `n` members gives `1 − E[c/a] ∝ n^{−1/2}`. `projected_ellipticity(pos, centre, r_h)` gives `ε = 1 − (λ_min/λ_max)^{1/2}` of the 2 × 2 second-moment matrix in the `(x, y)`, `(x, z)` and `(y, z)` projections, within circular apertures at fractions of the half-mass radius (¼, ½ and 1 by default, after Gavagnin et al. 2016, DOI 10.1093/mnras/stw1397). The circular aperture truncates the major axis first, so the ε of an elongated system decreases towards large apertures.

**Segregation and mixing measures.** `aplus(r_tracer, r_reference, r_h)` is the area `A⁺ = ∫ [φ_T(x) − φ_R(x)] dx` between the cumulative radial distributions of a tracer and a reference population in `x = log10(r/r_h)` (Alessandrini et al. 2016, DOI 10.3847/1538-4357/833/2/252, in the `r_h`-normalised form of Lanzoni et al. 2016), positive when the tracer is more concentrated; integrated exactly, it equals `⟨x_R⟩ − ⟨x_T⟩`, and its error is the jackknife standard deviation over the tracer sample. `two_sample_d(x1, x2)` is the two-sample Kolmogorov–Smirnov statistic `D = sup |F₁ − F₂|` with the null floor `0.87[(n₁ + n₂)/(n₁n₂)]^{1/2}`, the asymptotic expectation of `D` for two samples of one distribution: the level an effect size is compared against, not a p-value. `mixing(pos, vel, mass, tags, centre, r_h)` applies both to two tagged populations within `2 r_h`: `A₂⁺` (Dalessandro et al. 2019, DOI 10.3847/2041-8213/ab45f7) and `D` of the radii, of the specific energies when given, and of the specific angular momenta about the mean velocity. Two populations can share a radial profile long before they share an energy distribution, which is why the test extends to the integrals of motion.

**Snapshot binaries.** `local_density(pos, mass; k = 6, weighting)` evaluates the Casertano–Hut density on a k-d tree in O(n log n), the same estimator as the serial O(N²) routine `_local_density`. `snapshot_pairs(pos, vel, mass)` returns `SnapshotPair` records: the candidates are the pairs in which one star is among the `pair_k` nearest neighbours of the other, the bound candidates are joined greedily in ascending specific orbital energy, most bound first, and a pair is accepted when neither star is already paired, so the first pairs accepted are mutually most bound and a star whose most-bound partner was taken can still pair with its next choice. This is one level of the node joining of Bate (2009a, DOI 10.1111/j.1365-2966.2008.14106.x), ordered by energy instead of separation; a triple appears as its inner pair. Two-body boundedness ignores the environment, so `tidal_ok` flags the pairs that satisfy `a(1 + e) < pair_tidal_factor × r_third`, `r_third` being the distance from the pair's centre of mass to the nearest other star. The hardness is `x = E_b/kT` (Heggie 1975, DOI 10.1093/mnras/173.3.729), with `kT = 2K/(3N)` from the kinetic energy `K` of the `N` members of the bound set in the remnant diagnostics. `reconcile_pairs(pairs, snap)` compares the result with the engine's KS pairs. The KS list is the hard-and-close subset of the binary population, since regularisation requires a separation below RMIN, so a census from it alone is biased: it misses the bound pairs wider than RMIN, which for massive primaries are themselves hard.

**Angular-momentum budget and resolved rotation.** `angular_momentum_budget(snaps, bound_sets, units)` follows the internal angular momentum of all stars, about their centre of mass and mean velocity, between consecutive snapshots, by name. The internal angular momentum is invariant under translations and boosts of the frame, so the engine's centre-of-mass corrections after escaper removals do not enter it. The stars absent from a snapshot carry off the difference between the internal angular momentum of the previous snapshot with and without them (`l_removed`), the stars new in a snapshot bring the same difference at that snapshot (`l_added`), and the stars common to both shed, with their mass loss, the difference between their internal angular momentum with the earlier and with the later masses, at either snapshot's phase space and averaged (`l_stellar`). The stars that became remnants in the interval (the engine's `remnant_formation` and `kick_*` events) are left out of that term and carry their own, `l_remnant`, the change of the common set's internal angular momentum they cause (natal kick and mass loss together). The quantity `residual = l_total + l_removed − l_added + l_stellar − l_remnant − l_total(t₁)` then vanishes exactly for removals, mass changes and kicks at fixed phase space of the other stars and otherwise measures the torque of the departing stars on the rest between the last snapshot that holds them and their removal, with the integration drift of an isolated run or the tidal torque of a run in an external field. The residual is judged against `l_scale = Σ m |r − c| |v − v̄|`, the angular-momentum content of the stars, since a configuration with little net rotation has `|l_total|` far below it. The spin axis of every snapshot is the unit angular momentum of the bound set about its centre of mass; `λ_R` and its sign-flip floor (`rotation_analysis` with that axis) are measured inside the Lagrangian radii `r_10`, `r_50`, `r_90` of the bound set and for every initial-mass class (`mass_class_edges`, the class fixed by the mass of a star in the first snapshot where it appears), with the axial angular momentum of every class and its fraction of the bound set's. The time axis is also given in elapsed relaxation times `N_rh = ∫dt/t_rh` (trapezoid over the snapshots, the two `relaxation_gamma` factors), the clock on which an isolated system redistributes its rotation; the budget is the measurement that separates this redistribution from loss through escapers and stellar mass loss. `angular_momentum.csv` carries one row per snapshot.

**Equipartition mass.** `equipartition_fit(mass, vel)` fits the dispersion–mass relation of Bianchini et al. (2016, DOI 10.1093/mnras/stw552), `σ(m) = σ₀ exp(−m/2m_eq)` for `m ≤ m_eq` and `σ₀ e^{−1/2} (m/m_eq)^{−1/2}` above, to the one-dimensional dispersions of `equipartition_bin_width` mass bins holding at least `equipartition_n_min` stars, by weighted least squares on a logarithmic grid of `m_eq` with the amplitude solved at every grid value; the Δχ² = 1 run around the minimum gives the interval, and a minimum at the top of the grid (100 times the heaviest bin) reports `m_eq = Inf`, no equipartition within the range of the sample. `equipartition_series` applies it per snapshot to the bound stars within the half-mass radius of the bound set, restricted to `K* ≤ 9` by the nearest stellar-evolution snapshot when one lies within half the snapshot spacing (`equipartition.csv`).

**Merger tree and progenitor budget.** For a run with initial clusters, `merger_tree(snaps, cluster_ranges; bound_sets, coalescence, epochs)` turns the pairwise density-centre separations and thresholds of `coalescence_time` into a tree under the group rule of `coalescence_time`: a pair is joined from the first snapshot after which its two clusters share a group (a connected component of the pairs within their thresholds) at every later snapshot, so a pericentre passage that separates again does not count and a pair joined through a third cluster counts. The joins are processed in time order with union–find, and every join that connects two groups is a `MergerEvent` with the groups, the separation of the triggering pair, the contact and core-coalescence times of the join, its main progenitor and its mass ratio (see [Quantities before and after the merger](@ref)). `dissolved` records the snapshot after which a cluster is never present again. Until version 0.6 every pair had to stay within its own threshold; for a complete merger the last join now coincides with the centre coalescence. `progenitor_budget(snaps, cluster_ranges, bound_sets)` gives, per snapshot and progenitor, the initial names' mass split exactly into the present mass, the mass removed with the stars that left (at their last mass) and the mass shed by stellar evolution, the bound members and mass inside the global bound set, the half-mass radius of the bound members about their own density centre and its offset from the global centre, and the mixing of the progenitor's bound members against the other bound stars within `2 r_h` of the global centre (`A₂⁺` with its jackknife error, the two-sample D on radius, specific energy when the snapshot carries potentials, and angular momentum, with the null floor), and the progenitor's regime. From the progenitor's core coalescence on the half-mass radius is taken about the centre of the whole bound set and the mixing is evaluated; before it the mixing fields are empty. `merger_tree.csv` lists the events; `progenitor_budget.csv` one row per (snapshot, progenitor), the regime in the last column.

**Binary spans.** `binary_spans(read_binary_events(log); listings, collisions, coalescences, nzero, nbin0, tstar_myr)` follows every pair of component names through its KS regularisations. Consecutive episodes of a pair are one span when the gap between them is at most `span_n_periods` periods of the earlier episode, or a chain holding both components or a stable hierarchy with the pair as inner binary covers it, and no other regularised pair holds one of the components in between (an exchange ends the span). A span is primordial when its names are (2k − 1, 2k) with 2k ≤ 2 NBIN0 and it is regularised at the start, reformed when such a pair forms again; otherwise its origin is an exchange (an EXCHANGE or CHAIN BINARY line leaves it bound and a component was in another pair before) or dynamical, with the sublabel `:gw_capture` or `:capture` when a GR CAPTURE or tidal NEW CAPTURE line falls in its first episode and `:three_body` when it forms at the end of a chain. The end class takes logged ends first (GW merger: a `coll.13` collision of the pair with a GR KSINT COLL or COLL DUE TO GW UNPERT trigger; stellar merger; collision; binary escape; exchange), then the inferred ones (supernova disruption after MDEND KSREG; `:flyby` for a pair opened and closed unbound, a hyperbolic encounter that never was a binary; disruption; unresolved), and `:censored_run_end` for a span open at the end of the log. The spans need the KS event lines of `KZ(10) ≥ 2` (NEW and END KSREG; `binary_physics = "full"` sets it); without them the log holds no episodes. This is the level of the engine's own regularisation: a pair that leaves KS bound and is not regularised again within the join criteria ends as `:unresolved`. `binary_spans.csv` holds one row per span with the elements of its opening and closing records.

**Bound spans.** `bound_pairs(snapshot)` finds the physically bound pairs of a snapshot whatever the engine regularises: the pairs of the greedy joining by specific orbital energy of `snapshot_pairs` (Bate 2009a) whose apocentre perturbation by the four nearest other bodies stays below `bound_gamma_max`, those whose dominant perturber is the bound outer body of a triple stable by the Mardling & Aarseth (2001, DOI 10.1046/j.1365-8711.2001.03974.x) criterion (in the engine's form, `stability.f`), and every KS pair of the snapshot, whose single-precision state cannot resolve a hard pair. `bound_spans(snapshots; nbin0)` follows each pair of names over the snapshots; up to `bound_n_miss` consecutive snapshots in which the pair stays bound but fails the perturbation test are bridged, and formation and end are interval-censored to the snapshot cadence. `bound_spans.csv` has one row per span with its first and last member snapshot, the KS fraction, the elements at both ends and whether the end is a separation.

**Binary census.** `binary_census(binary_spans, bound_spans; nbin0)` joins, per pair, the overlapping or adjacent spans of the two levels — a bound span widened to the snapshots before its first and after its last member — into one `CensusSpan` with the limits and counts of each level; flybys (never bound) are left out. The origin comes from the earlier level (the level-E origin, or primordial for a primordial pair bound at the first snapshot), the end class from the later one (the level-E end class, or `:separated`, `:censored_run_end`, `:unresolved` from level P). With both span stages enabled the pipeline writes `binary_census.csv`.

**Binary population series.** `binary_population_series(snapshots; radius_frame, edges, kstar, q_min, primary_window_msun)` gives, at every snapshot and for both census levels, the binary fractions by systems, `f_b = N_b/(N_s + N_b)` with its binomial error, by stars, `f_⋆`, and by mass, `f_M`. Level `:ks` (E) takes the KS pairs of the snapshot, level `:bound` (P) the pairs of `bound_pairs`, whose stable-triple inner pairs count as binaries and their outer bodies as singles. A merged hierarchy (a KS slot with a negative centre-of-mass name) enters level E as its inner binary, and its outer body as a single or as the pair it is (`n_hierarchies`). In a slot whose members all have their own data (a triple, and every hierarchy of an engine from `v2026.07.32` on) the members are the bodies whose masses sum to that of the slot's entry, the nearest ones when several sets do (in a model with equal masses: the nearest bodies), and the second inner component is the nearest single star among them, or the slot's second star when a pair is nearer; in the other slots it is the massive non-KS star nearest to the first, taken only when it lies no farther from the first than the slot's second star does, and the slot of a hierarchy of a hierarchy has none; a slot without one forms no binary and both its stars are singles. The condition goes by distance and is meant for the quadruple of two pairs of an earlier engine, whose second inner component is not among the singles: it can accept an unrelated star that lies inside the slot. The fractions are given over all radii (bin 0) and per shell about the shrinking-sphere centre, in enclosed mass fraction (`radius_frame = :lagrangian`, default edges 0, 0.1, 0.25, 0.5, 0.75, 0.9, 1) or in `r/r_h` (`:rh`, default 0, 0.5, 1, 2, 4, ∞); `:projected_rh` and `:milone` are the projected frames, and the configuration key `population_frame` takes the same names as strings. With stellar types every row is repeated per class of `STELLAR_CLASSES`: a binary counts in the class of its primary, while `f_⋆` and `f_M` of a class count its members in any binary, whatever the partner. The q-restricted fraction `f_b_q` is the fraction of binaries with q > `population_q_min` among the systems whose single or primary mass lies in the window `population_m1_min`–`population_m1_max` (0.47–0.76 M☉, the window of Milone et al. 2012, DOI 10.1051/0004-6361/201016384, which is set relative to the turn-off of old globular clusters); with stellar types only pairs of two main-sequence stars enter its numerator, as for a photometric binary. The stellar types come from `sev.83` and `bev.82` (`stellar_type_map`), matched to each snapshot by N-body time; when no epoch matches, the latest earlier epoch is taken and the largest lag logged. Bodies without a type, such as the outer body of a merged hierarchy and the body that represents a chain, count under `:all` only; more than 1 % untyped massive stars indicates mismatched epochs and is refused. `binary_population.csv` holds one row per snapshot, level, shell and class.

**Gravitational-wave observables.** The functions take masses in M☉ and semi-major axes in au. `gw_inspiral_time(m1, m2, a, e)` is the coalescence time [yr] of the orbit-averaged quadrupole radiation, `T = T_c (1 − e²)^{7/2} F(e)` with `T_c = 5c⁵a⁴/(256 G³ m₁m₂M)` and the time factor `F` (`gw_time_factor`) by quadrature (Peters 1964, DOI 10.1103/PhysRev.136.B1224); `gw_inspiral_time_mandel` is the fit of Mandel (2021, DOI 10.3847/2515-5172/ac2d35) to it. No post-Newtonian correction is applied: `gw_zwick_factor` returns the 1PN-recalibrated factor `exp(2.5 r_S/p₀)` of Zwick et al. (2020, DOI 10.1093/mnras/staa1314) separately, as a sensitivity measure. `chirp_mass` gives `𝓜 = (m₁m₂)^{3/5}/M^{1/5}` [M☉], `orbital_frequency` the Keplerian `f_orb` [Hz]. `gw_frequency(m1, m2, a, e; definition)` [Hz] has three definitions that coincide at e = 0 and differ by large factors at high e: `:f22`, the dominant quadrupole harmonic `2 f_orb`; `:wen`, the peak harmonic of Wen (2003, DOI 10.1086/378794); and `:peri`, the frequency of a circular orbit of the pericentre radius. `eccentricity_at_frequency(m1, m2, a0, e0, f_ref; definition)` follows the Peters track from the recorded elements to the reference frequency and returns the eccentricity, the semi-major axis and the time to get there, or `NaN` with `above_at_record = true` for a binary already above `f_ref`.

**Core-collapse markers.** `core_collapse_markers(time, r_core, rho_core; window = 5)` returns the index and time of the minimum of the core radius (`t_rc_min`) and of the maximum of the core density (`t_rho_max`), both after a running mean over `window` snapshots. The remnant diagnostics add two markers from the snapshot binary census: the first snapshot with `hardness_max > 10` (`t_first_10kt`) and the first with `hardness_max > 10 f_max` (`t_first_10fmax_kt`). The markers generally fall at different snapshots (Tanikawa, Hut & Makino 2012, DOI 10.1016/j.newast.2011.09.001), so core collapse is reported as this set of times. With primordial binaries the two pair-based markers fire at the first snapshot and carry no information; they are meant for runs that start without pairs.

**Static test models.** Four routines give a model with a known answer for one estimator; the units are those of `sample_plummer` (`G = 1`, total mass 1, lengths in units of the scale radius). `sample_plummer_om(N, a, r_a)` samples the Osipkov–Merritt Plummer sphere (Merritt 1985, DOI 10.1086/113810), with the Plummer density and the anisotropy `β(r) = r²/(r² + r_a²)`; its distribution function is non-negative for all bound orbits only when `r_a ≥ 0.75 a`, smaller values are refused, and `r_a = Inf` is the isotropic model. It tests the anisotropy profile of `radial_profile`. `lynden_bell_flip!(vel, pos, axis, p)` gives the azimuthal velocity about `axis` the positive sign with probability `p` (Lynden-Bell 1960, DOI 10.1093/mnras/120.3.204), which leaves the density and every dispersion unchanged and makes `⟨v_φ⟩ = (2p − 1)⟨|v_φ|⟩` in any shell; `p = ½` is the non-rotating null, and the model tests `rotation_analysis` and its floors. `stretch_positions!(pos, q, s)` scales `y` by `q` and `z` by `s`, a static model with axis ratios `b/a = q` and `c/a = s` (not an equilibrium) that tests `shape_tensor` and `projected_ellipticity`. `rank_masses_by_energy!(mass, energy, S)` gives a random fraction `S` of the particles the largest masses, the most bound of them the largest, the remaining masses going to the other particles in random order (a scheme of its own for the calibration, not the `S` of Šubr, Kroupa & Baumgardt 2008, DOI 10.1111/j.1365-2966.2008.12993.x); `S = 0` is a random permutation, and the model tests `mass_segregation`.

**Calibration table.** `scripts/calibrate_estimators.jl` measures every estimator on six static models (the isotropic Plummer sphere, the Osipkov–Merritt sphere with `r_a = 1.5 a`, the fully prograde Lynden-Bell model, Plummer spheres with independent and with energy-ranked Kroupa masses, and the stretched sphere with `q = 0.8`, `s = 0.6`) over `N = 10³ … 10⁶` with 64 to 4 replicas per point, every realisation seeded by `StableRNG(10⁸ i_model + 100 N + replica)`, so the table regenerates identically anywhere (`julia -t 6 scripts/calibrate_estimators.jl`, about 20 minutes; `--quick` is a schema check that writes into a temporary directory). `assets/calibration/estimators.csv` holds one row per (model, estimator, quantity, N): the known answer (`truth`, `NaN` without one), the `mean` and `scatter` over the replicas, `bias = mean − truth` with `bias_err = scatter/√n_rep`, the mean of the estimator's own error estimate (`reported_error`) and of the analytic noise prediction (`predicted_scatter`); `estimators.toml` records the version, the grid, the replicas and the timings. The table is the reference the validity record of a run reads for the finite-N bias and noise of each estimator. Its first version establishes, among others, that the shrinking-sphere centre scatters by about `0.06 a` at every `N` in a Plummer core (the fixed point of the iteration does not tighten with `N`, so the centroid noise is a lower bound), that the Lagrangian radii carry exactly the binomial noise, that the density of a logarithmic shell at its mass-weighted mean radius is 7–8 % below the model for `N ≥ 10⁴` and 10–15 % below at smaller `N` (a binning effect), that the sign-flip floors of λ_R match the realised null, and that the pair finder reports about 18 spurious soft pairs per snapshot at every `N` and no hard tidally stable one (one in 64 replicas at `N = 10³`).

### Departure of an IMBH from its cluster

`imbh_departure(snaps, name; …)` answers one question for an IMBH found far from its cluster: has it left, or is it on a wide bound orbit. A snapshot gives a verdict only when the IMBH lies beyond `imbh_beyond_factor` half-mass radii of the cluster (ten by default); inside that radius the row is `inside` and carries none.

Beyond the radius the IMBH is taken together with the bodies bound to it: its KS partner, the other members of its hierarchy slot, and every other single star, pair or hierarchy within ``r_\mathrm{lim} = r_\mathrm{body}\,(m_\mathrm{body}/2M_b)^{1/3}`` of it whose two-body energy against it is negative or that lies within eight single-precision spacings of it (``m_\mathrm{body}`` the mass of the IMBH with its KS partner or hierarchy members, ``r_\mathrm{body}`` their distance from the cluster, ``M_b`` the bound mass of the cluster outside it). This group, of mass ``m_G``, has the distance ``r`` and the speed ``v`` relative to the centre of mass and mean velocity of the cluster's bound stars within ten half-mass radii of their density centre. The depth of the cluster's well at the group is bracketed, not estimated. The upper bound ``D`` is the larger of ``(M_o + m_G)/r`` and ``(1 + m_G/M_o) \sum_j m_j/|x_j − x_G|``, taken over every other massive star of the snapshot (mass ``M_o``); the lower bound ``S`` is the smaller of the same two forms taken over the bound stars alone, the first with the bound mass nearer to the centre than the group. A departure is tested against ``D`` and a binding against ``S``, so that stars which are no longer bound to the cluster can only hold a verdict back. The other bodies within its tidal radius ``r_H = r\,(m_G/2M_{bG})^{1/3}`` (the Hill radius without the centrifugal term; ``M_{bG}`` the bound mass outside the group) may carry part of its momentum; they enter as a margin ``w = \sum_u m_u/(m_G + m_u)\,|v_u − v_G|`` on the speed.

A verdict needs two tests to agree. The first uses the velocity of the snapshot: ``½ \max(0, v − w)² > D`` for a departure, ``½ (v + w)² < S`` for a binding. The second uses the displacement speed ``u`` of the group between two consecutive snapshots, relative to the frame stars the two have in common, with a margin ``w_u`` of its own; its speed does not come from the velocities the engine wrote. A binding needs ``½ (u + w_u)² < S`` over the last interval. A departure needs ``½ \max(0, u − w_u)² > D`` with the well of the snapshot before, a distance that grew over three snapshots, and a span of the three shorter than the free-fall time at that distance, since over a longer span a bound body covers the same ground. A row that fails a test or cannot form it is `undetermined`, with the reason:

| Reason | Meaning |
|---|---|
| `no_displacement` | the displacement test could not be formed (start of the series or of the stretch, a gap, a distance that did not grow, a span that is too long) |
| `group_changed` | the group gained or lost a body in the interval |
| `tests_disagree` | the instantaneous and the displacement test give different answers |
| `marginal` | the energy lies between the two bounds of the well |
| `before_coalescence` | the clusters of a merger run have not coalesced; the well of the remnant is not defined yet |
| `external_field` | the run has a tidal field or the static black hole of `[merger.mbh]`, or the class of its field is unknown: an energy against the cluster alone does not decide an escape |

The summary takes the last stretch of rows beyond the radius, bridging a single snapshot without the IMBH or without a usable reference, and gives the last conclusion of the stretch when every later row of it is compatible with that conclusion (the plain energy ``½v² − D`` still positive after a departure, the instantaneous binding still negative after a binding); otherwise `undetermined` with the reason `superseded`. It also holds the time from which the conclusion stands without reversal, the first time of the stretch, the estimate ``t − r/u`` of the time at which the group left the centre (a lower bound when the group moves radially outward and slows), the speed at infinity ``\sqrt{2(½v² − D)}`` of a departure, the number of reversals, and the number of rows of every state and reason. The column `departed` is `true`, `false` or empty: an IMBH that ends inside the radius has an empty cell, not `false`.

Whether an IMBH inside the radius will stay there is another question, which needs its orbit in the potential of the cluster and not an energy at one distance; this test does not answer it.

### Quantities before and after the merger

Before a merger there are several self-gravitating bodies, and the physical quantities are theirs and those of their relative orbit; after it there is one body, and the only meaningful tag-resolved quantities are the distribution of each progenitor's stars inside it (radial ordering, mixing, kinematic memory). The literature treats the merger as a sequence of epochs rather than one time, and [`merger_epochs`](@ref)`(snaps, cluster_ranges, bound_sets, coalescence; settings)` detects three of them on the snapshots, returning a [`MergerEpochs`](@ref):

- **Contact** ([`contact_index`](@ref)): the first snapshot at which the Lagrangian radius at the mass fraction `merger_contact_lagrangian` of either self-bound core exceeds its Roche-lobe radius `R_L(d, q)` [Eggleton1983](@cite), at the separation `d` of the cores' density centres and the ratio `q` of their self-bound masses (the Roche-lobe entry of [Priyatikanto2016](@cite)). The self-bound core of a progenitor is the self-bound subset of its own members.
- **Core coalescence** ([`core_index`](@ref)): the first snapshot from which `δs = Δx/σ_x + Δv/σ_v < merger_core_delta` holds to the end, with `Δx`, `Δv` the offsets of the two most-bound cores and `σ_x`, `σ_v` the position and velocity dispersions of the core of the progenitor with the larger bound mass [Han2018](@cite), [KaramSills2022](@cite). The core is the `merger_core_n` systems of largest binding energy among the progenitor's members in the global bound set, in the potential of those members alone; it follows a shredded secondary to the remnant centre and a trapped satellite to its orbit, which the centre coalescence cannot separate. A join of the merger tree takes the core coalescence of the most massive progenitor of each group.
- **Dissolution** ([`dissolution_index`](@ref)): the first snapshot from which the self-bound mass of a progenitor stays below `merger_dissolved_fraction` of its initial mass (a shredded secondary).

`merger_min_members` members make a subset present. The epochs set a regime ([`regime_label`](@ref)) for every snapshot (`regime`), progenitor (`tag_regime`) and pair (`pair_regime`): `detached` before the contact, `interacting` from the contact to the core coalescence, `coalescing` for `merger_coalescing_tcr` crossing times of the bound set after it, `settled` afterwards; a progenitor past its dissolution before its core coalescence is `dissolved`, and one in contact with progenitors that have coalesced, without having coalesced with them, is a `satellite`. The system is one remnant (`core_index`) from the snapshot on which every present progenitor is coalescing, settled, a satellite or dissolved. A run with one progenitor is one body throughout and `settled` at every snapshot. The centre coalescence of `coalescence_time` is kept as `t_coal`. The pipeline writes `merger_epochs.csv` ([`write_merger_epochs`](@ref); one row per system, merger-tree join, pair and progenitor, with the indices and times of every epoch, the main progenitor and the mass ratio of every join) and `pair_separation.csv` ([`write_pair_separation`](@ref); one row per snapshot and pair).

| Quantity | `detached` | `interacting` | from the core coalescence |
|---|---|---|---|
| Pair separation and merge threshold (`pair_separation.csv`) | valid | flagged | retired (empty); the distance continues as `centre_offset` |
| Initial orbit (`merger_ic.toml`) | labelled initial | — | — |
| Orbital angular momentum and `spin_alignment` | masked | masked | angular momentum of the most-bound cores at the last snapshot before the core coalescence; alignment flagged while `coalescing` |
| Self-referenced structure of a progenitor (centre, Lagrangian radii, `σ_1D`, `Q_vir`, bound fraction) and its profiles | valid | flagged | retired (satellites excepted) |
| Budget masses, counts and removals | valid | valid | valid |
| Budget `r_h`, `centre_offset` | own centre | own centre, flagged | `r_h` about the remnant centre; offset kept |
| Budget mixing `aplus2`, D statistics | masked | masked | valid |
| Remnant `r_core`, `r_core_number`, `rho_core`, `r_half`, rotation, λ, segregation | masked | masked | flagged while `coalescing`, valid from `settled` |
| Collision catalogue tags | valid | valid | valid |
| Validity pericentres and windows | per pair up to its core coalescence | — | mixing stage from the core coalescence |
| Merger-tree events | — | — | carry contact, core coalescence, main progenitor, mass ratio |

"Masked" values are `NaN` in memory and empty cells in the CSV files; "flagged" values are kept and the `regime` column marks them. The rules are applied by `remnant_diagnostics`, `progenitor_budget`, `merger_tree`, `validity_record`, the two CSV files above and, given the epochs (keyword `epochs`), by `cluster_structure`, `per_cluster_virial` and `cluster_profiles`: a progenitor whose regime is `coalescing`, `settled` or `dissolved` is retired there (`NaN`, or no profile), since its stars are bound to the remnant rather than to each other and a per-tag unbinding strips them. `cluster_profiles(…; retired = :remnant)` gives instead the profile of its members in the global bound set about the remnant centre. A run with one progenitor retires nothing. The merger figures take the epochs from the pipeline: the separation figure ends every pair at its core coalescence and continues it as the centre offset against the centre-noise floor, the per-progenitor figures end their series where a progenitor is retired, the final-snapshot profiles of retired progenitors are drawn about the remnant centre, and every time axis marks the contact, the core coalescence and the joins of the merger tree and shades the `interacting` and `coalescing` regimes. Before the core coalescence the bound set holds several bodies: its core radius measures the denser progenitor, its rotation the orbital motion and its segregation the gap between the bodies (Guszejnov et al. 2022, DOI 10.1093/mnras/stac1737), and A₂⁺ and the KS distances measure the separation rather than the mixing. `remnant_diagnostics(…; mask = false)` evaluates every snapshot, for tests of the estimators on a configuration of several bodies. The cost of the epochs is one self-bound subset and one potential of the bound members per progenitor and snapshot, `O(Σ N_i²)`, within the `pair_sum_max_n` limit of the remnant diagnostics.

### Validity record

`validity_record(results, settings)` condenses the products of a post-processed run into what a comparison of runs needs to know before it uses them; the pipeline writes it as `validity.toml` and `validity_snapshots.csv` beside the other products (`validity = true`). The thresholds are configuration keys, fixed before the physical outcomes are looked at, and are recorded in the file. The sections of `validity.toml`:

- `header`: run id, package version, engine commit and source amendments of the build record, calibration version and model (`plummer` for equal masses, `plummer_kroupa` otherwise), tidal mode, initial star count and time span.
- `energy`: per-interval relative energy changes of the ADJUST records (largest, median, the number above `validity_interval_de`), the intervals flagged by `energy_intervals`, the largest energy exchanged with the regularised pairs in one interval on the same scale (`max_abs_d_ebin_rel`; the activity of the pairs, not an error, since the engine's total holds their binding energy), the cumulative `|DETOT|` over the engine's divisor of `DE` at the start, `max(ZKIN, |E|)` with `E = ZKIN − POT` the energy of the reduced system (the engine adds its external-potential terms, which the ADJUST line does not separate) (`cumulative_rel`, against `validity_cumulative_de`; `|ETOT|` would include the binding energy of the pairs, five times the cluster energy in the binary showcase case), the energy-budget residuals, and a `verdict`: `ok`, `flag` (with `reasons`), `unavailable`, or `not_applicable` when the engine's `DE` is not an error measure (a linearised tide without the tidal-energy correction).
- `mass`, `angular_momentum`: the residuals of the mass and angular-momentum budgets (the latter over `l_scale`).
- `bound_set`: how many bound sets converged, hit the pass limit or dissolved.
- `capacity`: the fixed-size engine arrays the run came close to. The SIMD irregular-force library is opened for `N + NBIN0 − NPAIRS + 100` bodies at each start or restart and indexed without a bounds check, so KS pairs beyond `NBIN0 + 100` overrun it: `simd_headroom = 100 − (max NPAIRS − NBIN0)`, NBIN0 from the engine's `&INDATA` echo. The merger table of stable hierarchies holds `MMAX − 1` entries (`MMAX` from `engine_limits` of the build record): `merge_table_headroom`. The `verdict` is `flag` when either is exhausted, with the reasons.
- `cadence`: snapshot spacing against the crossing time of the bound set (Heggie & Mathieu 1986: `t_cr = M^{5/2}/(−2E)^{3/2}`, `2√2` in standard units) and the initial half-mass relaxation time; whether core-collapse markers are resolved (spacing ≤ 0.1 `t_rh`); the time resolution of the coalescence.
- `stages`: the end of violent relaxation (`validity_settle_tcr` crossing times), the pericentres (interior minima of the per-pair density-centre separations of `remnant_diagnostics`, each pair before its own core coalescence), the centre coalescence time with the contact and core-coalescence times of the merger epochs (`coalescence_time_nb`, `t_contact_nb`, `t_core_nb`), and the times from which the remnant is virialised (`|2T/|W| − 1| ≤ validity_virial_tolerance` from then on; the drift of `ln r_10` of `lagr.7` per crossing time and its stationarity are reported beside it, since stellar mass loss and relaxation move the inner radii of a virialised cluster), kinematically relaxed (`λ_R` stationary within the larger of `validity_rate_tolerance` and twice its sign-flip floor) and mixed (`|A₂⁺| ≤ 2σ` for every progenitor, evaluated from the core coalescence on, `not_reached` when the progenitors never form one remnant), each `reached`, `not_reached` or `undetermined`, also in initial relaxation times. A stationary series changes by at most the tolerance over every window of `validity_window_tcr` crossing times. These are single-run proxies of the completion criteria of the literature, which measure stationarity against the seed scatter; the ensemble stage replaces the tolerance by that scatter.
- `calibration`: bias, scatter and error ratio of the tracked estimators (number-density core radius, `ln r` at 10 % and 50 %, `λ_R`, the middle-shell axis ratio, A₂⁺, the centre offset) at the bound star count, interpolated in `log N` in the calibration table, relative to the true value where it is finite and nonzero; `ok` is false where the relative bias exceeds `validity_bias_tolerance`.
- `masks`: the masking rules M1–M7 the estimators apply, with their thresholds.
- `[[epochs]]`: time intervals with a kind and a description: the windows that exclude snapshots from the equilibrium estimators (`violent_relaxation`; `pericentre`, ± `validity_pericentre_tcr` crossing times of the denser progenitor, `2 r_h/σ` with `σ² = 0.4 m/r_h` after Spitzer 1987; `coalescence_phase`, one per pair, from its first pericentre window to its core coalescence, to its last snapshot when it never coalesces, or the whole approach when the snapshots resolve no pericentre, which `cadence.pericentre_resolved` states) and the intervals with a flagged energy change, a mass-budget residual or an unconverged bound set.

`validity_snapshots.csv` has one row per snapshot: bound star count and its effective number `(Σm)²/Σm²`, crossing time, `2T/|W|` (`two_t_over_w`, 1 in virial equilibrium; `q_virial` of `snapshot_integrals.csv` is `T/|W|`), the mass-fraction range a Lagrangian radius resolves (`lagr_n_min / n_eff` to `1 − lagr_n_min / n_eff`), bound-set convergence, whether the snapshot lies in a window, `equilibrium_ok`, and bias, scatter and `ok` of every tracked estimator at the snapshot's bound star count, and last the system `regime` of the merger epochs (empty without epochs). `load_calibration()` reads the shipped table and `calibrated(cal, model, estimator, quantity, n)` interpolates one entry.

```julia
using Random
pos, vel = sample_plummer_om(10_000, 1.0, 1.5; rng = Xoshiro(1))
lynden_bell_flip!(vel, pos, [0.0, 0.0, 1.0], 0.8; rng = Xoshiro(2))
mass = fill(1.0e-4, 10_000)
rot = rotation_analysis(pos, vel, mass)
rot.lambda_r, rot.lambda_r_floor
```

### Diagnostics (stdout)

```julia
diag = read_diagnostics("out1000")
diag.adjust              # Vector{AdjustRecord}: time, Q, ΔE/E, ΔE, ΣΔE, E_tot, N, N_pairs, NMERGE, R_scale
diag.nbin0               # NBIN0 of the &INDATA echo (−1 when absent)
diag.physical_scaling    # Dict with R*, M*, V*, T*, <M>, …

units = extract_scaling(diag)   # → UnitScaling
cum = cumulative_energy_error(diag)       # time_nb, errtot = Σ ΔE/E, detot = Σ ΔE
tot = read_energy_totals("out1000")       # END RUN line: time_nb, errtot, detot (or nothing)
```

Each ADJUST epoch is merged from up to three stdout lines (`ADJUST:`, `RMIN/RSCALE`, `TIME[NB]`); both positional and key-value ADJUST formats are handled, and particle counts are forward-filled across epochs where `TIME[NB]` lines are sparse.

Three energy fields are kept per adjustment. `de_rel` is the engine's `DE`, the energy change of the interval divided by max(T, |E|); `de_abs` is `DELTA`, the same change in N-body energy units; `detot` is `DETOT`, the engine's running sum of those changes, an absolute energy and not a relative error. The running sum of `de_rel` is what the engine calls `ERRTOT` and prints only at `END RUN`; `cumulative_energy_error` rebuilds it per adjustment, and `read_energy_totals` returns the engine's own totals for comparison.

The key-value ADJUST line also prints the energy terms `EKIN`, `POT` and `ETIDE` and the engine's correction channels `EBIN`, `EMERGE`, `ESUB`, `ECOLL`, `EMDOT` and `ECDOT`; `AdjustRecord` keeps them in N-body units (NaN on a positional line). The options echo gives `diag.kz`, the 50 `KZ` values (empty when the capture lacks the echo), and the `TIDAL PARAMETERS` echo gives `diag.tidal`, `TIDAL(1:4)` in N-body units, zeros without a linearised field.

### Engine events

```julia
events = read_engine_events("out1000")     # Vector{EngineEvent}
counters = read_event_counters("event.35") # Vector{EventCounters}
```

`read_engine_events(path)` returns one `EngineEvent` per stamped event line of `out1000`, in file order. The sixteen kinds (`ENGINE_EVENT_KINDS`), the prefix of their line and the engine routine that writes it:

| Kind | Line prefix | Writer |
|------|-------------|--------|
| `:ks_rectification` | `BEG KSRECT TIME[NB]` | `ksrect.f` |
| `:ks_new` | `NEW KSREG` | `ksinit.F` |
| `:ks_new_compact` | `NS/BH BINARY T[NB]` | `ksinit.F` |
| `:ks_new_mdot` | `MDNEW KSREG TIME[NB]` | `mdot.F` |
| `:ks_end_mdot` | `MDEND KSREG TIME[NB]` | `mdot.F` |
| `:remnant_formation` | `WD/NS/BH FORMATION T=` | `mdot.F` |
| `:kick_full` | `FULL VELOCITY KICK:` | `kick.F` |
| `:kick_zero` | `ZERO VELOCITY KICK:` | `kick.F` |
| `:kick_low` | `LOW VELOCITY KICK:` | `kick.F` |
| `:collision` | `<word> COLLISION NSYS` | `cmbody.f` |
| `:merged_star` | `NEW STAR TIME[NB]` | `mix.f` |
| `:coalescence` | `<word> COAL: IQCOLL` | `coal.f` |
| `:escape` | `ESCAPE T,NESC =` | `escape.F` |
| `:supernova_no_remnant` | `MDOT WARNING! SN KW=15` | `mdot.F` |
| `:chain_start` | `NEW CHAIN` | `chain.f` |
| `:chain_end` | `CHTERM:` | `chterm.f` |

Lines without a stamp of their own (`ENFORCED MASS LOSS`, `MIX TYPE CHANGE`, `BINARY COAL`, `BINARY/QUAD/HIARCH ESCAPE`, …) are not read; the stamped line of the same event is. Lines that do not parse (overflowed Fortran fields, glued exponents such as `1.08726-157`) are skipped.

The ADJUST routine evaluates the energy, then removes the escapers, then writes its output, so every line between two ADJUST lines belongs to the interval that ends at the second. `interval` is the index of that record in `diag.adjust`, `line` the line number in the capture; the `ESCAPE` line, printed after the earlier ADJUST line, carries the earlier adjustment's time stamp. The fields each kind carries are tabulated in the docstring of `EngineEvent`; a field the kind does not carry holds `0` (names, counts), `KSTAR_ABSENT` (stellar types) or `NaN` (energy, masses, velocity, and the time of `NEW CHAIN`, which has no stamp). Masses are in M☉, energies in N-body units, velocities in km s⁻¹.

`read_event_counters(path)` reads `event.35`, the engine's counters (`events.f`), into `EventCounters`, one row per output time: the time in Myr, the interaction counters (`ncoll`, `ncoal`, `nroche`, `nce`, `nkick`, …), the energy terms in N-body units (the correction channels and the escaper energies `esesc`, `ebesc`, `emesc`), the most massive body, the stellar-evolution counters, the mass lost by stellar evolution per phase and in total, `zmdot` (M☉, cumulative), and the census of stellar types K* = 0 … 15. The file is absent when stellar evolution is off. The `TIME[Myr]` header row (absent after a restart) and short or unparseable rows are skipped.

### Energy-jump localisation

```julia
a = energy_intervals(diag, events; engine_energy_valid = engine_energy_valid(tidal_mode(diag)))
energy_events_summary(a)
write_energy_intervals("energy_intervals.csv", a)
write_engine_events("engine_events.csv", a.events)
```

`energy_intervals(diag, events; threshold, sigma, engine_energy_valid)` splits the run into its adjustment intervals and returns an `EnergyEventAnalysis` with one `EnergyInterval` per interval `(t_{k−1}, t_k]`, k ≥ 2: the engine's `DE` and `DELTA` of the ADJUST record that ends it, the increments of the six correction channels `EBIN`, `EMERGE`, `ESUB`, `ECOLL`, `EMDOT` and `ECDOT` over the interval (NaN when either end lacks the term), and the counts of the events the log places in it, per kind and in total. An interval is flagged when

```math
|\mathrm{DE}| \ge \max\left(\mathrm{threshold},\; \mathrm{sigma} \times 1.4826 \times \mathrm{MAD}\right),
```

the median absolute deviation taken over the finite `DE` of all intervals of the run; `score` is |DE| over the robust scale 1.4826 × MAD. Each of the two bounds covers a case the other misses: the floor keeps a run whose errors sit at round-off level unflagged, and the robust scale keeps the rule relative to the run's own noise, so a few large jumps neither inflate it nor hide each other. With `engine_energy_valid = false` no interval is flagged (see Tidal runs under [Snapshot integrals and bound sets](@ref)).

Attribution is by co-occurrence: a flagged interval is set against the events and the channel increments it contains. One flagged with neither an event nor a channel increment is an integration error the log does not explain; `energy_events_summary` reports how many there are, together with the number of intervals and of flagged ones, the flagging level, the robust scale, and the event counts of the flagged intervals by kind.

With `[postprocess] energy_events` the pipeline runs the localisation with `threshold = energy_jump_threshold` and `sigma = energy_jump_sigma` and writes two CSV products into the run directory. `energy_intervals.csv` has one row per interval with `index, t_start, t_end, de_rel, de_abs, d_ebin … d_ecdot, score, flagged, n_events` and one `n_<kind>` column per kind; `engine_events.csv` one row per event with the fields of `EngineEvent` (a stellar type the line does not carry and non-finite values as empty cells). Existing files are backed up, never overwritten.

### Mass and energy budgets

```julia
rows = mass_budget(ints, escapers, counters, events, extract_scaling(diag))
mass_budget_summary(rows)
write_mass_budget("mass_budget.csv", rows)
```

`mass_budget(ints, escapers, counters, events, units)` returns one `MassBudgetRow` per snapshot, in N-body mass units: `m_snapshot`, the stars' mass; `m_escaped`, the escapers removed at or before the snapshot time (`esc.11`, binary escapers as their centre of mass); `m_lost_stellar`, the stellar-evolution loss `ZMDOT` of the last `event.35` row at or before it; `m_lost_collision`, the collision and coalescence loss, the `DM` of the `NEW STAR` and `COAL` lines, which the engine takes from the cluster mass but not from `ZMDOT`; `m_engine`, the engine's own total mass after the last escape at or before the snapshot; and `residual = m0 − (m_snapshot + m_escaped + m_lost_stellar + m_lost_collision)` against the first snapshot's mass `m0`, with `residual_rel = residual / m0`. Two orderings in the engine make the identity exact: escapers are removed before the output of the same adjustment, and `event.35` is written before the snapshot of the same output.

The identity misses the mass lost in Roche-lobe overflow and common-envelope evolution (`roche.f`, under `KZ(19) ≥ 3`), which the engine takes from the cluster mass without a stamped line. The counters `nroche` and `nce` of `event.35` locate such steps; in the binary showcase run the loss is 5 × 10⁻⁷ of the mass, at its one common-envelope event. The Myr stamps of `esc.11` and `event.35` are converted with `T*` and the masses with `M*`, so the budget needs the stdout capture; a Myr-stamped record enters a snapshot's budget within a relative `time_tolerance` (default 10⁻⁵), which absorbs the six-digit rounding of the stamps. `mass_budget.csv` has the columns `time_nb, time_myr, n_stars, m_snapshot, m_escaped, m_lost_stellar, m_lost_collision, m_engine, residual, residual_rel`.

```julia
erows = energy_budget(ints, escapers, counters, diag, extract_scaling(diag); bevs = bevs)
energy_budget_summary(erows)
write_energy_budget("energy_budget.csv", erows)
```

`energy_budget(ints, escapers, counters, diag, units; bevs)` returns one `EnergyBudgetRow` per snapshot. The Jacobi integral of the snapshot (`e_snapshot`, the `e_jacobi` of the snapshot integrals), plus the energy the engine subtracted for the removed escapers (`e_escaped`), plus the engine's `ECOLL + EMDOT + ECDOT` (`e_channels`, which under `KZ(14) = 3` and `5` also holds `ETIDE`, the work of the tidal field accumulated along the run, from the last ADJUST record), is the total the engine conserves, `e_total`. With a counters file both come from the last `event.35` row at or before the snapshot, at full precision: the escaper energy is `ESESC + EBESC + EMESC` (`source = counters`). Without one the escaper energy is the sum of `m × EESC` over `esc.11`, which misses the internal energy of escaping pairs, and the channels come from the last ADJUST record at or before the snapshot, whose four printed digits bound the closure once the kick energies exceed the total by orders of magnitude (`source = escapers`, or `none` without either file). `ESUB` and `EMERGE` are not added: chain members and the stars of hierarchies appear in the snapshot with their physical coordinates, so their binding energy is inside the snapshot sums. `e_pairs`, the regularised pairs' internal energy inside `e_snapshot`, is taken from `bev.82` at the snapshot times it covers (`pair_source = bev`, the engine's double-precision elements, converted with `M* V*²`) and from the single-precision snapshot otherwise (`snapshot`, where the tightest pairs are quantised). `residual` is the change of `e_total` since the first snapshot with a finite total and `residual_rel` that change over the cluster energy `max(T, |T + W|)` of that snapshot, the engine's divisor of `DE` without its external-potential terms (the binding energy of the pairs inside `|e_total|` would dilute it); `detot` is the engine's own cumulative energy change `DETOT` at the ADJUST record at the snapshot time, which the residual tracks when the reconstruction is exact. The values of the ADJUST lines (`DETOT`, `ETIDE` under `KZ(14) = 3, 5`, and the channels when there is no `event.35`) hold at the adjustment times only: at a snapshot between two adjustments they are NaN. `energy_budget.csv` has the columns `time_nb, time_myr, e_snapshot, e_pairs, e_escaped, e_channels, e_total, residual, residual_rel, detot, source, pair_source`.

### Lagrangian radii

```julia
lagr = read_lagr("lagr.7")
lagr.time                # time values [NB]
lagr.mass_fractions      # [0.001, 0.003, …, 1.0] (18 standard fractions)
lagr.radii               # n_fractions × n_times matrix
```

Reads the single-row format with `##`/`TIME` headers that the engine writes; a file without such a header is refused.

### Escapers

```julia
escs = read_escapers("esc.11")
escs[1].time_myr         # escape time [Myr]
escs[1].mass_solar       # mass [M☉]
escs[1].velocity_kms     # escape velocity [km/s]
escs[1].stellar_type     # K* type (Hurley codes, see below)
```

The physical-unit quantities are taken from tokens 6–13 of each line (the escape-direction angles in tokens 12–13); lines with fewer than 13 tokens are skipped (the first five columns are NB-unit diagnostics).

### Stellar evolution

```julia
sev = read_stellar_evolution("sev.83_0")
sev.time_myr             # header TPHYS [Myr]
sev.records              # Vector{StellarRecord}
sev.records[1].log_teff
sev.records[1].log_luminosity

sevs = read_all_stellar_evolution(run_out, "sev.83_*")
```

The header time is TPHYS in **Myr** while each data line's first token is TTOT in **NB units**; both clocks are kept (`StellarEvolutionSnapshot.time_myr`, `StellarRecord.time_nb`).

### Regularised binaries

```julia
bev = read_binary_evolution("bev.82_0")
bev.n_pairs                       # header NPAIRS
bev.records[1].eccentricity
bev.records[1].log_period_days    # log10(P / d)
Nbody6Dynamics.semi_major_axis_pc(bev.records[1])

bevs = read_all_binary_evolution(run_out, "bev.82_*")
snaps = read_all_conf3(run_out)
scales = Nbody6Dynamics.binary_scales(bevs, snaps)   # ⟨m⟩, σ and N per epoch from the nearest snapshot
pop = binary_population(bevs; n_stars = scales.n_stars,
                        m_mean = scales.m_mean, sigma_kms = scales.sigma_kms)
pop.n_hard, pop.n_soft, pop.binary_fraction
```

`bev.82` lists the KS-regularised pairs only (32 columns per line, the same header convention as `sev.83`): component indices, names and stellar types, the distance of the centre of mass from the density centre, eccentricity, `log10(P/d)`, `log10(a/R☉)`, and the SSE quantities of both components. Pairs wider than the regularisation distance are absent, so every count derived from it is a lower bound on the bound-pair population. Hardness follows [Heggie1975](@cite): a pair is hard when its binding energy `G m₁ m₂ / (2a)` exceeds `⟨m⟩ σ²`, with the mean system mass and the one-dimensional, mass-weighted dispersion of the systems (singles plus pair centres of mass) taken from the snapshot nearest in time (`hardness_scale`). The pipeline draws `binary_population` (pair counts and hard/soft split above the binary and hard fractions), `binary_period_distribution` (first against last epoch), and `binary_orbital_elements_initial`/`_final` (semi-major axis against eccentricity by hardness class, with the boundary of a pair of mean component-mass product). `scan_output` detects the files and `postprocess_external` reads and plots them like the config-driven pipeline, so run directories produced elsewhere get the same binary diagnostics.

---

## 10. Visualisation

### The figure backend is an extension

Every figure routine (`plot_*`, `animate_*`, `generate_plots`, `sweep_figures`, `remnant_figures`, `publication_theme`) lives in the package extension `Nbody6DynamicsMakieExt`, which Julia loads as soon as a Makie backend is in the session:

```julia
using CairoMakie
using Nbody6Dynamics
```

The package itself declares no plotting dependency. A headless host therefore never fetches or precompiles Cairo, Pango, GLib, HarfBuzz or the font artifacts: initial conditions, engine build, integration, readers, diagnostics, sweeps and benchmarks are all backend-free. The distinction matters on a compute server whose system GLib is older than the artifact one: there the plotting stack is what fails to load, and the numerical work is unaffected by it.

This has the following consequences:

- Without a backend a figure routine has no methods: the call is a `MethodError` whose message names the routine and the remedy (`using CairoMakie`). The orchestration entry points below throw `PlottingUnavailable` before doing any work.
- `run_pipeline` with `[visualization] enabled = true`, `run_merger_pipeline(...; make_plots = true)` and `postprocess_external(...; make_plots = true)` check for the backend **before** doing any work, so a missing backend is detected before an integration is started. Set the flag to `false` for a numerics-only run.
- `plotting_available()` reports whether the extension is loaded.
- The entry scripts under `scripts/` run in their own environment (`scripts/Project.toml`) which carries the backend, so `julia scripts/run_setup.jl config.toml` plots as before. The benchmark environment carries no backend; the figure script `bench/gpu_cells_figures.jl` borrows the scripts environment.
- A sweep worker inherits the driver's environment and loads the backend only if the driver has one, so sweeps behave like the session that launched them.

Every figure routine draws inside `with_theme(publication_theme())`: the session's theme is neither needed nor changed, and `publication_theme()` returns the theme as a value for scoping your own Makie code the same way. The theme is built at call time so that its Computer Modern faces come from MathTeXEngine's live registry: a face captured while the package precompiles carries a null FreeType pointer, and Makie would then render every plain-text label in its default sans font without warning.

### Theme rules

- **No plot titles** — contextual information (time, projection label, orbit parameters) is placed as in-axis annotations at the top-left corner
- **No minor ticks**; major ticks face inward; fully boxed axes
- **Grid**: dashed grey at very low opacity, on *line plots only*. Dense scatter plots (cluster projections, HR diagrams) disable the grid locally
- **Fonts**: Computer Modern (NewComputerModern, bundled with MathTeXEngine) for text and math
- **Never-overwrite policy**: before saving, any existing file at the target path is moved to the first free `name#k.ext` sibling (DrWatson-`safesave` style); this applies to plots, animations, `dat.10`, `merger.inp`, and metadata files alike
- Legends appear only when ≥ 2 items are plotted; axis limits snap to nice round values with a visual buffer

Multi-panel montages (`snapshot_evolution_*`, `hr_evolution`) are one column wide like every other figure: the panels share the preset width (a shared colorbar column is taken from the panel area), use three ticks per axis, keep a data-free band above the data for the in-axis time annotation (a surface-density map fills its panel and carries the annotation in white in its top-right corner, clear of the tick marks), and scale their markers with the panel width; inner tick labels are hidden and the panel gap is compact unless the adaptive zoom shows every panel's ticks. A three-column grid at the `single` preset has 25 mm panels, so `double` is the preset for montages placed in a manuscript.

### Plot inventory

Static plots take the extension from `visualization.format`; animations are always `.gif`.

| Function | Description | Output files |
|----------|-------------|--------------|
| `plot_snapshot(snap, vis)` | Scatter projections, viridis mass colouring `log₁₀(m/M_tot)`, or the projected surface mass density `log₁₀ Σ` [M☉ pc⁻²] (inferno) under `snapshot_render` | `snapshot_final_{xy,xz,yz}` |
| `plot_snapshot_evolution(snaps, vis)` | Up to 6 panels, shared colorbar; adaptive per-panel zoom when extents vary by more than `1/zoom_frac`; surface-density panels on one colour scale, their extent that of `density_mass_frac` of the mass | `snapshot_evolution_{xy,xz,yz}` |
| `plot_energy(diag, vis)` | Two panels: log `\|ΔE/E\|` and virial ratio with `Q = 0.5` reference | `energy` |
| `plot_particle_count(diag, vis)` | Two panels: bound N and KS pairs, integer ticks | `particle_count` |
| `plot_lagrangian(lagr, vis)` | Selected mass-fraction radii vs time, log y | `lagrangian_radii` |
| `plot_cluster_separation(snaps, ranges, vis; coalescence, epochs, settings)` | Pairwise density-centre separations of the initial clusters (merger runs) with the coalescence threshold, each pair ending at its core coalescence and continued as the centre offset against the centre-noise floor; contact, core coalescence and every merger-tree join marked, `interacting` and `coalescing` regimes shaded; per-pair lines for ≤ 5 clusters, min/max/mean envelope with the surviving-cluster staircase otherwise. The epochs are evaluated with `settings` when not given | `merger_cluster_separation` |
| `plot_cluster_virial(snaps, ranges, vis; epochs)` | Internal virial ratio `Q_i(t)` of each initial cluster from its bound members (COM-subtracted, self-gravity only), `Q = 0.5` reference; log axis when `max(Q) > q_log_threshold`; with `epochs` each curve ends where its cluster is retired and the regimes are shaded | `merger_cluster_virial` |
| `plot_cluster_structure(snaps, ranges, vis; epochs, settings)` | Two panels: bound half-mass radius per cluster with the engine's global `r₅₀` overlaid, and bound mass fraction; with `epochs` the curves end where a cluster is retired and the regimes are shaded | `merger_cluster_structure` |
| `plot_density_profiles(snap, ranges, vis; specs, epochs, settings)` | Density profiles of each cluster about its own centre (log–log) with the generating King/Plummer model dashed and a `ρ/ρ_model` ratio strip with unity guide; a cluster retired at `snap` is drawn about the remnant centre without a model, and named in an annotation | `merger_density_profiles_{initial,final}` |
| `plot_velocity_dispersion(snap, ranges, vis; epochs, settings)` | Radial (solid) and tangential (dashed) velocity dispersion profiles per cluster, and the anisotropy `β(r)` with the isotropic guide; retired clusters about the remnant centre, as in the density profiles | `merger_velocity_dispersion` |
| `plot_remnant_structure(diag, vis)` | Core and half-mass radii of the bound remnant against time above the ratio `r_h/r_c`, from the core coalescence on; contact, core and centre coalescence marked, regimes shaded | `remnant_structure` |
| `plot_remnant_rotation(diag, vis)` | Two panels sharing the time axis: the ordered-motion parameter `λ_R` with the Peebles spin `λ_P` on a twin axis, and the alignment `cos θ` of the spin axis with the orbital angular momentum of the most-bound cores at the last snapshot before the core coalescence; contact, core and centre coalescence marked, regimes shaded | `remnant_rotation` |
| `plot_rotation_profile(profile, vis; rbar, lambda_r)` | `v_rot/σ` against cylindrical radius in the shells of the last analysed snapshot | `remnant_rotation_profile` |
| `plot_mass_segregation_evolution(diag, vis)` | `Λ_MSR` with its error band against time above the half-mass radius ratio of the massive subset; threshold, contact, core and centre coalescence and segregation time marked, regimes shaded | `remnant_mass_segregation` |
| `plot_hr(sevs, vis; epoch, bevs)` | HR diagram of one epoch coloured by stellar class, single stars and members of KS pairs (open markers) together, above a census strip of the stars per class against time with the epoch marked. Legend and axes are those of the whole run, so the figures of different epochs match; neutron stars and black holes are counted in the strip and never drawn on the plane | `hr_diagram_{early,mid,final}` |
| `plot_hr_evolution(sevs, vis; bevs)` | The same layout with up to 6 evenly spaced epochs on shared axes under one legend; the strip marks the panel epochs and shows the classes that fall between them | `hr_evolution` |
| `plot_escapers(escs, vis)` | Two panels: cumulative escaped mass step curve with totals annotation, and escape velocity vs time (log y) split into luminous / compact-remnant classes | `escapers` |
| `plot_escape_anisotropy(escs, vis)` | Sky projection of the escapers' positions at removal, azimuth φ ∈ [0°, 360°) and elevation θ ∈ [-90°, 90°], by stellar class | `escape_anisotropy` |
| `plot_mass_segregation(sev, vis)` | Distance from density centre RI vs stellar mass, log–log, epoch annotated | `mass_segregation` |
| `plot_evolutionary_clock(sev, vis)` | Histogram of the MS age fraction t/T_MS (K* ≤ 1), turnoff boundary and past-turnoff fraction annotated | `evolutionary_clock` |
| `plot_core_mass(sevs, vis)` | Core mass MC vs total mass for evolved stars (K* ≥ 2) at the last epoch, MC = M identity guide | `core_mass_growth` |
| `plot_binary_population(pop, vis)` | Two panels sharing the time axis: regularised pair counts (total and, when classified, hard and soft) above the binary fraction and the hard fraction in per cent; net change of the pair count annotated | `binary_population` |
| `plot_binary_orbital_elements(bev, vis; m_mean, sigma_kms)` | Semi-major axis [au] against eccentricity of every regularised pair at one epoch; with a hard/soft scale the pairs are classed by the Heggie criterion, the class fractions annotated and the boundary of a pair of mean component-mass product marked | `binary_orbital_elements_initial`, `binary_orbital_elements_final` |
| `plot_binary_period_distribution(bevs, vis)` | Histogram of `log₁₀(P/d)` of the regularised pairs at the first epoch (filled) and the last (dashed outline), pair counts annotated | `binary_period_distribution` |
| `plot_merger_ic(result, vis)` | IC diagnostics: projections, 3-panel overview, velocity quiver by cluster, IMF histogram with Kroupa reference slopes, per-cluster radial density | `merger_ic_{xy,xz,yz}`, `merger_ic_overview`, `merger_ic_velocity`, `merger_ic_imf`, `merger_ic_density` |
| `animate_cluster(snaps, vis)` | Animated scatter or surface density per projection, global or adaptive limits, one colour scale for all frames | `cluster_evolution_{xy,xz,yz}.gif` |
| `animate_lagrangian(lagr, vis)` | Progressive line draw with ghost background and time cursor | `lagrangian_anim.gif` |
| `animate_hr(sevs, vis; bevs)` | Animated HR diagram in the layout of `plot_hr`: fixed legend and axes, the epoch guide moving along the census strip | `hr_evolution_anim.gif` |
| `plot_telemetry(samples, vis)` | Run telemetry against wall-clock time: cores busy with the host load average on a twin axis, resident memory (RSS, high-water mark), GPU utilisation when sampled; the means and the peak RSS are legend entries. Drawn for every run directory that holds the sampler's `telemetry*.csv` (`read_run_telemetry` concatenates the segments of restarted runs) | `telemetry` |
| `plot_sweep_lagrangian(sweep_dir, vis)` | Lagrangian radius of one mass fraction against physical time for every completed sweep point, coloured by the value of one grid axis; seeds share the colour | `sweep_lagrangian` |
| `plot_sweep_energy(sweep_dir, vis)` | `\|ΔE/E\|` per adjustment against physical time for every completed point, log axis, coloured by the value of one grid axis | `sweep_energy` |
| `plot_sweep_ensemble(sweep_dir, vis; quantity)` | Median with the central 68 % and 95 % bands over the seeds of each grid point for `:lagrangian`, `:energy`, `:n_stars` or `:n_pairs`, coloured by one axis with the others held at annotated fixed values | `ensemble_<quantity>` |
| `plot_control_comparison(sweep_dir, vis; quantity)` | Every completed merger point (solid) against its isolated control (dashed), coloured by the point's value of one grid axis; seeds share the colour | `control_<quantity>` |

The merger plots are generated automatically by `generate_plots`/`postprocess_external` when `merger_ic.toml` or `merger_summary.txt` is found next to the snapshots; the cluster index ranges come from `merger_cluster_ranges` (the recorded `cluster_blocks`, or the summary of an older run), and the merger epochs from the pipeline's results (`:merger_epochs`, `:coalescence`), or are evaluated once by the dispatcher with the `[postprocess]` settings for results without them. `plot_merger_ic` runs whenever a merger IC was generated in the same pipeline invocation (or can be re-run later via `load_merger_ic_result`).

### Customising plots

All plot functions accept a `VisualizationConfig` and a `filename` keyword:

```julia
vis = VisualizationConfig(format = "pdf", dpi = 600, column = "double",
                          output_dir = "my_plots", style = Nbody6Dynamics.PlotStyle())
plot_snapshot(snap, vis; filename = "cluster_final")
```

---

## 11. Using the Julia API Directly

```julia
using Nbody6Dynamics

cfg = load_config("config.toml")

run_out = "runs/run_20260325_143022_a1f3/output"
snap = read_conf3(joinpath(run_out, "conf.3_0"))
diag = read_diagnostics(joinpath(run_out, "out1000"))
lagr = read_lagr(joinpath(run_out, "lagr.7"))
escs = read_escapers(joinpath(run_out, "esc.11"))
sevs = read_all_stellar_evolution(run_out)

units = extract_scaling(diag)
pos_pc = snap.pos .* units.rbar          # positions in parsecs

plot_hr(sevs[end], cfg.visualization; filename = "my_hr")

# Full post-processing for a specific run
run_dir = "runs/run_20260325_143022_a1f3"
results = postprocess(cfg; run_dir)
generate_plots(results, cfg; run_dir)
```

### Key exported types

| Type | Description |
|------|-------------|
| `Nbody6Config` | Top-level config (install, build, simulation, postprocess, visualization, merger) |
| `Snapshot` / `SnapshotHeader` | Particle data from conf.3 + AS(1:20) header |
| `DiagnosticsData` / `AdjustRecord` | Parsed ADJUST records + physical scaling |
| `EngineEvent` | One stamped event line of out1000 with its adjustment interval |
| `EventCounters` | One row of event.35: engine counters, energy terms, stellar mass loss, type census |
| `EnergyEventAnalysis` | Adjustment intervals with energy changes, channel increments, event counts and flags |
| `MassBudgetRow` | Mass budget of one snapshot: escapers, stellar-evolution and collision losses, residual |
| `EnergyBudgetRow` | Energy budget of one snapshot: Jacobi integral, escaper energy, engine corrections, residual |
| `LagrangianData` | Lagrangian radii evolution |
| `EscaperRecord` | Single escaper event |
| `StellarRecord` / `StellarEvolutionSnapshot` | Stellar evolution data from one sev.83 file |
| `BinaryRecord` / `BinaryEvolutionSnapshot` | Regularised binaries from one bev.82 file |
| `BinaryPopulation` | Pair counts, hard/soft split and binary fraction against time |
| `RemnantDiagnostics` | Bound-remnant core radius, rotation, mass segregation and coalescence time against snapshots |
| `RadialProfile` | Equal-membership kinematic shells and logarithmic density shells of one particle set about a centre |
| `RotationProfile` | Rotation in equal-membership cylindrical shells: `v_rot`, dispersions, debiased amplitude, sign-flip floor |
| `ShapeShell` | Axis ratios `q = b/a`, `s = c/a` and principal axes of one ellipsoidal shell |
| `SnapshotPair` | Bound pair found among the stars of a snapshot, with its orbital elements, hardness and tidal flag |
| `BinaryEventLog` | Binary, few-body and GW records of one stdout capture, from `read_binary_events` |
| `KSEvent` | One KS regularisation line (NEW/END KSREG, NS/BH BINARY) with the pair's elements |
| `BinarySpan` | Engine-regularised binary: KS episodes of one pair joined, with origin and end class |
| `BoundSpan` | Physically bound pair over the snapshots, with interval-censored formation and end |
| `CensusSpan` | Union of the overlapping level-E and level-P spans of one pair |
| `BinaryPopulationRow` | Binary fractions of one snapshot, census level, radial shell and stellar class |
| `UnitScaling` | Physical unit conversion factors |
| `MergerConfig` / `MergerICResult` | Merger IC specification and structured result |
| `SegregationSpec` | Primordial mass segregation of a cluster (method, degree S, `max_points`) |
| `MassiveBinarySpec` | Sana et al. (2012) branch of the primordial binaries for massive primaries, with the Roche guard |
| `ComplexSpec` | Cluster complex: member mass function, size–mass relation, centre distribution, virial ratio, controls |
| `OutputScan` | Result of `scan_output` on an external directory |

---

## 12. Output File Reference

Files produced by the Nbody6++ simulation and read by this package:

| File | Description | Reader |
|------|-------------|--------|
| `conf.3_*` | Particle snapshots (Fortran binary) | `read_conf3` / `read_all_conf3` |
| `out1000` | Simulation stdout (ADJUST lines, scaling, options and tidal echoes, event lines) | `read_diagnostics` / `read_engine_events` |
| `err1000` | Simulation stderr | — |
| `lagr.7` | Lagrangian radii (ASCII) | `read_lagr` |
| `esc.11` | Escaper events (ASCII) | `read_escapers` |
| `event.35` | Event counters per output time (ASCII; stellar evolution on) | `read_event_counters` |
| `sev.83_*` | Single-star evolution snapshots (ASCII) | `read_stellar_evolution` |
| `bev.82_*` | Regularised-binary snapshots (ASCII) | `read_binary_evolution` |
| `out1000` (binary lines) | KS episodes, chains and other few-body regularisations, hierarchies, exchanges, gravitational-wave decay and mergers, escapes of binaries, mass-loss terminations, tidal circularisation, Roche-lobe overflow | `read_binary_events` |
| `bdat.9_*`, `bwdat.19_*` | KS pairs and wide pairs at each output (`KZ(8) ≥ 2`) | `read_ks_pair_listing`, `read_wide_pair_listing` (and `read_all_…`) |
| `merger.84`, `hiarch.12` | Stable hierarchies at each output; their begin and end records (`KZ(18)`) | `read_hierarchy_listing`, `read_hierarchy_log` |
| `coll.13`, `coal.24`, `cmbody.26` | Collisions, coalescences (common envelope, Roche), CMBODY coalescences | `read_collision_log`, `read_coalescence_log`, `read_cmbody_log` |
| `binev.17`, `degen.4`, `hbin.39` | Binary-evolution stages, degenerate binaries (`KZ(9)`), the hardest binary | `read_binary_stage_log`, `read_degenerate_log`, `read_hardest_binary_log` |
| `escbin.31` | Escaped binaries | `read_escaped_binary_log` |
| `mbh.45` | State of the seeded IMBH at each output (`KZ(24) = 1, 3`) | `read_mbh45` |
| `snap.40_*.h5part` | HDF5 snapshots (KZ(46)) | **not readable** — detected and warned about only |

### Remnant diagnostics table

`remnant_diagnostics.csv`, written by `write_remnant_diagnostics` into the run directory (see [Run ID system](@ref)) or, for an external `postprocess.data_dir` that is not a run's `output/`, into that directory, has one row per snapshot in N-body units plus `time_myr`. After the columns `time_nb` to `segregation_ratio` it carries `r_core_number, rho_core, lambda_r_floor, lambda_peebles_floor, lambda_median, gamma_msr, gamma_msr_err, v_peak, r_peak, n_pairs_snapshot, n_hard_pairs, hardness_max, kt, f_max` (see [Estimators and their static test models](@ref)) and last the system `regime`; the remnant quantities are empty cells while it is `detached` or `interacting` (see [Quantities before and after the merger](@ref)). The leading comment line holds the scalars `coalescence_time`, `segregation_time`, `t_first_10kt`, `t_first_10fmax_kt`, `t_rc_min`, `t_rho_max`, `t_contact` and `t_core`, each with the suffixes `_nb` and `_myr`. An existing file is backed up, never overwritten.

### Stellar type codes (K*)

[Hurley2000](@cite) convention as used by this fork (`STELLAR_TYPE_LABELS`):

| K* | Type | K* | Type |
|----|------|----|------|
| 0 | MS (low-mass, M < 0.7) | 8 | HeHG (He Hertzsprung Gap) |
| 1 | MS (Main Sequence) | 9 | HeGB (He Giant Branch) |
| 2 | HG (Hertzsprung Gap) | 10 | HeWD (He White Dwarf) |
| 3 | GB (Giant Branch) | 11 | COWD (CO White Dwarf) |
| 4 | CHeB (Core He Burning) | 12 | ONeWD (ONe White Dwarf) |
| 5 | EAGB (Early AGB) | 13 | NS (Neutron Star) |
| 6 | TPAGB (Thermally Pulsing AGB) | 14 | BH (Black Hole) |
| 7 | HeMS (Naked He MS) | 15 | SNR (Massless Remnant) |

The engine also uses K* = −1 for pre-main-sequence stars.

### Stellar classes

Figures and the census group the types as the engine does for its per-type
Lagrangian radii (`STELLAR_CLASSES`): pre-main sequence (−1), main sequence
(0–1), Hertzsprung gap (2), red giant (3), core He burning (4), AGB (5–6),
He star (7–9), white dwarf (10–12), neutron star (13), black hole (14),
massless remnant (15). The last three have no photosphere that places them on
the optical HR plane; they are counted, not drawn.

`stellar_census(sevs, bevs)` counts the stars of every class at every epoch,
single stars (`sev.83`) and members of KS-regularised pairs (`bev.82`)
separately. A star moves between the two files whenever its pair enters or
leaves regularisation, so either file alone gives a population that changes
for reasons unrelated to stellar evolution; in a run with primordial binaries
a fifth of the stars can be in `bev.82` at any time. `run_pipeline` writes the
census to `stellar_census.csv` in the run directory, with or without a
plotting backend.

---

## 13. N-body Units and Conversions

Nbody6++ works in N-body units with `G = 1` and `M_total = 1`. When the engine builds the initial model itself, or reads a King model (`KZ(22) < 2` or `KZ(22) ≥ 6`), it rescales to Hénon units [Henon1971](@cite), `E_total = -1/4`, which makes the virial radius the unit of length. Nbody6Dynamics writes `dat.10` with `KZ(22) = 2`, which the engine reads without rescaling: the unit of length `RBAR` is the half-mass radius of the whole initial configuration, and `E_total` differs from `-1/4`. An isolated King `W₀ = 6` cluster starts near `E_total = -0.20` (`r_V ≈ 1.25 r_h`); a bound pair starts lower, its orbital binding energy adding to the total. The virial ratio is `Q = T/|W|` with equilibrium at `Q = 0.5`.

Physical conversions come from the scaling factors printed in the `PHYSICAL SCALING` stdout block and collected into a `UnitScaling`:

| Field    | Stdout symbol | Converts | Physical unit |
|----------|---------------|----------|---------------|
| `rbar`   | `R*`          | NB length → parsecs | pc |
| `zmbar`  | `M*`          | NB mass → solar masses | M☉ |
| `tscale` | `T*`          | NB time → megayears | Myr |
| `vstar`  | `V*`          | NB velocity → km/s | km/s |

!!! warning "ZMBAR is the total-mass scale, not the mean mass"
    Nbody6++ redefines `ZMBAR` at startup (`start.F`) as the **total-mass**
    scale factor, 1 NB mass unit (the whole cluster) = `zmbar` M☉, and
    `units.f` converts masses as `ZMBAR*M`. The mean stellar mass is printed
    separately as `<M>` in the `PHYSICAL SCALING` line. `extract_scaling`
    therefore reads `M*`, not `<M>`.

```julia
units = extract_scaling(diag)
r_pc  = r_nb * units.rbar
t_myr = t_nb * units.tscale
v_kms = v_nb * units.vstar
m_sun = m_nb * units.zmbar
```

The same factors are available per snapshot from the conf.3 header via the accessors `rbar(h)`, `zmbar(h)`, `tscale(h)`, `vstar(h)`, plus `time_nb(h)`, `time_myr(h)`, `rscale(h)` (half-mass radius, NB), and `rc(h)` (core radius, NB). The accessors are public but not exported: qualify them (`Nbody6Dynamics.rbar(h)`) or import them by name.

---

## 14. Troubleshooting

### Build fails with "hdf5.mod not found"

**Fedora**: the `h5pfc` wrapper likely has a broken includedir; see [Build Phase Details](@ref "6. Build Phase Details").
**Ubuntu**: ensure `libhdf5-dev` (or `libhdf5-openmpi-dev` with MPI) is installed.

### Run never advances past t = 0

On an upstream build the engine prints the t = 0 adjustment, then sits at 100 % of one core forever; the start-up watchdog ends it. My fork bounds the digit count from `v2026.07-campaign.3` on, so the default engine is not affected. The cause is the upstream `string_left.f`, whose count of the decimal digits of `DELTAT`, `DTADJ` and `DTPLOT` never ends for a value without an exact binary expansion ([The interval hang of the upstream engine](@ref)). The generator therefore writes these three intervals as dyadic rationals with an exact decimal expansion (`engine_interval`, change below 0.4 %) and logs the rounding. For a hand-written input, choose intervals such as `0.5`, `0.25`, `0.125`, `0.0625` or any other `m/2ᵏ` with `k ≤ 9`, written out in full (exactly ten decimals trip a second defect of the same routine, an invalid `I1` format, which ends the run with a runtime error at the next output); `engine_interval(x)` gives the nearest such value.

### Simulation segfaults immediately

Fortran code requires a large stack. The launch script sets `ulimit -s unlimited`; if running manually, set this in your shell first.

### "N + NBIN0 … does not fit the engine build"

The engine's arrays have compile-time sizes, written into `include/params.h` by the `--with-par` preset of `build.configure_flags`: `NMAX` bodies, `KMAX` regularised pairs, neighbour lists of `LMAX` entries. Before a launch the package reads the three numbers from the configured tree and applies the engine's own start-up conditions to the input: `N + NBIN0 < NMAX − 2`, `NBIN0 < KMAX − 2` and `NNBOPT ≤ min(N/2, LMAX − 50)`. An input that fails one is refused with the quantity and the limit, before anything is written to the run directory. Choose a larger preset (`./configure --help` in the engine tree lists them; `b1m` holds 1 572 864 bodies and 524 288 pairs) and rebuild with `install.enabled = true`, or lower `NNBOPT`. The limits of a build are recorded as `engine_limits` in `BUILD_INFO.toml`, with `MMAX`, the size of the merger table of stable hierarchies (2048 in the `b` presets, 1024 otherwise), which the `capacity` section of the validity record compares with the run.

### Simulation exits with status 2 after a burst of escapers

`err1000` ends with `Fortran runtime error: Expected REAL for item ... in formatted transfer` at `escape.F`. The engine's escaper summary writes the names of the escapers of one adjustment interval with a format that holds a thousand of them, and the 1001st name restarts the format at a real-number descriptor. This happens in isolated multi-cluster runs, where the escape radius is `2 × 10 RSCALE` about the global density centre and ejecta from an early collapse cross it together many crossing times later. The build corrects the format ([Source amendments](@ref)), so the failure means the binary predates that step or the amendment did not fit the engine revision: check `source_amendments` in the `[build]` table of `RUN_INFO.toml` and rebuild with `install.enabled = true`. The output written before the failure is intact.

### "CUDA not found" during build

Set `cuda_path` explicitly in `[build]`, or export one of `CUDA_HOME`, `CUDA_PATH`, `CUDA_ROOT`.

### "nvcc fatal: Unsupported gpu architecture 'compute_120'"

The toolkit predates the device: consumer Blackwell (`sm_120`) needs CUDA 12.8 or later, Hopper (`sm_90`) CUDA 11.8 or later. Install a current toolkit and point `cuda_path` at it, or drop the architecture from `cuda_arch`.

### "no kernel image is available for execution on the device"

The binary carries native code for other architectures and no PTX the driver can compile for this one. Rebuild with `cuda_arch` empty (the visible device's capability is detected) or including the device's `sm_<major><minor>`; a binary shared between machines lists all of their architectures.

### GPU build runs, but `RUN_INFO.toml` shows no `run.gpu_devices`

The engine used the CPU path: the launcher picked a binary without the `.gpu` suffix (check `build.binary` in the run summary and `enable_gpu` in the config), or the GPU library found no device (`GPU_LIST` names an index that does not exist, or the driver is not loaded; compare `hardware.gpu`).

### Post-processing finds no files

Check `simulation.runs_dir` and, for external data, `postprocess.data_dir`. For a specific run:

```julia
results = postprocess(cfg; run_dir = "runs/run_20260325_143022_a1f3")
generate_plots(results, cfg; run_dir = "runs/run_20260325_143022_a1f3")
```

### HDF5 snapshots present but nothing is read

This is expected: the `KZ(46)` H5Part layout is not supported (see the note in [Configuration Reference](@ref "4. Configuration Reference")). Enable `conf.3` output in the `.inp` file (`KZ(3)` ≥ 1) and use `snapshot_format = "conf3"`.
