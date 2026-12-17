# Changelog

Notable changes to Nbody6Dynamics.jl, by version. The package follows
semantic versioning; before 1.0 a minor version may change the API, and the
entries say so.

## [Unreleased]

## [0.18.1] — 2026-12-17

### Changed

- Engine pin `v2026.07.33` (fork). When the end time arrives while a triple, quad or chain is active, the engine ends
  the run at the first block without one, with the usual `END RUN` line and dumps, instead of testing again at every
  later adjustment: a planted model with a merged black hole of 50 M☉ ran from its end time 4 to 11.75 before and
  ends at 4.00037 now. Such an end lies between the end time and the next adjustment; outputs keep their grid, and
  every snapshot up to the end time is the same as with `v2026.07.32`.
- A segment's `t_end` in `RUN_INFO.toml` is the time of the engine's `END RUN` line when there is one (eight
  decimals), else that of the last `ADJUST:` line as before, so that it is the time of the final dump also after a
  deferred end.

### Fixed

- `KZ(2) ≥ 2` is refused in `[merger.nbody6.kz]`, by `generate_merger_inp` and in the overrides of a restart: with it
  an energy error above 5 QE starts the engine's restart within the run, which stops at the read of `comm.1` with an
  end-of-file error on every fork tag. A restart of a hand-written input that sets it is refused unless
  `kz = Dict(2 => 1)` is given (`restart_simulation`, `submit_restart`), and its first launch warns.

## [0.18.0] — 2026-12-17

### Added

- Orientations against the spin of the cluster (`postprocess.orientations`, off by default; requires
  `angular_momentum`, `bound_spans`, `parse_stdout`, `read_escapers` and `snapshot_integrals`). For every escaper of `esc.11`: the direction of its
  position at removal, its cosine against the spin axis of the bound set at the last snapshot before, and whether the
  body moved in the sense of the cluster's rotation before it left (`escape_directions`, `escape_directions.csv`),
  with a summary by stellar class (`escape_direction_summary`); escaping pairs are classes of their own, by the types
  of their components. For every distinct bound pair of black holes of `bound_spans`, at the first and at the last
  snapshot that holds it as such: the orbit normal, its cosine against the spin axis, and the uncertainty that the
  single precision of a snapshot leaves (`binary_orientations`, `binary_orientations.csv`), with a summary over the
  pairs below `postprocess.orientation_max_angle_error` that are no inner pair of a merged hierarchy
  (`binary_orientation_summary`). Under a linearised tide both products refer to the axis of the Galactic orbit as
  well, and the sense of an escaper is taken inside the tidal radius; every vector is turned onto the non-rotating axes
  of the budget. Every summary holds the rotation parameter λ_R of the bound set and its floor, which say whether
  there is an axis.
- `orientation_statistics`: the mean cosine and the mean second Legendre polynomial of a set of cosines, with the
  standard errors of an isotropic sample, the probability of such a mean in an isotropic sample, and the standard errors
  of the sample itself.
- `angular_momentum.csv` splits the angular momentum of the departed stars by channel: natal kick (a kick event with
  a velocity, of a star bound before it), ejection, evaporation, other (`postprocess.ejection_energy_ratio` separates
  ejection from evaporation by the energy of the escaper above the critical energy in units of the mean specific
  kinetic energy of the cluster; default 1. In a tidal run of equal masses that excess has a single maximum (median
  0.43) and no minimum that would set the boundary; 3 % of its escapers lie above 1. In an isolated run it spreads
  from 0.01 to above 100 (median 3.1 in one run of 10⁴ stars) and most escapers come out as ejection; under a field
  that is no linearised tide (`KZ(14)` = 3, 4, 5) the critical energy is not known and every escaper without a kick
  is `other`. The recoil of a merger remnant is no event of the engine's log: such a
  remnant is classed by its energy.

### Documentation

- The input-file reference says why `binary_physics = "full"` leaves `KZ(37)`, the engine's treatment of high-velocity
  bodies, at 0 (on fork `v2026.07.32` it halted two of 144 planted models with chains and raised the number of output
  intervals with an energy change above 0.03 from one to eight), what a star ejected at high speed risks without it,
  and names `v2026.07.32` as the default pin.

## [0.17.0] — 2026-12-17

### Changed

- Engine pin `v2026.07.32` (fork). From this tag on every member of a merged hierarchy is in `conf.3` under its
  own name with its own mass, position and velocity, at any level; before, this held for a triple only (the known
  defect of 0.15.2 to 0.16.1). The tag also corrects the engine around chain regularisation: dormant pairs released
  by an ending chain, the mutual force of a chain and a close pair, unperturbed pairs that a chain member
  approaches, the pair that joins a new chain, three-body systems absorbed by a chain (a run without end), and the
  energy sum. Every run in which a chain forms gives other trajectories than before. An outer pair that lost mass
  inside a merged hierarchy comes back with the orbit that its energy asks for. With `deltat < dtadj` the energy
  check now sees the whole interval between two adjustments, so such a run can halt on an error that passed
  unnoticed before. The notice of the fork lists the corrections and their evidence.
- The products read the new layout. In a quadruple of two pairs the second inner component is the slot's second
  star and the outer pair has its own slot; in a hierarchy of a hierarchy every member has a position, so an IMBH
  there has its row. The members of a hierarchy are found by the masses of the pair entries, for triples of earlier
  engines as well: a triple caught with its outer body nearer than the second inner component now counts as a binary,
  and an unrelated star of another mass inside the orbit no longer takes the place of that component. With equal
  masses the nearest star is taken, as before. Hierarchies of four or more bodies in files of earlier engines are
  read as before.
- `in_hierarchy` of the IMBH products is set for every member of a merged hierarchy that the file holds: for a star
  that joined above the first level, and for both stars of an outer pair, which counted as in a pair of their own
  before. Their rows are then left out of `v2_body_mean_km2s2`, as the manual says.

### Fixed

- `energy_budget` with `bev.82`: the engine writes no record for the outer pair of a merged hierarchy, and the
  internal energy of that pair was missing from `e_pairs` while the merger lasted. It is taken from the snapshot now,
  as is that of any other pair without a record.
- `[merger.mbh]` together with a seeded IMBH (`[merger.cluster<i>.imbh]`) is refused, in the loader and in
  `generate_merger_ic`. The combination was accepted before, although the fixed black hole does not recoil from
  the IMBH and the engine would have removed the IMBH like a star at the capture radius. `generate_merger_inp`
  refuses the two arguments `imbh` and `mbh` together.
- A `kz` override of `KZ(24)` = 1 or 3, or of `KZ(44)` > 0, is refused in every configuration. Only
  `[merger.cluster<i>.imbh]` and `[merger.mbh]` write the input lines that the engine reads with these options;
  an override without the table gave an input file that the engine could not read. It was refused before only
  beside the table of the same option. `generate_merger_inp` refuses every override of the two indices beside
  its argument `imbh` or `mbh`, as the loader does beside the tables.

## [0.16.1] — 2026-12-15

### Changed

- NearestNeighbors 1 is admitted besides 0.4 (`[compat]` `"0.4, 1"`). Version 1.0 removed an argument of `knn`
  that the local densities, the snapshot pair finder and the bound spans passed. The neighbour lists are now
  ordered in the package, by distance and, at equal distance (stars that coincide in a single-precision
  snapshot), by index, so both versions give the same lists; which of several stars at the distance of the
  last place enters a list is still decided by the library.

## [0.16.0] — 2026-12-15

### Added

- Departure test of an IMBH: `imbh_departure` with `IMBHDepartureRow` and `IMBHDepartureSummary`, the writers
  `write_imbh_departure` and `write_imbh_departure_summary`, and the products `imbh_departure.csv` and
  `imbh_departure_summary.csv` of the stage `postprocess.imbh`. For an IMBH found beyond
  `[postprocess] imbh_beyond_factor` half-mass radii of its cluster (default 10, at least 5) every snapshot
  says whether it has left (`departed`), is still bound (`bound`), or cannot be decided (`undetermined`, with
  the reason). The IMBH is judged together with the bodies bound to it. The well of the cluster is bracketed
  from above by every other massive star and from below by the bound stars; bodies near the group enter as a
  margin on its speed; a verdict needs the energy from the velocity of the snapshot and the energy from the
  displacement between consecutive snapshots to agree. The summary gives the verdict of the series, the time
  from which it holds, an estimate of the time of departure (a lower bound for a group that moves radially
  outward and slows) and the speed at infinity. A row inside the radius carries no verdict: whether such an
  IMBH will stay is not decided by this test. Beyond the radius, the rows of a run with a tidal field or with
  the static black hole of `[merger.mbh]`, the rows before the coalescence of the clusters of a merger run, and
  the rows of a run whose field class is unknown (the default of `imbh_departure`; the pipeline reads the class
  from the options echo of the engine output) are `undetermined`.

### Changed

- The reference stars of the IMBH products (`imbh_trajectory`, `imbh_wandering`, `imbh_departure`) are the
  massive members of the bound set that are not IMBHs: a massless KS partner that is a bound member no longer
  counts toward `min_members` or in `n_reference` and `n_frame`, and no longer enters the density centre, the
  core radii or the frame. Only series with such a partner change: the snapshots that hold it, the departure
  rows that follow it and the wandering windows that contain it.

### Known issues

- As in 0.15.2: the engine, `v2026.07.31` included, does not write the members of merged hierarchies above a
  triple with their own data.

## [0.15.3] — 2026-12-11

### Changed

- Engine pin `v2026.07.31` (fork). One correction of the engine's step list, found with the one planted model
  that still stopped at `v2026.07.30`. The engine took the time of its next block of steps from the first body
  of the step list. After a chain regularisation ends at a block time, the bodies still due at that time can
  all be waiting to be entered again; bodies that had just been started at that time were then taken into its
  block with a step of zero length (the run stopped in the regular force correction), or a body that was due
  was left out of its block. The next block time is now the earliest due time of every body. All eight planted
  models reach their end with every name and mass kept. Runs without chain regularisation write the same files
  as with `v2026.07.30`; a run with chains differs from the first chain termination at which the rule matters,
  so results of such runs are not reproduced bit by bit across the two tags. The shipped pipeline files pin
  `v2026.07.31`.

### Known issues

- As in 0.15.2: the engine, `v2026.07.31` included, does not write the members of merged hierarchies above a
  triple with their own data.

## [0.15.2] — 2026-12-11

### Fixed

- Members of merged hierarchies of four or more bodies were read as the engine writes them, which is not as they
  are. For a hierarchy of a hierarchy (a quartet of a triple and a star, and above) the engine restores masses and
  no positions for `conf.3`, and not the masses of the members: the slot's first star carries its inner system or
  a part of it, further members are written at the engine's ghost coordinate (10⁶ N-body lengths, at rest), most
  of them with a mass, and a pair among them either as two stars with a mass at the place and with the velocity
  the pair had when it was absorbed, beside an entry without mass, or as massless stars beside an entry with the
  mass of another member. `read_all_conf3` now brings such a snapshot to the form the hierarchy has in the
  engine's arrays: those entries are read as massless ghosts, and the slot's first star gets the mass of its inner
  system from the slot's centre-of-mass entry. The sum of the masses is then that of the bodies and the centre of
  mass of every hierarchy is in place; one log line gives the counts. `read_conf3` keeps the file as written.
  Measured on six runs of 650 Myr (8192 or 9011 equal-mass stars, five of the runs with an IMBH of 128 stellar
  masses; 326 or 327 snapshots), with 0.15.1 and with this release:
  - the reader changes 1 to 3 snapshots of a run without primordial binaries and 30 to 74 with a binary fraction
    of 0.1;
  - the mass of such a snapshot was that of the bodies in 78 of 179, over by one to four stars in 96 and by the
    mass of the IMBH in 5; it is now that of the bodies in all of them, to single precision;
  - an entry at the ghost coordinate entered the bound set whenever the cluster moved slower than the escape speed
    at that distance, in 85 of 174 snapshots, and moved the centre of mass of the set by its mass fraction times
    10⁶ lengths: 230 to 260 N-body lengths for two stars, 1.4 × 10⁴ for an IMBH;
  - an IMBH inside such a hierarchy had trajectory rows at 10⁶ pc, 2 and 3 rows in two runs, whose wandering
    radius about the density centre came out as 7.9 × 10⁴ and 9.6 × 10⁴ pc in place of 0.061 and 0.068 pc;
  - in two of the runs a star of an absorbed pair stood in a snapshot with a mass and with 243 and 111 N-body
    velocity units.
- The IMBH products follow from the same reading. An IMBH that is a ghost of such a hierarchy has no row. One that
  is the first star of the slot has its row at the centre of mass of its inner system, with that system's mass and
  `in_hierarchy` set. The name on the slot's second star carries the data of another member, so an IMBH under that
  name has no row. In a snapshot read alone with `read_conf3` an IMBH that is such a ghost has no row either; the
  mass on the slot's first star and the bound set of such a snapshot are then those of the file as written.
- `bound_set` admitted massless systems. A massless entry of a snapshot is a ghost, kept at rest at the ghost
  coordinate, where its energy in the frame of the set is negative whenever the cluster moves slowly. It added no
  mass to any sum, but the star list of the set held it (128 entries in the bound sets of the six runs), and with
  it the star count and every unweighted statistic over those stars. A massless system is no member now and enters
  neither start velocity of the unbinding; `min_members` therefore counts massive systems, and a set that reached
  it only with massless ones is dissolved.
- The second inner component of a merged hierarchy, which the binary census at the KS level and the `in_hierarchy`
  flag of the IMBH products take to be the massive single nearest to the slot's first star, is taken only when it
  lies no farther from that star than the slot's second star, and never for the slot of a hierarchy of a
  hierarchy, whose further members have no position (a slot is one when its name is not minus the name of its
  first star, the name the engine gives a first-level hierarchy). In a quadruple of two pairs the file holds no
  such single either, and an unrelated star was taken: in five of the runs above the nearest single lies outside
  the slot in 0 to 3 % of the slots of a first-level hierarchy. A slot without a second inner component forms no
  binary, and both its stars are singles. The condition goes by distance: a triple caught with its outer body
  nearer to the first star than the second inner component is refused as well, and an unrelated star inside the
  slot of a quadruple is still taken.

### Added

- `Snapshot` has the field `pair_mass`, the masses of the centre-of-mass entries of the regularised pairs as the
  file holds them (empty when unknown; the nine-argument constructor is unchanged).

### Known issues

- The engine, at every tag including the pinned `v2026.07.30`, does not write the members of merged hierarchies
  above a triple with their own data, and the reader cannot restore what the file does not hold. The inner pair of
  a triple is written at the phase it had when the hierarchy formed. In a quadruple of two pairs the second inner
  component stands in the slot's second column with its mass, at the position of the outer pair's centre of mass
  and under that pair's centre-of-mass name. In a hierarchy of a hierarchy the single members have no position,
  the slot's first star stands for its inner system, and the name on the slot's second star carries the data of
  the body that joined last. A body inside such a hierarchy is absent from the products that go by name at that
  snapshot, or present with the data named above.

## [0.15.1] — 2026-12-10

### Fixed

- A snapshot written while a chain regularisation is active lacked one body in every product. The engine
  restores its chain members for `conf.3`, but tags before `v2026.07.30` wrote one of them under the name 0,
  and the reader dropped that entry as if it were a centre-of-mass body (the known issue of 0.15.0).
  `read_conf3` keeps the star, under the name 0, and `read_all_conf3` gives it its name back from the nearest
  snapshots without such a star: the name that is absent from the snapshot, or that of a massless ghost of it,
  whose mass there equals the mass of the unnamed star (the ghost then takes the absent name when exactly one
  is absent, and is left out otherwise); without a match,
  the one absent name of a snapshot without such a ghost, for a body whose mass changed in between. A star that
  no name fits (equal masses beside a ghost, a changed mass beside other absent names) is left out of its
  snapshot as before, because the products go by name; one log line gives the counts. On the runs at hand: both
  snapshots of a 650 Myr chain run are restored and the trajectory of its IMBH has its missing row; 57 of 61
  such snapshots across fourteen runs are restored.
- The same engine tags wrote more than the name wrongly, which no reader can repair. The unnamed slot holds one
  member: of the member it belongs to, the members whose own slots come before it in the engine's arrays and a
  tight pair that the chain holds as one body, the last in the chain's order. Those earlier slots and the
  components of such a pair were written as massless ghosts, and the data of the others of that set were not
  written. A pair of two such ghosts is read as a massless body and no longer gives a NaN in the integrals of
  the snapshot. In planted models with a heavy body and many pairs this is the case in three quarters of the
  snapshots with a chain, and up to 6 % of the mass is missing from one snapshot; in the 650 Myr runs with an
  IMBH it is the case in none. Such files are read as they are; with the engine pin of this release the files
  are complete.
- An IMBH whose snapshot entry is massless (a body absorbed in a merger, or a chain member whose data an older
  file does not hold) counts as absent from that snapshot in the IMBH products. It gave a row at the engine's
  ghost coordinate.

### Changed

- Engine pin `v2026.07.30` (fork). Corrections found with planted models of a heavy body and many tight pairs
  (eight models of 257 to 281 bodies; on `v2026.07.29` three of them ended with a step-list error and one changed
  its energy by 98 % in one snapshot interval):
  - `conf.3` carries every member of an active chain in its own slot under its own name, and a tight pair that a
    chain holds as one body with the masses of its components (the first two entries under "Fixed").
  - Chain formation, absorption, reduction and termination: the perturbers of a terminated chain keep their
    addresses when a second pair forms; a tight pair that leaves a chain together with another member is
    re-activated instead of entering a KS pair as a component and staying a point mass for the rest of the run;
    the members of a chain survive the termination of a pair it takes in (a star that was no member lost its
    mass otherwise); the force of the chain's centre of mass after an absorption or reduction is formed from the
    current member coordinates (a stale slot gave a force of 10⁹ and a chain that left at 54 velocity units);
    the reference body of a chain is followed when it is the centre of mass of a pair; the re-activation of a
    pair books no potential term a second time.
  - Every run with regularised pairs: the routine that estimates how long a pair stays unperturbed predicted
    the pair's "nearest body" from an index that is not renamed when bodies move; an index one above the last
    body made the engine overwrite position and velocity of the first two single bodies.
  - Runs with an IMBH: the record of `mbh.45` resolved the KS pair of the black hole by the index of its first
    component, so that for a black hole in the second or a later pair another pair was resolved and the record
    was written from the black hole's unresolved components.
  A run without regularised pairs is unchanged; a run with pairs or chains differs from one of `v2026.07.29`
  from early on (a model with twelve pairs and no chains: from the fourth energy check), and is not reproduced
  by a restart across the pin. Seven of the eight planted models now reach their end with every name and mass in
  place and no energy change above 1 % of the total in one snapshot interval. Open in the engine: one model
  stops in a zero-interval test of the regular force after a chain termination; a tight pair that is the
  nearest partner of a body when their chain ends is left unperturbed for too long; the snapshot of a quadruple
  or higher hierarchy and of an active three- or four-body regularisation still carries members as ghosts or
  under another name; the energy check does not see a change booked by a snapshot output between two
  adjustments (snapshot interval below the adjustment interval).

## [0.15.0] — 2026-12-10

### Changed

- The reference stars of the IMBH trajectory products. `imbh_trajectory` took every body of the snapshot but
  the IMBH as "the stars": unbound bodies of a run with `escapers = "keep"`, and the other IMBHs of a run with
  several. The reference is now the stars of the snapshot's bound set that are not IMBHs; in a run of several
  clusters, before their coalescence, those of them that belong to the IMBH's host. Centre of mass and reference
  velocity are taken over the frame stars: the reference stars within ten half-mass radii of their density
  centre, without the KS partner of an IMBH. There is no return to "every other body": a snapshot without a
  usable reference (a dissolved bound set, fewer than `bound_min_members` reference stars, no bound set above
  `pair_sum_max_n`) has empty cells and says why.
  On clusters of 8192 stars with an IMBH of 5 % and kept escapers the old reference put the centre of mass 50
  to 170 pc from the cluster after 100 Myr (the rms distance of the IMBH from it was 90 pc where it is 0.28 pc),
  made the half-mass radius 6 to 18 % too large and shifted the reference velocity by 0.5 to 2 km/s, which is
  the size of the IMBH's own speed. The distance from the density centre changes in the third digit. On a run of
  650 Myr with a tenth of the mass beyond ten half-mass radii at the end, the centre of mass of the other bodies lay 7.7 pc from the
  cluster's in the median and 246 pc at most, the rms distance of the IMBH from it read 21.7 pc where it is
  0.064 pc, and the half-mass radius was 4 % too large in the median and 9 % at the end; the rms speed of the
  IMBH changes by 1 % there. Every IMBH run made so far keeps its escapers (the generator warns when an IMBH is
  seeded without it), so every earlier `imbh_trajectory.csv` has these biases in the centre-of-mass columns,
  the half-mass radius and the velocity; no run with an IMBH and the engine's removal of escapers was measured.
- `IMBHState` and `imbh_trajectory.csv` carry the velocity of the body, the IMBH with its KS partner at their
  centre of mass (`v_body_kms`, `body_mass_msun`), beside the IMBH's own, and the reference (`reference`,
  `bound_status`, `n_reference`, `n_frame`, `in_hierarchy`). The IMBH's own velocity is mostly reflex motion
  when it has a hard partner: 1.85 against 0.66 km/s rms for the body in the run with the hardest one.
  `imbh_wandering` and `imbh_wandering.csv` have the velocity moment of the body and the number of rows behind
  it as new columns, `v2_body_mean_km2s2` and `n_body`; it is the one to compare with a Brownian prediction.
  Rows of an IMBH in a merged hierarchy, where it has companions and no KS partner, are left out of it. A
  snapshot does not mark the members of an active chain: in such rows the body is the IMBH alone and its
  velocity carries the motion about its companions. Against the centre of mass of frame stars and body together the body's speed is smaller by
  `1 + M_body/M_frame`. `imbh_wandering` leaves out the rows without a usable reference, which changes `n` and
  lets the windows start at the first usable row, and takes each velocity moment over the rows with a finite
  velocity.
- `imbh_trajectory` takes `bound_sets`, `imbh_names`, `cluster_ranges`, `host`, `coalescence_index`,
  `compute_bound_sets`, `max_passes` and `min_members`; it computes the bound sets when none are passed. The
  pipeline passes those of the snapshot integrals, the names and hosts of `merger_ic.toml` and the coalescence
  index. It no longer throws for a snapshot that holds the IMBH alone or massless stars: those are rows
  without a reference. In a run of several clusters whose record names no host for an IMBH the reference
  before the coalescence is the bound stars of all clusters (`reference = system`, with a warning).

### Fixed

- `partner_name` of an IMBH in a slot of the pair listing with a negative name. Such a slot is a merged
  hierarchy and holds its first inner component and the outer body, which are not a pair; the outer body was
  given as the IMBH's KS partner. The row now has no partner and `in_hierarchy = true`, as has the row of an
  IMBH that is the hierarchy's second inner component, which a snapshot lists among the single stars.
  `in_pair` of `imbh_companions.csv` and of `imbh_pairs.csv` follows the same rule.

### Known issues

- While a chain regularisation is active the engine writes one of its members into `conf.3` under the name 0,
  and the reader drops that entry as if it were a centre-of-mass body. Such a snapshot lacks one body in every
  product, and when the body is an IMBH its trajectory has no row there: 3 of 652 snapshots of two runs of
  650 Myr, once with the IMBH. The behaviour is older than this release and will be corrected in the engine's
  output and in the reader.

## [0.14.2] — 2026-12-10

### Fixed

- `bound_set` lost bound stars when unbound bodies of the snapshot carried momentum. The unbinding started in
  the mean velocity of every system it was given and never took back a system it had removed; a bound star
  moving against the offset between that velocity and the cluster's was removed in the first pass and stayed
  out, with the status still `converged`. Three kinds of run are affected.
  With `escapers = "keep"` the cluster recoils against its escapers, natal kicks above all: at a recoil of 0.2
  to 0.4 of the cluster's velocity dispersion the set was 0.1 to 1 % of its mass short, at 1.5 it held 60 % of the
  bound mass with a half-mass radius 25 % too small (clusters of 8192 stars over 100 Myr).
  After a merger the unbound ejecta carry momentum although the engine removes escapers: 1.2 % of the mass
  70 Myr into a merger of two clusters of 4096 stars, 0.1 % in a merger of three clusters of 2×10⁴.
  Inside the stars of one progenitor of a merger, the selection behind the self-bound masses of
  `merger_epochs`, the stripped members move with the other cluster: the self-bound mass of a progenitor was up
  to a third too low (0.256 of the snapshot's mass where it is 0.389). The epochs themselves (contact, core
  coalescence, dissolution, regimes) are the same on the five runs with two to five clusters that were
  compared.
  Single clusters with the engine's removal of escapers are unchanged: identical sets in 20 snapshots of five
  runs, with and without stellar evolution, a tide and primordial binaries.
  The routine now tests every system at every pass, removes the unbound members and admits the bound
  outsiders, the two at once only when that lowers the energy of the set in its own frame, and ends at a set
  that a further pass leaves unchanged. The first pass is made from two reference velocities, the mean velocity
  of all systems and that of the more strongly bound half by potential; of the two results a converged one is
  preferred to one at the pass limit and that to a dissolved one, then the one of lower energy, and the first
  when both reach the same set or both dissolve. The second velocity does
  not follow distant bodies, the first is the frame of a bound pair of clusters and of a system of a few
  bodies. `converged` now states that no member has a non-negative energy and no other system a negative one.
  Signature, keywords and the fields of `BoundSet` are as before; `bound_max_passes` holds for each start, and
  the pass count of a result (`bound_passes` of `snapshot_integrals.csv`, the largest of them in
  `validity.toml`) is that of the start it came from. A set that the last allowed pass leaves below
  `bound_min_members` is reported as `dissolved`; it was reported as `pass_limit`.
  Every product that reads a bound set changes on an affected run: bound mass, `T`, `W` and angular momentum of
  the bound set in `snapshot_integrals.csv`; the terms and rotation measures of `angular_momentum.csv`; the
  remnant diagnostics; `equipartition.csv`; the hard/soft scale of the binary population; the progenitor budget
  and the merger tree; the structure, virial ratio and density profiles of each initial cluster
  (`cluster_structure`, `per_cluster_virial`, `cluster_profiles`), which read the bound set of a progenitor's
  stars; the virial entries, the crossing and relaxation times and the stage windows of `validity.toml`; and
  the figures drawn from all of these. For two self-bound objects that pass each other with more kinetic energy
  than the lesser one's binding energy the set is now the more bound object, where a stripped union of both was
  returned.
  Unchanged, and now stated in the documentation: the criterion holds system by system and bounds the energy of
  a set only by `T < 2|W|`, so a converged set can have `T + W > 0` (4 of 76 converged progenitor subsets in the
  runs compared, none of the whole-snapshot sets).

## [0.14.1] — 2026-12-08

### Fixed

- Angular-momentum budget of a run in a linearised tide (`merger.tidal.kz14 = 1, 2`). The engine integrates
  such a run in the frame that rotates with the Galactic orbit, and a snapshot holds positions and velocities
  of that frame. The budget took them as stored: the z terms of `angular_momentum.csv` carried the frame term
  `−Ω Σ m (x² + y²)`, a cluster at rest had a spin axis along −z, the rotation measures by radius and by mass
  class described the frame, and the components across z were summed on axes that turn. `angular_momentum_budget`
  now takes the class of the external field (`external_field`, passed by the pipeline), forms the velocities of
  the non-rotating frame, `v + Ω ẑ × r` with `Ω` half of the header's `TIDAL(4)`, and turns positions and
  velocities by the angle `Ω t` of the frame, so that every vector of the budget is on axes that do not rotate.
  The z angular momentum of all stars is then the angular-momentum integral the engine prints (`AZ`) as long
  as both are sums over the same bodies about the same point: to the six printed digits at every output of an
  engine-gated test, and for the first 82 outputs of a King model of 8192 stars. Later in that run the two
  differ by up to 1.4×10⁻³ (median 10⁻⁴) of a value near 0.02: the budget is taken about the centre of mass,
  which drifts from the engine's origin, and the engine leaves the bodies beyond twice the tidal radius out of
  its sum. A class that the snapshot headers contradict is refused: a series of a run in a field passed
  without its class gave the budget of the rotating frame silently. The first line of `angular_momentum.csv` records the class, the angular velocity of
  the frame and the axes; `validity.toml` records the class beside the residual, which under a tide holds the
  torque of the field and the angular momentum that departing stars gain on their way to the distance of their
  removal, and is no error measure there. Runs without a field, or with a field of another class, are unchanged.
  The angular momenta of `snapshot_integrals.csv` stay those of the stored positions and velocities; the
  documentation says so.

### Changed

- `AngularMomentumBudget` has two more fields, `external_field` and `omega_frame`. The pipeline writes no
  `angular_momentum.csv`, with a warning, for a run whose snapshots show an external field while its stdout
  capture gives none (no options echo, or one with `KZ(14) = 0`).

## [0.14.0] — 2026-12-08

### Added

- Hand-off records of compact pairs. The engine from `v2026.07.29` writes `gwhand.47`: one line with the
  state of a pair of compact bodies at the engine's coalescence test, and at the first check of a bound pair at
  or above each of f₂₂ = 2 f_orb = 10⁻⁴, 10⁻³, 10⁻², 0.1, 1 and 10 Hz. `read_gw_handoff` reads the file into
  `GWHandoffRecord`s (relative position and velocity, the engine's a and e, the Taylor data of the centre of
  mass, perturbers, the nearest of them; `handoff_kind`, `handoff_route`), and `gw_handoff_table` gives one row
  per record in physical units with the elements formed from the state vectors: a, e, pericentre in
  Schwarzschild radii, f₂₂, Peters time, the orientation of the orbital plane in the frame of the run, true and
  mean anomaly and the argument of latitude (with a flag where the stored phase is not that of the time of the
  record: an unperturbed pair, a pair under slow-down), the relative position and velocity themselves,
  position, velocity, acceleration and jerk of the centre of mass, and a mark on a rung that a restart or a new
  regularization wrote again and on a record of the coalescence test that is not the last of its pair. With `postprocess.gw_catalogues = true` the pipeline
  writes the table as `gw_handoff.csv` when the run has the file (`write_gw_handoff`). The size of the file is
  recorded at each launch with those of `coll.13` and `coal.24`, so the records a restart writes again are
  removed.
- IMBH products. `imbh_companions` takes the stellar types of the run (`type_epochs`, from the new
  `stellar_type_epochs` of the `sev.83` and `bev.82` snapshots, timed by the N-body time of their records)
  and gives the type of the bound companion as `companion_kstar`: the type in the last epoch at or before the
  snapshot that holds the companion, with the time by which that epoch lies behind the snapshot as
  `companion_kstar_lag_myr`. `imbh_companion_summary` gains the fraction of snapshots with a black-hole
  companion, the first time with one, the smallest semi-major axis and Peters time over them, the fraction of
  companions whose type is known, the black-hole fraction among those and the largest lag of a type.
  The pipeline writes one row per IMBH with this summary as `imbh_summary.csv` (`write_imbh_summary`).

### Changed

- Engine pin `v2026.07.29` (fork). The engine writes the hand-off records `gwhand.47` (above), stops at
  start-up when `Level = '0'` is combined with stellar evolution (`KZ(19) ≥ 3`: the stellar options are unset
  then, and the package refuses the combination since 0.13.0), and ends a run with an invalid kick option on
  every MPI rank. Nothing else of a run changes against `v2026.07.28`: the outputs of the planted test runs are
  identical file by file, and so are those of a cluster of 10⁴ bodies with stellar evolution on one thread.
- `IMBHCompanion` has two more fields, `companion_kstar` and `companion_kstar_lag_myr`, and
  `imbh_companions.csv` two more columns; the summary of `imbh_companion_summary` has seven more fields. The
  constructor with the ten former positional arguments stays.

### Fixed

- `install.clean_build = true` cleans an engine tree that holds objects. The installer called `make clean` in
  `build/`, whose Makefile has no such target, warned, and built on top of the objects; it now calls the clean
  target of the engine's top-level Makefile. The Fortran objects were rebuilt all the same, since `configure`
  rewrites a header they depend on; three C++ objects were not.
- Azimuth of an escaper. The `ANGLE PHI` of `esc.11` is not the azimuth of the escaper's position: the engine
  writes `90° + atan(Y/X)` for `Y > 0` and `270° + atan(Y/X)` otherwise, which is the azimuth moved a quarter
  turn forwards in the first and third quadrants and backwards in the other two. `read_escapers` now forms the
  azimuth from it, so `phi_deg` of an `EscaperRecord` is what its documentation says, and
  `plot_escape_anisotropy` places every escaper a quarter turn from where it stood. Checked on a run of 10⁴
  bodies against the positions of the snapshots: the angle as written lies 90° from the azimuth, the azimuth
  now formed within 0.02° (median). The elevation was right.

## [0.13.0] — 2026-12-07

### Added

- A launch claim. Every call that starts, continues or settles a run holds the file `<run_dir>.claim`, created
  exclusively, from its first reading of the run to its return: `run_pipeline`, `run_simulation` and `submit_run`
  with a run id, `resume_run`, `restart_simulation`, `resume_pipeline`, `restart_pipeline`, the worker of a sweep
  point, `cluster_segment`, `submit_restart`, `confirm_segment_ended`, and the post-processing phases for the run
  they write to. Between the reading of a run's record and the segment record of the engine that is then started
  lie seconds for a resume and minutes for a sweep point that generates its initial conditions first; a second
  driver that reached the run in that time found it resumable too, and two engines wrote into one output
  directory. The second process is now refused with the holder's pid, host and entry point. A claim of this host
  whose process has ended (pid and start time) is replaced; a claim of another host, and one of this host whose
  process cannot be inspected (its `/proc` entry hidden from this user, or a holder in another PID namespace,
  which the claim records), is refused until `confirm_segment_ended` has removed it on the caller's statement. A job waits up to a minute for the claim of
  the call that submitted it, and a job that is refused leaves a ledger row with the status `refused`. The exit
  hooks release the claims of a process that ends on SIGINT or SIGTERM; the manual says what does not release one.
  A claim is replaced or removed for another process only while a second file, `<run_dir>.claim.break`, is held;
  a process that dies inside those few file operations leaves it, and the run is refused until it is removed by
  hand.
- `:gw_remnant` events. From `v2026.07.28` the engine prints a line `GW remnant` behind the `GW recoil` line of a
  merger of two compact bodies. `read_evolution_events` reads it as a `GWEvent` with new fields (`path`,
  `kick_option`, `bh_spin_option`, `cos_theta1`, `cos_theta2`, `delta_phi`, `merger_phase`, `eta`, `v_m_kms`,
  `v_perp_kms`, `v_par_kms`, `v_fit_kms`, `m_remnant_msun`, `chi_remnant`, `mass_radiated_msun`), and the merger
  catalogue gains `chi_remnant`, `mass_radiated_msun`, `kick_option` and `bh_spin_option`, with the spins of its
  two names taken from that line. Runs of earlier tags have no such line; the columns are absent then.
- A restart request (`cluster/restart.toml`) records the number of segments of the run it was written for, and a
  job that finds another number marks the request `refused` instead of consuming it.
- The fits of a black-hole merger as package functions: `bh_remnant_mass` (Jiménez-Forteza et al. 2017,
  DOI 10.1103/PhysRevD.95.064024), `bh_remnant_spin` (Hofmann, Barausse & Rezzolla 2016,
  DOI 10.3847/2041-8205/825/2/L19), `bh_recoil` (Lousto et al. 2012, DOI 10.1103/PhysRevD.85.084015) and
  `bh_merger_remnant`, which takes the masses, the spins and the angles as the engine's `GW remnant:` line prints
  them and returns what that line holds. `bh_natal_spin` gives the natal spin of the models `:zero`, `:fuller`,
  `:mesa` and `:geneva` as the engine codes them, and `bh_retention_probability` the fraction of spin directions
  and merger phases for which the recoil stays below an escape speed. The tests compare them with the engine
  routine of `v2026.07.28` and with published values.
- Whether a merger remnant stays in its cluster. `cluster_escape_speed` gives the escape speed at a point of a
  snapshot from the potential of its stars. `gw_merger_catalogue` takes the escaper record and a provider of that
  speed and gains the columns `v_esc_cluster_kms` (in the last snapshot at or before the merger, at the centre
  of mass of the two bodies there, which follows a host that moves; without the two bodies and those they
  absorbed before), `t_potential_myr` (the snapshot used) and `t_remnant_escape_myr` (the first escape of the
  remnant before it merges again, as a single escaper or as a component of an escaping pair, under either of its
  two names or the name a later collision with a star gave it). The provider is called with the names as a
  vector, the two of the record first. A body that the engine has parked far outside the system (the ghost of
  a merged hierarchy) is no place of the pair: the position of the recoil line is used then. A run with the
  static black hole of `[merger.mbh]`, or with the external Plummer sphere of `KZ(14) = 3` or `4` of a run made
  elsewhere, gets no escape speed: that potential is not among the stars of a snapshot. `bh_merger_retention` turns the catalogue into a table with one row per black-hole merger, spin model
  and orientation: the retention probability at that escape speed for the natal spin models (first-generation
  mergers) and for the spins the engine stored for the two bodies (runs from `v2026.07.28`), with a flag for
  mergers of a later generation in a run without recoil, whose count is an upper limit. `write_bh_merger_retention` writes it. In the pipeline the catalogue
  stage fills the three columns from the snapshots and the escaper record of the run, and
  `postprocess.gw_retention = true` writes the table as `bh_merger_retention.csv` (`gw_retention_draws`,
  `gw_retention_seed`, `gw_retention_metallicity`); `snapshot_cluster_escape` is the provider it uses.

### Changed

- Engine pin `v2026.07.28` (fork): the recoil routine of a compact merger is corrected. Before, the spins of
  unequal masses could reach the fit exchanged, a spin of zero was reset to 0.5, an angle was converted with
  π = 3, three of the random angles came from a generator that the input does not seed and a dump does not hold,
  and the remnant kept the summed mass. Now the spins are taken as stored, heavier body first, the six draws per
  merger come from the engine's seeded generator, the remnant spin is the generic-spin fit of
  Hofmann, Barausse & Rezzolla (2016, DOI 10.3847/2041-8205/825/2/L19) and the remnant mass the fit of
  Jiménez-Forteza et al. (2017, DOI 10.1103/PhysRevD.95.064024) on the aligned spin components. The mass and the
  spin of the remnant of two black holes follow the fits under every `gw_recoil`, `"off"` included, so a run on
  this tag loses the radiated mass at each such merger (4.5 % of the summed mass for a mass ratio 2:3 without
  spins) where an earlier tag kept it; `gw_recoil` decides the kick alone. An `&INBSE kicktype` outside −2 to 1
  stops the engine at start-up.
- `merger.nbody6.gw_recoil` other than `"off"` is refused on an engine tag of the fork before `v2026.07.28`, and
  so is every launch, restarts included, of an input whose `&INBSE` sets a `kicktype` other than −2 (the last
  entry of the group, as the engine reads it). A reference that is no tag of the fork (a commit, a branch) cannot
  be placed and gives a warning. The reference names what a new clone checks out, an engine tree that is already
  there is built as it stands, and a restart runs the copy of the binary that the run made at its first launch:
  a recoil is therefore refused as well when the binary a segment is about to run does not hold the corrected
  routine (the compiler stores the text of its record line in the binary), or when the recoil routine of the
  tree in `install.install_dir` is the old one, whatever the reference says.
- `GWEvent` and `GWMergerRow` have more fields (above); code that builds either by position needs the new ones.
- `merger.stellar.level = "0"` together with stellar evolution (`KZ(19) ≥ 3`, from `kz19` or an entry of
  `merger.nbody6.kz`) is refused, in a configuration and in an engine input at every launch. Under Level '0' the engine sets and reads none of the options of `&INSSE`,
  `&INBSE` and `&INCOLL`; they stay at zero, and a recoil option of zero is a recoil: a pair of black holes
  merged with a kick on such an input. Level "0" stays the setting of a run without stellar evolution
  (`kz19 = 0`), as in the shipped configurations.
- A resume or a restart that is refused for its recoil is refused before anything is written: the record, the
  output directory and the engine copy of the run stay as they were.

### Fixed

- The GW-merger catalogue had no row for a merger by gravitational radiation in a run with stellar evolution. It
  was built from `coal.24`, which the engine writes for the coalescences of the Roche and common-envelope route
  only; with `KZ(19) ≥ 3` a merger of a KS pair or inside a chain goes through `mix.f` and is written to
  `coll.13`. `gw_merger_catalogue` now takes the collision records as well (`collisions`, which the pipeline
  passes) and lists those of two compact bodies with the channel `:collision`; generations count over both
  files. In a run of 6 000 stars with one merger of two black holes the catalogue had no row and has one now.
- `trigger_kind` of the merger catalogue was `:unknown` for an inspiral that ran into the engine's coalescence
  test. The catalogue compared a(1 − e) of the last decay record with 25 Schwarzschild radii, which for a
  circular pair of 30 + 20 M☉ is 25.2; the engine tests the pericentre behind the decay step, which the record
  prints (24.99). `:q25rs` is now decided on that pericentre as well, and a new class `:inspiral` marks a merger
  whose last decay record meets neither test but has a Peters time that ends before the merger record.
- Times of the engine log are printed to six digits and were compared exactly with the times of the merger and
  escape records, which have more: a decay line rounded up beyond the merger record was not taken as its trigger
  state, and `flag_kept_in_sim` matched the two escape times of a pair to 10⁻⁶, which half of the true matches
  miss. Both comparisons allow for the printed precision now.
- `generation` of the merger catalogue and of the collision catalogue undercounted when a remnant kept the other
  of its two names, or merged again after a merger of two remnants: after the mergers (1, 2) and (1, 3), a merger
  (3, 4) had generation 2. The remnant carries the mergers of both bodies under either name; the column is the
  number of mergers in the tree that ends in the row, which the docstrings now say. In the merger catalogue the
  tree is followed through the records of every pair of types: the engine names the product of a collision after
  the heavier body, so a remnant that takes up a heavier star continues under the name of the star.
- Without a `GW remnant:` line, `spin1` and `spin2` of the merger catalogue were the spins of the recoil line in
  the order of that line; they are given by its names now.
- `flag_kept_in_sim` of the escaped-binary catalogue was `true` for every escaping pair, removed by the engine
  or not: it looked for a component name in `esc.11`, where the engine lists a removed pair under the name of
  its centre of mass. A record under that name (`name_cm` of the escape line) now counts, and for the line of
  an escaping hierarchy, which names no centre of mass, a record with a negative name at that time.
- A restart for a span that ends before the run's end time no longer ends the run. The engine prints `END RUN`
  at the end of the span it was given, and that line was the whole test: `restart_pipeline` post-processed and
  stamped the run, `resume_run` found nothing to resume, a re-entered sweep counted the point as done and a job
  chain stopped, although the manual says that a shorter restart does not shorten the run. Such a segment is now
  recorded with the status `span_end` (the run's end time being `TCRIT` of the original input or the later end of
  an earlier restart; the time reached is read from the `END RUN` line), and `resume_run`, `resume_pipeline`, the
  sweep re-entry and the job chain continue the run from the dump the segment ended on, without a repeated
  interval. The engine ends a run at the first adjustment beyond `TCRIT − 20 DTMIN`, with the `DTMIN` it prints at
  that adjustment; a restart that reached that adjustment has completed the run. Records written before keep
  their status.

## [0.12.1] — 2026-12-06

### Fixed

- `scripts/run_cluster.jl` misread every option of the form `--name=value` since 0.8.0: two characters of the
  option name stayed in front of the value. `--run-id=p0_setup` named the run `d=p0_setup`, and the restart options
  `--dump`, `--t-end`, `--t-end-myr`, `--tcrit-extra` and `--kz` ended in a parse error or a refused dump name.
  `submit_run` and `submit_restart` called from Julia were not affected. The entry scripts now take these options
  through one helper (`scripts/cli.jl`), which is tested.
- The numbers the package takes from a hand-written engine input it does not read group by group (`N`, `NNBOPT`
  and `NBIN0`, for the engine limits and the cost estimate) are searched in the group of the variable as the
  compiler's reader takes that group: its header behind any character, its end at `/`, `&END` or `$END` whatever
  follows the `END`, of two entries the last, `&INDATA` behind the end of `&ININPUT`. `NBIN0` was searched from
  the first group header to the end of the file before, so an entry behind the `/` of `&INDATA` was taken, and
  in 0.12.0 a note before the groups too when every header followed another character. A value is now a number
  with a digit in it and a separator behind it: a name left without a value before a name in `E` or `D`
  (`NBIN0=1* EPOCH0=0.0`) gave that letter as the number, which lost `NBIN0`, refused `N` or failed the cost
  estimate, and a number with the `&END` of its group glued to it was taken although the reader does not assign
  it. The group is searched in the text with its comments, as the reader does, for which the `!` of `&! …`
  starts none. The docstring of the search names what it still does not follow: quotes, an error inside the
  group, and the stellar groups between the two (an `&INDATA` the engine does not reach, because they are
  missing at a level other than `'0'`, gives its `NBIN0` all the same).
- The cost estimate of a launch charged `cost.merger_factor` to every input the merger stage had generated, a
  single cluster included: its estimated wall time, the rate logged in `RUN_INFO.toml` and the budget check were
  twice the table's, and a budget set from a measured rate refused the launch under `on_exceed = "refuse"`. The
  factor now applies when the record of the initial conditions beside the input lists more than one cluster.
- `paired_shift` decides equal samples without a test whatever their rounded mean. The mean of n equal numbers
  formed as their sum over n need not return the number (ten times 0.87 gives 0.8699999999999999), and the
  standard error around such a mean was a few 10⁻¹⁷ instead of zero, so the sample went through the test: with a
  margin equal to the common value it came out equivalent (p = 0.007) where a shift at the margin is not.

### Changed

- `paired_shift` and `paired_comparison` say in their docstrings what was implicit: samples without scatter are
  decided without a test, the verdict takes equivalence before difference, and the table averages each pair over
  its own common interval while the time-resolved series ends where the shortest pair ends. The one-sided and
  two-sided p-values and the interval are now tested against closed forms of Student's distribution and against
  Student's sleep data.
- The read-back test of the restart input asks the compiler of the engine build for the members of each namelist
  group and for their kinds, in the unit that reads the group and with the command `make` gives for that unit's
  file, where it read the declarations itself before and typed what it could not read by the implicit rule.

## [0.12.0] — 2026-11-29

Corrections from a second review of the changes of 0.11.0, most of them in the restart code. The results of a
run that was never restarted change in one case: the control of a merger whose clusters differ in mean stellar
mass, with intervals given in N-body units (below). The other entries that concern such a run are inputs the
package failed on or did not check: a segment ended at the run-time limit, times from 10⁶ N-body units, a
three-digit exponent in the ADJUST line, a configuration built in code. The API changes in one place:
`resume_run`, `restart_simulation` and `submit_restart` raise for a run whose last segment was left `running` by
another host, where they went ahead with a warning, and `confirm_segment_ended` is new (under Added and
Changed).

### Added

- `confirm_segment_ended(run_dir)` (exported; from the shell `julia scripts/run_resume.jl <run_dir>
  --confirm-ended`) closes the record of a last segment left `running` by another host, on the caller's
  statement that its engine has ended. It goes with the refusal under Changed.
- The engine-gated tests read the restart inputs the package writes back with the Fortran compiler of the engine
  build, and compare the package's lists of the engine's namelist variables with the engine source.

### Changed

- A record left `running` by another host (a compute node seen from a login node) cannot be checked from here.
  It was taken as ended, and a continuation called while that engine still ran started a second engine in the
  directory. `resume_run`, `restart_simulation` and `submit_restart` now refuse such a record and name its host
  and Slurm job: a call that went ahead with a warning raises an `ArgumentError`. `confirm_segment_ended` closes
  the record: it takes the end the stdout capture shows and keeps the statement as `end_confirmed`. Check first
  that the processes of the record are gone from its host, or that its job has ended on a cluster whose
  scheduler ends a job's processes with it (Slurm with `ProctrackType = proctrack/cgroup`). A chain whose job
  was ended hard therefore needs this one call before it is continued from the login node; a segment that
  stopped at its wall budget, or on the scheduler's signal within the grace period, closes its own record as
  before. A process of the record that is found on this host counts as alive whatever host name the record
  holds. `submit_restart` closes a record left open on the submitting host by an engine that has ended, which
  its job could not check; a restart job that finds the last segment `running` all the same marks its request
  `refused`, with the reason, instead of starting from it; the restart has to be requested again. `resume_sweep`
  looks at the points it would continue before it starts a worker, and refuses the re-entry with the points
  named when one is left `running` by a live engine or by another host. With a live engine the workers failed
  one by one before, each with its reason in its own log.

### Fixed

- `restart_simulation` refuses a run whose last segment is still running, and closes a record left `running` by
  a driver that died before it judges the join, as `resume_run` does. It did neither: called beside a live engine
  it moved the tail of the running segment's output aside and started a second engine in the same directory, and
  after a clean stop or end whose driver had died it moved the closing lines of the capture aside and recorded
  the continuation as a re-run.
- `restart_simulation` and `resume_run` check what can refuse the launch before they write anything: the
  arguments, the engine binary, a cost budget that refuses and, for a restart, the dump. A call that failed on
  one of these had already moved the output written after the dump aside, and the next call recorded no
  `discarded` entry for it. `resume_run` also closed a record left `running` before its checks: refused while
  the output directory was away, it recorded the segment as killed, and the next call took the clean stop of
  that segment for an interruption. `submit_restart` checks the span and the option overrides before it writes
  the job script, and removes its request again when the submission command could not be started; the request
  stayed pending and refused every later one. After any other failure of the submission the scheduler may hold
  the job, so the request stays, and the refusal of the next one says how to clear it.
- A segment recorded as `running` counts as alive when only its engine is left (a launch script killed alone),
  and when the run directory is named by another path than at the launch (a symbolic link): the paths on the
  command line of the process are compared with links resolved. In both cases it was taken as ended, and a
  continuation started a second engine beside the first. The command line is compared with the output directory
  argument by argument, so a directory beside it whose name begins alike (`output_old`) is not taken for it.
- The restart input is written from the original input as the engine reads it. The groups are those the
  engine's READs find, one behind the other (`&INNBODY6`, `&ININPUT`, then `&INSSE`, `&INBSE`, `&INCOLL` as far as
  they are reached); each is read completely and written as it stood, with only the values of `KSTART`, `TCRIT`,
  `TCRTP0` and the overridden options replaced. The values were found by pattern, which a hand-written input
  could defeat: `TCRIT` with a Fortran `D` exponent (`TCRIT=1.5D+02`) kept its exponent, so a restart for 3 time
  units was written as `TCRIT=3.0D+02`; `kstart=1` in lower case was left as it was, which starts the run anew
  in its directory instead of restarting it; an option override went to a commented `KZ` line, or to the wrong
  option of a line with repeat counts; a stellar group the engine never read (out of its order) was read at the
  restart. A group that holds anything else than plain entries of its own variables is now refused before
  anything is written: a comment inside the group, a repeat count, a value left out, another exponent letter,
  an unquoted word, `&END` in place of `/`, a name the group does not have. So are an entry to be replaced that
  is not there once, an option that one `KZ` entry alone does not assign, and a span or a `tcrtp0` that is not
  finite and positive. `tcrtp0` is written with all its digits; six were kept. The inputs the package writes and
  ships are read, and their restart inputs are unchanged but for an option override, which now leaves the blanks
  of its `KZ` line as they are, and for `tcrtp0` (`TCRTP0=900.0` where `TCRTP0=900` was written). The example
  inputs of the engine are read as well. A run started from an input that is not gets a warning at its first
  launch, with the reason, instead of learning it when it is to be continued. An option override may be
  negative (`KZ(27) = -1`); it was refused.
- The particle numbers and intervals that the engine limits and the cost estimate need are taken from the
  `&ININPUT` group as the engine reads it: names in either case, and of an entry that stands twice the last.
  They were searched by name in capitals through the whole file, so for an input with `n=` in lower case the
  limits of the engine build went unchecked and no cost estimate was made, with which a refusing budget did not
  apply. `requested_stellar_parameters` reads a `Level` in double quotes; it gave no parameters for it, and the
  comparison with the engine's echo was skipped.
- A restart that repeats an interval keeps the escapers of the dump's own adjustment in `esc.11`. The engine
  removes them before it writes the dump, does not write them again, and stamps them with six significant digits.
  Where that stamp is rounded up (adjustment times of more than six digits, such as `DTADJ = 0.125` beyond
  t = 1000) the records went to `esc.11.tail` with the discarded interval; the cut is now taken at the dump time
  as the engine prints it. Escapers of a later adjustment that print the same stamp (an adjustment within one
  unit of the sixth digit after the dump) cannot be told from them and stay. In a run restarted that way before,
  the lost records are the leading ones of `output/discarded/segment_<k>/esc.11.tail` whose time is the start
  time of the next segment to six digits.
- The stop dump of a segment that ended at the engine's run-time limit (`tcomp`) is recorded (`stop_dump`,
  `t_end` of the segment). The engine prints no stop line there, and the record described a stop without a dump.
  A record closed from the stdout capture (`reconciled`) holds its stop dump and that dump's time as well.
- The `END RUN` line is read by field width (`read_energy_totals`, the restart join). From 10⁶ N-body time units
  on its three time fields touch, and both raised an `ArgumentError`. The join compares the END RUN time with the
  last checkpoint to the 10⁻⁸ time units of that field instead of a relative 10⁻⁷.
- A segment record written by 0.3.0 or 0.4.0 (no `status`) whose `completed` flag is unset is no longer taken for
  completed on the `END RUN` line of an earlier segment; its status is read from what follows that line.
- Duplicate removal in `coll.13` and `coal.24` across records of different versions: a segment recorded without
  the file sizes (by a version before 0.11.0) after one recorded with them now has what it repeats dropped from
  the earlier segments too; the inference looked at its own group of records only. For a segment recorded
  with the file sizes the cut at its restart time is taken at that time as each file prints it (`coal.24`:
  eleven digits; `coll.13`: in full) instead of a relative 10⁻⁹ beyond it; where what a segment repeats is
  inferred from the time stamps, the 10⁻⁹ stays. An entry of `segments` that is not a table no longer hides the
  restart after it, and a file size recorded inside a line (an interrupted write) is reported in a warning.
- A restart from a dump that has no line in the stdout capture takes the dump's time from the dump file. It took
  the time in the file name, which the engine rounds to the decimals of `DTADJ`: for a stop dump between two
  adjustments that moved the cut of the series files and of the duplicate removal by up to half that unit.
  Between two such dumps whose names carry the same rounded time, the times the files hold decide which is later.
  A segment that 0.11.0 recorded for such a dump keeps the rounded time, and the duplicate removal cuts there.
- The first segment records the sizes of `coll.13` and `coal.24` as zero. It recorded the sizes of files left in
  the output directory, which the engine deletes at a fresh start.
- The control of a merger whose clusters differ in mean stellar mass (possible since 0.11.0, with a total stated in
  cluster 1 or equal masses) has its N-body intervals (`tcrit`, `dtadj`, `deltat`, `dtplot`) scaled with the
  clusters weighted by their expected masses. The estimate of the merger's length unit weighted them by their
  star counts, which made the factor several times too large there (22.9 where the generator's own time units
  give 2.7, for 800 M☉ of equal masses beside 100 Kroupa stars; 3.5 now). Clusters of one mean stellar mass and
  intervals given in Myr are unchanged.
- `generate_merger_ic` validates the static black hole (`mbh`) of a configuration built in code as the loader
  does, and refuses an IMBH in the member template of a cluster complex. It wrote the first unchecked into the
  engine input and dropped the second without a word.
- The ADJUST reader accepts a last field with a three-digit exponent, which Fortran prints without its letter
  (`-7.678-157`). The guard against lines cut inside a number took such a field for a cut one: the value became
  `NaN`, and a line ending in a total energy of that form was skipped.
- The documentation stated in several places (the pages on multi-cluster mergers, the input files and the
  showcase, four docstrings) that the engine leaves the energy of a linearised tidal field out of its energy
  check, and in one that the generator refuses a tidal configuration with `qe < 0.01`. The first holds for an
  engine built without the `tidal-energy-total` amendment only, and the generator warns; the passages say so now,
  and so does the summary line of the energy-event analysis.

## [0.11.0] — 2026-11-26

Corrections from an audit of the pipeline, the readers and the generator against the code and the documentation.
Every realisation of the generator changes slightly (the radius scaling, under Changed), and the collision
catalogue, the GW catalogues and the IMBH events of runs post-processed with `binary_spans = false` change
(under Fixed): rerun `postprocess` on existing runs. Slurm chains submitted with 0.10.0 are finished with 0.10.0
or continued with `submit_restart`.

### Changed

- Cluster membership comes from the `cluster_blocks` that `merger_ic.toml` records (`merger_cluster_ranges`, new);
  the regular expression over `merger_summary.txt` (`parse_merger_summary`) remains for runs whose record lacks the
  key. Post-processing and figures no longer depend on the wording of the summary.
- `build.enable_hdf5` defaults to `false` (struct, `config.toml`, the showcase pipelines). The switch links the HDF5
  libraries without any effect on the engine's output, and the dependency check never looked for them, so the
  default build failed on a host without the HDF5 development packages.
- Slurm jobs run in the project the run was submitted from: the generated script calls `cluster_segment` through
  `julia --project=<project> -e …` and loads CairoMakie when the submitting session has it; `submit_run` and
  `submit_restart` refuse a run with figures from a session without it. `scripts/run_cluster_segment.jl` is
  removed; it resolved an environment inside the package tree, which an installation by URL does not allow. A chain
  submitted with 0.10.0 names that script in its `cluster/job.sbatch`: finish it with 0.10.0, or continue it with
  `submit_restart`, which writes the script anew.
- A `postprocess.data_dir` that is not named `output` receives its own derived tables and figures. They were written
  into its parent directory, and the merger figures were skipped because the figure layer looked for
  `<parent>/output`. A run's `output/` directory behaves as before, and a trailing separator on the path no
  longer moves the lookup of the run's `RUN_INFO.toml` into it.
- Generator: a flat `[merger.clusterK]` table with `imf = "equal"` refuses `bodyn` and `body1`, which it ignored;
  an IMBH given by `mass_fraction` is refused at generation when stellar evolution is on and its mass comes out
  below 100 M☉, as `imbh.mass` already was at load.
- Generator: a cluster is scaled to `rbar` about its centre of mass, the frame it is then placed in, so its
  half-mass radius before any Jacobi truncation equals `rbar` to rounding. The scaling was made about the model
  origin before the shift to the centre of mass, which left the realised radius off by about `0.35 N^{−1/2}` (2 % at
  `N = 256`, 0.25 % at `N = 2×10⁴`). Every realisation changes at that level, and the length unit `RBAR` of a
  single-cluster run now equals the input radius.
- `scripts/calibrate_estimators.jl`: a run narrowed by `--quick`, `--n`, `--reps` or `--models` writes into a
  temporary directory unless `--out` is given; it overwrote the shipped table in `assets/calibration/`.
- Documentation: the corrections the build makes to the engine source, the host-compiler probe and the handling
  of signals moved from the manual to a page of their own, Implementation notes.

### Fixed

- `binary_population.csv` follows `postprocess.population_projection_axis` and `population_r_tide_nb`. Both keys
  reached the pair-type and distribution series only; the population series was always projected along z and never
  cut at the tidal radius.
- The collision catalogue and the IMBH events no longer depend on the binary-span stage. With `binary_spans = false`
  (the default) `kicked_before` was `false` for every row and the GW mergers and recoils of an IMBH were missing,
  because only that stage read the event lines; the records a restarted segment wrote twice in `coll.13` and
  `coal.24` were removed only there as well, and the GW catalogues kept them unless that stage had run.
- The removal of those duplicates is exact for runs recorded with this version: each segment record carries the
  sizes of `coll.13` and `coal.24` at its launch (`record_offsets`) and whether the restart repeats an interval
  (`rerun`: not when it starts from the dump its predecessor wrote at a stop request or at `END RUN`), so every
  record has its segment, and a restart drops the earlier segments' records after its start. Before, the
  duplicates were inferred from time stamps that fall back, which kept the re-run of a segment killed after its
  last record and could drop real records when a restart wrote nothing before one from an earlier dump, or when
  the time stamps of one segment fell back. Segments recorded before keep that inference, with a segment started
  on the stop dump of its predecessor (or at the end of a completed one) taken for no re-run, each restart start
  used once, and a record printed at the restart time kept.
- A restart from a checkpoint written before the end of a run that stopped or ended without a dump of its own
  (`KZ(1) = 0`) moves aside the stdout and series records written after that checkpoint, as for a killed segment.
  Such a join was taken for a clean one because the checkpoint was the last dump of the capture, and the interval
  stayed in the files twice. A restart from the dump a run stopped on (also at the engine's run-time limit) or
  ended on, or from the checkpoint of its final adjustment, repeats nothing and is left as it is.
- A segment killed after `END RUN DEFERRED` (the engine defers its end while a triple, quad or chain subsystem is
  active) is recorded as killed, not completed, and the completion monitor no longer takes the deferral for the
  end of the run.
- Sweeps on devices: a continued point runs on the device the launcher assigns. The device was written into the
  point's configuration only, while a continuation loads the copy frozen in the run directory, so the engine kept
  the device of its first segment.
- `restart_simulation` refuses an explicitly named dump that is cut short, as `submit_restart` did.
- Readers: a bare `conf.3` sorts before the stamped snapshots (it sorted last); `read_lagr` stores an overflowed
  radius field as `NaN` with a warning (it threw); an ADJUST line cut short is skipped (one cut after `Q` gave an
  energy error and a total energy of exactly zero, one cut after `E` the energy without the binding of the pairs,
  one cut inside the value of `ETOT` a shorter number). A line of the engine's form must hold `ETOT` with a
  complete value; a field after it cut inside its value is left out.
- `control_merger_dict` sizes a member given by `density_ratio` by the ratio of the expected masses of the two
  parsed cluster specifications, the generator's own rule; it used the ratio of the star counts also when the
  clusters stated different total masses or different mass functions. It refuses a `density_ratio` the loader
  refuses (not positive, beside `rbar`, in cluster 1), which it ignored.
- The control has the merger's expected total mass, which the scaling of its N-body time intervals assumes: a
  total stated in cluster 1 (`mass_total`, `imf.target_mass`) becomes the sum of the clusters' expected masses and
  the particle mass of equal masses the mean stellar mass of the merger (that sum over the number of stars), also
  when the other clusters state none (before, every cluster had to state one, or the control was refused). A
  control of cluster 1's mass function without a stated total is refused when the clusters' mean stellar masses
  differ; it was written with cluster 1's mean mass for all the stars, a total mass off by the ratio of the means.
- `merger_ic.toml` records the IMBH specification in the table of its cluster, and `load_merger_ic_result` reads
  it back, also for a cluster with explicit masses; the record held only the realised IMBH bodies before. The
  bounds of the specification are checked with those of the cluster, so `generate_merger_ic` refuses an
  `IMBHSpec` given in memory that the loader would refuse, and a reload repeats neither the check nor its warning.
- Figures: a label of the form −1×10ⁿ is written `-10^{n}`, and a non-finite value no longer throws, in TeX and in
  plain-text labels, where a mantissa rounding to 10 also rolls over to the next power (`10×10⁻¹⁴` before); the
  remnant diagnostics the figure dispatcher computes for external data exclude the IMBHs, as the pipeline's do.
- Documentation: subscripts, engine names and file patterns written with `_` or `*` in running text were read as
  emphasis by the Markdown parser and garbled about 270 places of the API, manual and input-file pages (italics,
  inverted code spans, 20 unresolved links); they are code spans now. The manual, the README and the showcase page
  are corrected against the code in about forty places (unconditional product lists, the mode table, examples that
  used unexported names, calibration figures, `DETOT` described as relative).
- The IMF figure of the initial conditions draws the law of the clusters: the Kroupa segments, the exponent of a
  power law shared by all clusters, or no reference line (equal or explicit masses, mixed laws). It drew the Kroupa
  slopes whatever the IMF, including power-law clusters and equal-mass clusters with a seeded IMBH.

## [0.10.0] — 2026-11-16

A review of the physics against the literature, with fixes. Several outputs change meaning or scale, listed under
Changed; analyses made with 0.9.x should be rerun with `postprocess` on the existing runs.

### Changed

- Engine pin `v2026.07.27`: the static black hole of `[merger.mbh]` swallows a star whose Newtonian pericentre lies
  inside 8 GM/c², the parabolic capture radius of a Schwarzschild black hole (Kesden 2012,
  doi:10.1103/PhysRevD.85.024037); it was 4 GM/c².
- Sweep arms: an arm may set only merger keys the generator does not read (`merger.nbody6.*`, `merger.stellar.*`,
  `merger.mbh.*`, the output intervals and the twin keys) and no structural pipeline key (`simulation.runs_dir`,
  `merger.config_file`, `merger.enabled`); every other key is refused at load, where before an arm could change the
  initial conditions and the pairing check caught it only after the runs.
- Restart jobs: a consumed `cluster/restart.toml` is kept as `restart#k.toml` when a later restart is submitted,
  instead of being overwritten.
- Sweep driver: when the driver loop dies from an exception with workers registered, the exit hook ends the
  process with status 1 after stopping the workers, not 143 (the status of a termination by SIGTERM).
- Sweep driver: the pre-launch binary check covers every arm (an arm may select another build or binary name)
  and the stop margin is the largest over the base and the arms; before, both read the base configuration only.
- Perturbed twin: `twin_amplitude` is `0` or within `[1e-14, 1e-6]`, and the generator refuses a displacement
  that leaves the body unchanged in the `%.15e` columns of `dat.10` (an amplitude at the resolution, a body at
  the origin); before, the twin record could claim a displacement the file did not carry.
- `gw_snr` takes `rtol` (relative tolerance on ρ², default 10⁻³) in place of `n_time`: the time integral is an
  adaptive quadrature. Calls that passed `n_time` must drop it.
- `sweep_ensembles` returns one ensemble per arm and grid point, each row with its `arm`; `plot_sweep_ensemble`
  draws one arm (keyword `arm`, by default the first of the index).
- A rotating King profile is accepted for `0 < W0 ≤ 8` and a King profile for `0 < W0 ≤ 16`;
  `postprocess.relaxation_gamma` must hold two factors. Values outside are refused when the file is loaded.
- `validity.toml`: `max_abs_de_rel_excl_pairs` is replaced by `max_abs_d_ebin_rel`, the energy the regularised
  pairs exchanged with the cluster, which is what the old key held; `cumulative_rel` divides |DETOT| by the
  engine's own divisor of DE at the start, max(ZKIN, |ZKIN − POT|), in place of |ETOT(0)|, which holds the
  binding energy of the pairs (4.8 times the cluster energy in the binary showcase run).
- `validity_snapshots.csv`: the 2T/|W| column is `two_t_over_w`; it was `q_virial`, the name of T/|W| in
  `snapshot_integrals.csv`.
- `rho_core` of the remnant diagnostics is the density-weighted density Σρ²/Σρ (Casertano & Hut 1985); it was the
  largest sixth-neighbour density, 4.9 ρ₀ with 20 % scatter for a Plummer model, and is now taken over every bound
  star with the package's estimate (the engine fills its density column only inside max(r_h, 3 r_c)). `t_rho_max`
  moves with it. The engine's density column (M₅/r₆³, without 4π/3), which the core radius still uses, is converted
  to the package's M₅/(4π r₆³/3).
- The `kt` of the remnant diagnostics is 2K/(3n) with n the number of bound systems, as `hardness_scale`; it was
  divided by the star count. `n_hard_pairs` and `hardness_max` change for runs with pairs.
- Mass segregation: the tracer class is the `msr_n_tracer` most massive systems of the first snapshot (a regularised
  pair with its total mass), followed by the names of their members.
- The generator converts Myr intervals with the engine's time unit (3.15×10¹³ s per Myr, units.f); the N-body
  intervals in `merger.inp` are 0.18 % smaller and runs stop at the requested Myr of the engine's clock.
- Configuration: `ldc_export` and `gw_observer` without `gw_catalogues`, `binary_survival` without
  `binary_spans`, and a rotating King cluster with `segregation.method = "bdk08"` are refused at load; before,
  the stages did nothing and the segregation failed at sampling.
- The logged cost basis names its table and says when the built-in H200 rows estimate a CPU build.
- `config.toml` lists every `[postprocess]` key.
- The calibration table (`assets/calibration/`) is regenerated for the tangential dispersion about the mean
  streaming; the true β of the flipped Plummer model is 6 (512/(693π))² = 0.332.

### Fixed

- `gw_snr`: a binary that reaches 6GM/c² within the observation was integrated past its coalescence on a fixed
  time grid, which gave a wrong SNR (14 % low one year from coalescence at the catalogues' setting) or a
  `BoundsError`. The integral now ends at the coalescence.
- `lisa_psd` returned `NaN` above about 2.4 Hz with the confusion noise on, and with it the SNR of eccentric
  sources whose harmonics reach those frequencies.
- Rotation analysis: the dispersion of a shell is taken about its mean streaming velocity. It was taken about
  the mean Cartesian velocity, which counted the rotation as dispersion: `λ_R` and `v_rot/σ` were low by 7 and
  11 % for a maximal Lynden-Bell rotator, a cold ring gave `λ_R = 0.87`. The debiased amplitude uses the noise
  of a mass-weighted mean. The calibration table (`assets/calibration/`) is regenerated; its `rotation` rows
  change and no other.
- IMBH pairs: the density and dispersion of the dimensionless hardening rate are those at the influence radius
  (Sesana & Khan 2015), where the means inside it were used; `rho_infl_msun_pc3`, `sigma_infl_kms` and
  `h_dimensionless` of `imbh_pairs.csv` and of `imbh_pair_hardening` change.
- Seed ensembles of a sweep with arms combined the seeds of all arms in one band.
- The isolated control of a merger whose clusters give a total mass (`mass_total`, `imf.target_mass`) took
  the summed star count with the mass of cluster 1 alone; it now takes the summed mass.
- Lengths the engine writes in solar radii are decoded with the engine's solar radius (6.955×10¹⁰ cm) and
  parsec. The semi-major axes of `bev.82` were 2.8×10⁻⁴ too large, and with them the pair energies of the
  energy budget and, four times that, the Peters times of the catalogues.
- A King model with `W0` above about 18 was cut at 10⁴ King radii without notice; the solver now raises.
- Fifteen DOIs in docstrings, the manual and the input reference pointed at other papers; the LEGWORK citation
  named the wrong co-authors and equation numbers.
- `scripts/run_verif_suite.jl` exits with status 1 when a target fails; an interrupt that arrives during a log
  write is no longer swallowed.
- Documentation: the flagship triple starts at a point-mass virial ratio of 0.33 after the Roche truncation, not
  0.25; the equal-mass Lagrange triangle of `verif_triorbit` is an unstable equilibrium (e-folding time 14 Myr),
  and its late asymmetry is not a fault of the velocities; the Kroupa mean mass over 0.08-100 M☉ is 0.574 M☉;
  the `moe2017` branch of the massive binaries is documented.
- Λ_MSR, Λ̃_MSR and Γ_MSR built their trees on stars, so the components of a massive regularised pair entered
  joined by an edge of their separation: with five of twenty tracers in pairs and no segregation Γ_MSR was 10.6.
  The trees are built on systems.
- `radial_profile`: σ_t was taken about the shell's mean tangential vector, which vanishes for rotation over a
  spherical shell, and drove β negative; it is taken about the mean azimuthal and polar streaming.
- λ_P took the energy of the bound set with the mass and angular momentum of the stars alone when IMBHs were
  seeded.
- Seeded IMBHs moved the system off its centre-of-mass frame (net momentum 1.5×10⁻⁴ of Σm|v| in the IMBH pair
  case); the system is centred after they are added.
- Energy budget under KZ(14) = 3 and 5: the tidal work ETIDE of the engine's total is a channel, where the
  residual drifted by the whole tidal work. The mass budget counts losses from its first snapshot; a NaN total
  in the first row no longer makes every residual NaN.
- The hard/soft boundary of the pair-type and distribution series is kT = ⟨m v²⟩/3 (Heggie 1975), as in
  `hardness_scale`; the unweighted dispersion counted hard binaries as soft by a factor ⟨m⟩⟨1/m⟩.
- Energy budget: ETIDE, DETOT and the ADJUST-sourced channels enter only at snapshots that coincide with an
  adjustment; between adjustments they are NaN, where the values of the previous ADJUST line were used.
- λ_P with seeded IMBHs takes the energy of the stellar systems (pair internal energies left out).
- `max_abs_d_ebin_rel` counts intervals with DE = 0.
- `esc.11`: the header line is not counted as unparseable, short lines are counted, and glued exponents are read.
- Power-law sampling from zero refuses exponents ≤ −1, and exponents large enough to overflow are integrated from
  the upper end.
- `merger.inp` writes `TCRIT` with six decimals; two decimals moved the stop time by up to 0.075 Myr.
- `moe2017`: the companion probability integrates the mass-ratio law from `q_min`; with `q_min = 0.5` it gave the
  binaries of q > 0.1 squeezed into [0.5, 1]. The power-law integral and quantile are exact at exponent −1.
- `population_frame = "milone"` with a projected core radius beyond R_h: the core region ends at R_h, with a
  warning, where the middle region was inverted.
- The escaper and event readers count the lines they cannot parse and warn once per file; an unparseable TIDAL
  echo warns instead of becoming zero tidal terms. Glued Fortran exponents (`1.08726-157`) in ADJUST and event
  fields are read.
- A sweep point without its stdout capture returned its Lagrangian radii in N-body units labelled pc and Myr;
  the series is left out, as the others are.
- Sweep CSV cells with a carriage return are quoted; the rotating King model cache is locked.
- Documented: the isolated control is not Roche-truncated (995–999 bodies against 737–802 per merger point in
  the showcase sweep); under `rt_mode = "fixed"` the partial-disruption fits of Guillochon & Ramirez-Ruiz (2013)
  act as a scaled prescription, and the loader warns.

## [0.9.2] — 2026-11-05

### Changed

- Engine pin `v2026.07.26` (fork): the coalescence test at the onset of a Roche episode is the BSE contact
  condition at periastron (the inherited test coalesced every pair whose stars did not touch, 87–94 % of the Roche
  episodes of the massive-binary ladders, and no accretion phase was ever reached); the largest body mass
  survives the first adjustment, so the KS pairs of the first adjustment interval keep their perturbers (every
  pair was advanced unperturbed until the second adjustment; a Kozai–Lidov cycle lagged by one DTADJ); a body at
  rest under a constant force gets a finite start-up step under `KZ(40) = 0` (a cold system moved under its
  initial forces); an output between adjustments carries the output time in the `conf.3` header; the SSE, BSE
  and collision parameters are broadcast on MPI builds. The N1k test input is bit-identical in its Lagrangian
  radii and adjustments; runs with KS pairs in their first adjustment interval change from that interval on,
  and runs with stellar evolution and binaries from their first Roche episode on.
- Engine regression suite: the cold-start and first-interval perturber tests are plain tests (the engine defects
  are corrected); the Pythagorean assertions stay marked broken.

## [0.9.1] — 2026-11-05

### Fixed

- Sweep driver: a point stopped by its wall budget is launched again within the entry only when its worker exited
  cleanly; a worker that failed before it opened a segment was launched again until the job's time limit.
  `max_segments` bounds the segments on record, across entries, and is documented so.
- Engine regression suite: the engine's `#3` counters are summed over the output intervals (the engine resets them
  after every output; the last interval alone was read), every run must end with `END RUN` and without an
  energy-check halt (the engine exits with status 0 after `CALCULATIONS HALTED`), and a backend without a CPU
  build skips the suite instead of erroring.
- Paired comparison: an undefined margin (a chaos floor without two finite twin differences, or an explicit
  chaos margin without a twin) leaves `p_equivalence` as `NaN` and warns, instead of testing against a margin of
  zero; a series whose times are not strictly increasing is refused; `plot_paired_shifts` no longer fails on a
  single-seed row (its Holm p-value is `NaN`), and the band legend of `plot_paired_differences` lists only the
  bands drawn.

## [0.9.0] — 2026-11-05

### Added

- Arms of a sweep: `[sweep.arms.<name>]` tables of quoted dotted keys addressing the merger TOML (`"merger.…"`) or
  the point's pipeline TOML (`"pipeline.…"`) form the outermost axis; every arm runs every grid point and seed from
  the same seed, so the arms are paired (build, thread count, numerical keys, perturbed twin, restart-chained).
  Points of a CPU arm take no device slot. `[sweep] max_segments` launches a point stopped by its wall budget again
  within the entry, up to that many segments. The index and, for sweeps with arms, the summary carry the arm.
- Perturbed twin: `[merger.output] twin_amplitude` (relative displacement δ ≤ 10⁻⁶ of one body, after every other
  step of the generation) and `twin_body` (default the first single star); `merger_ic.toml` records `[twin]` and the
  SHA-256 of `dat.10` (`meta.dat10_sha256`).
- Paired comparison of the arms of a sweep: `paired_comparison(sweep_dir; reference, observables, t_settle_myr,
  margins, α)` pairs every point with the reference arm's point of the same seed (identical initial conditions
  verified by the `dat.10` hashes, twins excepted), averages the difference of each observable over a window per
  seed, and tests the arm's shift for equivalence within a margin (two one-sided tests) and for a difference
  (paired t test), with Holm's correction over the table; the margin defaults to twice the chaos floor of a twin
  arm. `write_paired_comparison`, `paired_shift`, `holm_adjust`.
- N ladder: `n_ladder(base_merger, output_dir; n_total, seeds, sweep)` writes per rung a merger TOML, the base with
  the cluster sizes replaced (split exactly in the base's ratio), and a seed-ensemble sweep TOML, so the rungs differ
  in `N` alone: equal-mass bodies given by the cluster mass (`mass_total`, `target_mass`), fixed half-mass radii and
  orbit. Bases with another IMF, a body mass given as `particle_mass`, stellar evolution, primordial binaries, an
  IMBH or the complex mode are refused. Validation block V3-B under `input_files/campaign/validation/v3_b/`: King
  W0 = 6, 10⁵ M☉, 1 pc, rungs 2.5×10⁴ … 8×10⁵ with 8, 4, 4, 2, 1, 1 seeds in a base and a twin arm, 50 N-body units.
- Block collector: `block_comparison(runs; …)` computes the paired comparison over an explicit run list (named
  tuples `(; arm, seed, run_dir)`, optionally `grid`) with the rules and columns of `paired_comparison`;
  `block_runs(ledger_csv, runs_root; block, statuses)` resolves the members of a campaign block from the run ledger,
  `sweep_runs(sweep_dir)` the completed points of a sweep; `block_ensembles(runs)` gives the percentile ensembles
  per arm, and `write_block_tables(out_dir, runs)` writes the comparison, the ensembles (`write_block_ensembles`) and
  a member sidecar as CSV.
- Calibration report: `paired_difference_series` (sweep or run list) gives the time-resolved mean paired difference
  of every arm with its standard error over the seeds; `plot_paired_differences` draws it against the equivalence
  margin, `plot_paired_shifts` is the forest plot of the window-mean shifts with their intervals and verdicts
  (marker shape and colour), `calibration_figures` draws both per observable, and `write_calibration_table` writes
  the table as a booktabs LaTeX `tabular`.
- Engine regression suite (`test/test_engine_regression.jl`, run with `NBODY6_BINARY_TESTS=1`): the convergence
  order of the Hermite scheme over an η ladder and the drift of linear and angular momentum, an isolated e = 0.9
  binary over 10³ orbits on the perturbed and unperturbed KS paths, a Kozai–Lidov triple on the KS and merger paths,
  the start-up step of a cold triple, and the Pythagorean three-body problem through the chain, each against its
  closed form or a converged reference integration. Known engine defects are recorded as broken tests.

### Changed

- Engine pin `v2026.07.25` (fork): coalescences in models where every star is in a pair no longer halt with an
  energy change of NaN (`ROCHE COAL` stand-in), and the block-step list searches no longer match an index on the
  wrong level (a SIGSEGV after cascades of common-envelope coalescences in one block); the first Lagrangian radius
  of an empty single or binary set and the zero-kick diagnostic are corrected. Results of other runs are unchanged
  (bit-identical on the N1k test input).

### Fixed

- Generated initial conditions no longer depend on the Julia thread count: the virial pair sum runs over a fixed
  set of 64 row chunks added in a fixed order. Before, `dat.10` agreed only to round-off (relative 10⁻¹⁴ in the
  velocities) between a sweep worker and a Slurm segment with a different `JULIA_NUM_THREADS`, so the `dat.10`
  hashes of two paired arms differed and `paired_comparison` refused the pair. ICs generated by earlier versions
  differ from the new ones at that round-off level.

## [0.8.0] — 2026-11-04

### Added

- Stellar-evolution option set in `[merger.stellar]`: `option_set` (`"level"` or `"baseline"`, Level C with the
  moderate pulsational pair-instability fit `psflag = 2` of Leung et al. 2019, DOI 10.3847/1538-4357/ab4fe5,
  Eddington-limited accretion `eddfac = 1` and the momentum-conserving kick `kmech = 1`) and the keys
  `pair_instability`, `remnant_mass`, `winds`, `electron_capture`, `bh_kicks`, `kick_mechanism`, `ns_kick_sigma`,
  `ecsn_kick_sigma`, `eddington_factor`, `bh_accreted_fraction`, written into `&INSSE`, `&INBSE` and `&INCOLL`
  and validated on load (refused under `kz19 < 3` or Level `"0"`). Unset keys write nothing, so existing
  configurations generate byte-identical inputs. `merger_ic.toml` records the written groups and the full set the
  engine holds (`[stellar_options]`), `merger_summary.txt` the written values. `stellar_namelist_values`,
  `stellar_parameters`, `requested_stellar_parameters` (public), `read_stellar_echo`, `check_stellar_echo`.
- Every simulation segment compares the engine's echo of the SSE/BSE/collision parameters with its input file and
  kills the engine at start-up on a mismatch or an `invalid Namelist format` report, after which the stage raises;
  the engine's `READSE` otherwise continues with the Level values silently. The segment records `stellar_echo`
  and `stellar_echo_mismatches`.
- Sweep re-entry: `resume_sweep(cfg, sweep_dir)` and `run_sweep.jl --sweep-dir=<dir> --resume` (enter or re-enter)
  continue a sweep whose driver was ended. Every point's state is read from its own run record: complete points are
  skipped, `halted`/`watchdog`/`stalled` ones kept, all others relaunched through `continue_sweep_point`, which
  resumes an interrupted run from its last dump. The index counts the driver entries.
- A sweep driver passes a SIGTERM on to its workers and waits for them to stop their engines with a dump, so a
  sweep job's early Slurm signal reaches the engines; before, the workers were signalled only at the time limit.
- Restart jobs: `submit_restart(run_dir; t_end | t_end_myr | tcrit_extra, dump, kz, engine, dry_run)` and
  `run_cluster.jl <run_dir> --restart …` submit a chain whose first segment restarts an ended run from a dump
  (extensions beyond the end time, halted or stalled runs from an earlier dump); `restart_pipeline` is the
  pipeline form of `restart_simulation`.
- Validation-campaign configurations under `input_files/campaign/validation/`: `p0` (bring-up of a Slurm GPU node:
  clone, CUDA build for `sm_90`, smoke run on both devices) and `p1` (5×10⁴ King cluster with 5 % binaries on the
  production option set; continuous arm as a sweep job, restart-chained arm as chains).

### Changed

- The science templates under `input_files/clusters/` use `option_set = "baseline"`.
- A resume continues to the run's end time: the input's `TCRIT` or the later end a restart segment was given, so an
  extension persists through its chain.

### Fixed

- Every new engine segment clears the pipeline's completion stamp. A run post-processed after a `killed` or `failed`
  segment kept the stamp through its later segments, and a Slurm chain then stopped after the first stopped one.

## [0.7.0] — 2026-11-03

### Added

- Merger epochs (`merger_epochs`, `MergerEpochs`): the contact of two progenitors (Roche-lobe overflow of a
  self-bound core, Eggleton 1983, DOI 10.1086/160960), the coalescence of their most-bound cores in phase space
  (`δs < 2`, Han et al. 2018, DOI 10.1093/mnras/stx2792) and the dissolution of a shredded progenitor, as separate
  detectors (`contact_index`, `core_index`, `dissolution_index`), and the regime of every snapshot, progenitor and
  pair (`regime_label`: `detached`, `interacting`, `coalescing`, `settled`, `dissolved`, `satellite`). The pipeline
  writes `merger_epochs.csv` and `pair_separation.csv`; the thresholds are the `[postprocess]` keys
  `merger_min_members`, `merger_contact_lagrangian`, `merger_core_delta`, `merger_core_n`,
  `merger_dissolved_fraction` and `merger_coalescing_tcr`, validated on load.
- `regime` columns in `remnant_diagnostics.csv`, `progenitor_budget.csv` and `validity_snapshots.csv`; `t_contact`
  and `t_core` in the header of `remnant_diagnostics.csv` and in `[stages]` of `validity.toml`; contact, core
  coalescence, main progenitor and mass ratio of every join in `merger_tree.csv`.

- The merger figures consume the epochs: the separation figure marks the contact, the core coalescence and every
  join of the merger tree, ends each pair's line at its core coalescence and continues it as the offset of the two
  centres against the centre-noise floor; the structure, virial, density-profile and velocity-dispersion figures end
  a progenitor's series at its retirement and shade the interacting and coalescing regimes; the remnant figures start
  at the core coalescence. The separation figure takes the pipeline's coalescence result and epochs instead of
  evaluating them again with default settings.
- `cluster_structure`, `per_cluster_virial` and `cluster_profiles` take the epochs and return `NaN` rows for a
  progenitor from its core coalescence or dissolution on (`cluster_profiles` with `retired = :remnant` profiles its
  stars about the remnant centre instead); their presence thresholds follow `merger_min_members`.
- The documentation assets of the showcase page and the README are rendered again from the 2026-11-02 runs with the
  figure code of this release (`docs/src/assets/PROVENANCE.md`).

### Changed

- Engine pin `v2026.07.24` (fork): a bound KS pair with a semi-major axis below 10⁻³ RMIN that lies below 0.01 of
  the chain scale enters a chain as a dormant c.m. body under any option set (the engine's inert-binary path was
  restricted to KZ(26) < 2 and KZ(27) > 0, so under the chain slow-down such a pair was resolved by the chain
  integrator, whose consistency then grew geometrically until a lifetime cut); the chain is terminated and the pair
  renewed when a member comes within 30 semi-major axes of it, and a chain-inert pair with a distant single intruder
  goes to the merger check instead of a chain. Closes roadmap item 9.33.

- The remnant quantities of `remnant_diagnostics` (core radii, core density, half-mass radius, rotation, spin
  alignment, segregation) are `NaN` while the system is `detached` or `interacting`: before the core coalescence they
  measured the denser progenitor, the orbital motion and the gap between the bodies. `mask = false` restores the
  evaluation at every snapshot. The spin alignment refers to the orbital angular momentum of the most-bound cores at
  the last snapshot before the core coalescence instead of the initial orbit.
- `progenitor_budget` evaluates the mixing fields (`aplus2`, the D statistics) only from a progenitor's core
  coalescence on and measures `r_h` about the remnant centre there; masses, counts and removals are unchanged.
- The merger tree joins two clusters under the group rule of `coalescence_time` (they share a connected group of
  the coalescence test from then on) instead of requiring each pair to stay within its own threshold; for a complete
  merger the last join coincides with the centre coalescence.
- The pipeline evaluates `coalescence_time` and the epochs once and hands them to the remnant diagnostics, the
  progenitor budget, the merger tree and the validity record (`coalescence`, `epochs` keywords).
- Validity record: the pericentres of a pair are searched up to its own core coalescence, each pair with a pericentre
  gets its `coalescence_phase` window up to that epoch (to its last snapshot when it never coalesces), and the mixing
  stage starts at the core coalescence.

### Fixed

- Casertano & Hut (1985) is cited with DOI 10.1086/163589; the documentation describes the members of a progenitor
  in the global bound set and its density centre, and the showcase quotes the coalescence of `equal` at 5 Myr.

## [0.6.6] — 2026-11-02

### Changed

- The initial-condition figures (`plot_merger_ic`, the walkthrough page) follow the figure standard of the
  simulation figures: every projection frame is set by the mass quantile of each coordinate (half of the fraction the
  snapshot frames leave outside) rather than by the outermost star, so a flat configuration gets a wide box with no
  empty rows and a sampler tail no longer sets the scale; a data-free band above the data holds the projection
  label; systems above `density_min_n` particles are drawn as surface-density maps with the snapshot colour scale;
  particle markers are capped at the data-marker size; the velocity arrows span at most 12 % of the frame over at
  most 400 stars; the radial profile takes √N shells.

## [0.6.5] — 2026-11-02

### Changed

- The flagship showcase case is a triple merger: three King clusters of 25 000 stars at the vertices of an
  equilateral triangle of side 10 pc, each on a sub-virial rotating orbit (virial ratio 0.25 of the three point
  masses), followed for 50 Myr (`input_files/showcase/flagship_merger.toml`, explicit placement). The README montage
  and animation come from it; every documentation asset was re-rendered from the five showcase cases run on
  2026-11-02 at engine pin `v2026.07.23` (`docs/src/assets/PROVENANCE.md`).
- `merger.nbody6.iserks` must be `0`: the engine's parallel KS branch of an MPI build (a block of more than `iserks`
  pairs) does not exchange the energy bookings and the stellar states changed inside the KS routines between the
  ranks, so every rank integrates every pair, as the shipped inputs have always requested.
- The energy-tolerance floor of tidal configurations (`merger.nbody6.qe ≥ 0.01` with `kz14 > 0`) is a warning rather
  than a refusal: engines built by this package book the tidal energy in every mode (the amendment for linearised
  fields, fork v2026.07.23 for the Galactic field), so the usual tolerance applies; the warning names the builds that
  still need the floor.

### Added

- Gated engine test of the tidal-work bookkeeping: a Plummer sphere of 2048 stars on the solar circle (`kz14 = 5`)
  must keep its running energy error below 1.2×10⁻⁵ over 2.8 time units (the leak of v2026.07.22 gave 2.6×10⁻⁵).

## [0.6.4] — 2026-11-02

### Changed

- Engine pin `v2026.07.23` (fork): under `KZ(14) = 3` and `5` the tidal work per regular step no longer carries the
  force of the neighbours whose list membership changed during the step (the SIMD and GPU corrector took its pre-tide
  copy of the regular force before the lost-neighbour correction). The energy check of a Plummer sphere on the solar
  circle drifted by −4e-6 per half time unit with a systematic sign, 1.5 times the booked tidal energy; it is at the
  level of the isolated control now, with the dynamics unchanged. Closes roadmap item 9.9b.

## [0.6.3] — 2026-11-02

### Changed

- Engine pin `v2026.07.21` (fork): the chain's consistency guard rebuilds the position-indexed mass arrays of the
  ordering it restores (`CHMASS`, the mass block of `SWITCH`); without them `TRANSX` divided one member's momentum by
  another's mass, and an IMBH restored into a star's former position left the chain at 128 times its speed (the halt
  of the second fb01 realisation of the I3 set at 3488.2 NB, deterministic on every restart from the 3485.0 dump).
  The guard's tolerance is 1e-3 of the chain energy (was 1e-2): healthy returns stay within 1e-5, a breakdown grows
  geometrically, and the restore books the inconsistency of the last accepted return (DE 3e-4 against 1e-2 at the
  termination of that chain).
- Engine pin `v2026.07.22` (fork): a merged hierarchy keeps the original large-perturbation limit of 0.25 in the
  KS integrator (upstream's 0.1 ran before the merger block, whose own apocentre criterion never applied between
  0.1 and 0.25); the merger of an IMBH triple with a star bound inside its outer orbit was created and ended 378
  times within 0.02 N-body units.

### Fixed

- `restart_simulation` and `resume_run` never take the dump the engine writes after `CALCULATIONS HALTED` as the
  default restart dump: it holds the state that failed the energy check, and a restart from it died at once with
  SIGFPE on the I3 runs of 2026-10-31. The newest checkpoint before the halt is taken instead.

## [0.6.2] — 2026-11-01

### Changed

- Engine pin `v2026.07.20` (fork): the chain's consistency guard restores the chain ordering and slow-down state with
  the state vector (a restore of the vector alone was as inconsistent as the degenerate state it replaced); a deferred
  chain request is verified by the names of its bodies before it is carried out; for a binary–binary chain with an
  inert second pair under `KZ(27) ≤ 0` the second pair's c.m. index was reduced twice, after which three unrelated
  stars were chained under the c.m. of the IMBH pair (both halts of the second-realisation I3 runs on `v2026.07.19`;
  the replays from their last checkpoints run on with DE ≤ 10⁻⁵).

### Added

- `restart_simulation(run_dir; kz = Dict(index => value), engine = :backend)`: option overrides written into the
  restart input (the engine re-reads `&ININPUT` at `KSTART = 2`) and the run's binary copy replaced by the configured
  backend's build (the previous copy kept as `<binary>.<commit>`), both recorded in the segment record
  (`kz_overrides`, `engine`); a run halted by an engine defect, or run without few-body regularisation, continues
  from its last dump on the fixed tag or with the chain switched on.

### Changed

- Manual: the IMBH section states the few-body regularisation a seeded IMBH needs and the validated option set.

## [0.6.1] — 2026-10-31

### Added

- `input_files/verification/imbh/i3p_plummer8192_imbh_fb0_chain_s2_*.toml` and `_fb01_chain_s2_*.toml`: second
  realisations (seeds 9311, 9313) of the chain-set I3 IMBH configurations.

### Changed

- Engine pin `v2026.07.19` (fork), the chain with an IMBH: the three-body stability test falls back to the
  Mardling & Aarseth (2001) criterion below the mass-ratio validity of Mardling's 2008 algorithm (an IMBH binary with
  stellar companions, m/M = 0.008, was judged unstable at every call, so its hierarchies never reached the merger
  path and stayed in the chain); a chain whose integrated energy departs from the energy of its coordinates by more
  than 1 % is terminated from the state of its last consistent return (the six-body chain of the I3 run degenerated
  between two returns, 7×10⁻⁴ time units after forming — the energy halts and the stall of the chain-set I3 runs);
  a chain membership lives at most 200 crossing times, the unit being the longer of the energy crossing time and the
  free-fall time of the chain's size. Every six-body chain termination placed its members
  about the origin at rest and wrote the first member's state to another body (the member names and indices
  shared one array); the names have their own array now. Also: a KS pair diving through the static black hole's tidal range within one
  period is terminated on the tide (its members were never disrupted before), and the IMBH output no longer reads
  an undefined index when the IMBH is a KS component without neighbours (SIGSEGV of long IMBH runs). The fresh fb01
  chain run halted on `v2026.07.18` at 415.2 N-body times exactly as on 2026-10-29; from its last dump the pinned
  engine turns the halting triple into merged hierarchies and runs on with |DE| ≤ 7×10⁻⁴ per interval.
- The generator's IMBH warning is reversed: it warns on `KZ(15) = 0` with a seeded IMBH (the Hermite scheme then
  integrates the IMBH binary's encounters at sub-au separations) and no longer on `KZ(15) > 0`.

## [0.6.0] — 2026-10-31

### Changed

- The generator warns when a seeded IMBH meets few-body regularisation (`KZ(15) > 0`): in the I3 validation runs
  chains and merged hierarchies holding an IMBH of 0.014 of the mass halted the run on the energy check (two of two
  runs; none without the IMBH). `kz = {15 = 0}` keeps the IMBH's encounters in KS.
- `gw_merger_catalogue` and `collision_catalogue`: a coal.24 merger counts for both of its names in the
  `generation` of later events. `coal.f` gives the remnant the name of the progenitor with the larger initial
  mass, which the record does not carry; the absorbed body is a ghost and its name does not recur, so either
  name continuing marks the remnant. Before, a remnant that took the second name started its next merger at
  generation 1.
- Engine pin `v2026.07.18` (fork), from a review of the new engine code: a disruption corrects the force
  polynomials of all other bodies and books the star's energy as a mass loss (`EMDOT`, before `ECOLL`); KS pairs
  inside the black hole's tidal range are perturbed by it; the PN state of a KS pair follows its renumbering at a
  termination; an output between two adjustments no longer leaves the external potential energy out of the check.
  The 4096-star verification run ends at DETOT −1.8×10⁻⁶ (−5.3×10⁻⁶ before).
- Engine pin `v2026.07.17` (fork): growth of the static black hole (below).
- Engine pin `v2026.07.16` (fork): with `[merger.mbh]` and stellar evolution the energy of mass lost by winds,
  supernovae and envelope ejection includes the black hole's potential (a 4096-star Kroupa cluster with a 2000 M☉
  black hole drifted to DETOT 8×10⁻² over 20 Myr without it, 3×10⁻³ with it).
- Engine pin `v2026.07.15` (fork): long runs on the CPU force libraries no longer die of SIGSEGV when a kept
  escaper reaches about 255 N-body units from the centre, where the library's padding particle entered its
  neighbour list (two of the I3 validation runs, at 804 and 1313 N-body times).
- Engine pin `v2026.07.14` (fork): the work of the post-Newtonian terms is booked as their part of the KS energy
  integration, so the energy check closes exactly; with `v2026.07.12` and `.13` a compact binary inspiralling under
  `post_newtonian = "full"` inside a cluster left about 4×10⁻⁴ of its radiated energy in the check and halted the run.
  The start-up no longer loops when a star far outside an untruncated Plummer sphere finds no admissible neighbour
  radius.
- Engine pin `v2026.07.13` (fork): the static massive black hole below (`KZ(44)`).
- Engine pin `v2026.07.12` (fork): a body at exact rest gets a finite first step (the start-up abort in
  `SORT_TLIST` with a step of 2×10⁻³¹⁴ is gone; the generator's speed floor for a seeded IMBH stays), and the
  post-Newtonian terms of compact KS pairs below.
- Engine pin `v2026.07.10`: the Peters decay of compact KS pairs is accumulated
  at every check from the elements of that interval and applied as sums
  (`GWACCUM`; an encounter that changes e no longer charges the interval before
  it at the new rate: on a planted fly-by raising e from 0.50 to 0.66 the first
  application removed 3.85 times the correct Δa with the previous tag and 1.00
  with this one), and the block-step list stays consistent at an escaper's
  removal (a duplicated index after the removal of a freshly kicked remnant
  corrected one particle twice with a zero step and spun the run in `CORE`
  without output, the stall of the showcase sweep point of 2026-10-23).
  Restart dumps written by earlier tags cannot be restarted with it.
- Source layout: the orchestration modules (platform, install, telemetry,
  run, resume, cost, cluster, GPU validation, sweeps, external
  post-processing) live under `src/pipeline/` and the diagnostics derived
  from the output (potential and integrals, budgets, structure, binaries,
  remnant, validity, gravitational-wave observables, ensembles) under
  `src/analysis/`; the core types, configuration, utilities and the figure
  interface stay at `src/`. No name or interface changed.
- Seeded IMBHs no longer enter the stellar estimators of `remnant_diagnostics`
  (new keyword `exclude_names`, filled by the pipeline from the IC record):
  they stay in the bound set, but the core radius, density, half-mass radius,
  rotation, segregation tracers and snapshot pairs are those of the stars, with
  local densities computed among the stars instead of the engine's column, whose
  neighbour sums include the IMBH. The core radius of `imbh_trajectory` likewise
  uses the stars' own densities. With the engine column the cusp around a 1 %
  IMBH dominated the density weights and the core radius came out a factor of
  ten small.
- `IMBHPair` rows carry the influence radius (the radius about the pair's centre
  of mass enclosing twice its mass in stars) with the one-dimensional dispersion
  and mean density of the stars inside it; `imbh_pair_hardening` rows add their
  window means and the dimensionless hardening rate `h_dimensionless` (Sesana &
  Khan 2015). The two CSV products gain the columns.

### Fixed

- `plot_merger_ic`: the IMF figure of a configuration with a single stellar mass (equal-mass clusters without a
  seeded IMBH) failed with zero-width bins and a NaN tick position, which ended the pipeline after a complete run;
  it now draws one bar on a factor-of-two window, without the Kroupa reference slopes.

### Added

- `input_files/verification/imbh/i3p_plummer8192_imbh_fb0_chain_*.toml` and `_fb01_chain_*.toml`: the I3 IMBH
  configurations with few-body regularisation (`KZ(15) = 2`, hierarchical mergers, slow-down, chain diagnostics).
  The KS-only pair of 2026-10-29 failed for one reason: with `KZ(15) = 0` the hard IMBH binary's three-body
  encounters fall to the Hermite scheme at sub-au separations (one run stalled at its hardening event, the other
  leaked 7 % of the binary's binding energy per adjustment interval); a restart of either from its last dump with
  the chain switched on passed the failure point with |DE| ≤ 10⁻⁵.
- `IMBHState.r_core_out_pc` (column `r_core_out_pc` of `imbh_trajectory.csv`): the Casertano–Hut core radius of the
  stars without those inside the IMBH's influence radius (stellar mass 2 M• about it). The Bahcall–Wolf cusp there
  carries the largest densities and sets `r_core_pc`; on the I3 Plummer run with an IMBH of 0.014 of the mass the
  estimate without it gives r_c/r_h = 0.276 at 5–15 t_rh(0), against 0.27 in Table 2 of Trenti et al. (2007), while
  the cusp-dominated one gives 0.10.
- `[merger.mbh]`: a static massive black hole at the origin of a single isolated cluster (engine fork
  v2026.07.13, `KZ(44) = 1` and the `&INMBH` namelist; keys `mass_msun`, `softening_pc`, `rt_mode`,
  `r_acc_pc`, `partial`, `beta_full`, `response`). It acts on every body as a fixed point mass, on KS pairs as
  a tidal perturbation, and its potential enters the energy; a single star whose orbit about it reaches the
  disruption radius within a step is removed at the pericentre passage with its energy booked as a mass loss
  (`TDE`, `TDE PLUNGE` inside 4 G M/c²), or, with `partial = "gamma43" | "gamma53"`, stripped by the fraction
  of Guillochon & Ramirez-Ruiz (2013) and kept (`TDE PARTIAL`). The disruption radius is fixed (`r_acc_pc`) or
  stellar, R★ (M/m★)^{1/3} under stellar evolution. The generator rescales the stellar velocities to the
  isotropic Jeans equilibrium with the black hole by default. On a parabolic test orbit the disruption falls at
  the analytic pericentre time to 3×10⁻⁵, and the energy check across the removal closes to the integration
  error of the approach, about 10⁻⁵ of the star's kinetic energy at pericentre.
- `[merger.mbh] accretion_fraction` (engine fork v2026.07.17, `FACC`): the black hole grows by that fraction of every
  disrupted or stripped mass and by the whole of a plunging star; 0, the default, keeps its mass fixed. With 1 on the
  4096-star verification run the black-hole mass of every event equals the initial mass plus the accreted masses,
  and the energy error is unchanged (DETOT −5.6×10⁻⁶).
- `read_tde_events`, `TDEEvent`, `tde_summary`, `write_tde_events` and the `[postprocess] tde` stage (default
  on): the events of the engine stdout in `tde_events.csv`; `tde_rate_series` (events and mass removed per time
  bin) and `plot_tde_events` (cumulative events by kind and the penetration factor of every event, drawn by the
  dispatcher).
- Observer-dependent GW catalogue (`gw_observer_catalogue`, `[postprocess] gw_observer` with
  `gw_observer_distance_kpc`, `gw_observer_t_obs_yr`, `gw_observer_seed`, product
  `gw_observer_catalogue.csv`): the last record of every compact pair at a chosen luminosity distance with its
  Planck 2018 redshift, drawn ecliptic position, inclination, polarisation and phase, the observed f₂₂ and the
  LISA SNR at the drawn inclination of the detector-frame binary.
- `[merger.nbody6] post_newtonian = "off" | "full"`: with `"full"` the generated input sets `KZ(43) = 7`, the
  1PN, 2PN and 2.5PN relative accelerations of Blanchet (2024) in every perturbed KS step of a bound pair of
  two neutron stars or black holes (seeded IMBHs included) above a pericentre compactness m/(c²q) of 10⁻⁶.
  Such steps run without KS slow-down and replace the orbit-averaged Peters decay, which unperturbed pairs
  keep; the key requires `KZ(27) = 3` (`binary_physics = "full"` or a `kz` override). On a planted 30 + 30 M☉
  binary the periastron advance agrees with an independent integration of the same equations to 5×10⁻⁴, the
  2.5PN decay follows Peters (1964) to 10⁻⁶ (circular) and 3×10⁻⁴ (e = 0.9), and the engine's energy books to
  4×10⁻⁵ of the radiated energy at the merger.
- LISA signal-to-noise ratios: `lisa_psd` (Robson, Cornish & Liu 2019 instrument curve with their Galactic
  confusion noise for 0.5, 1, 2 or 4 yr) and `gw_snr`, the sky- and orientation-averaged SNR of LEGWORK
  (Wagg et al. 2022) integrated over the Peters track of the observation, which reduces to the stationary
  harmonic sum; SDSS J0651+2844 at 1 kpc gives 139.8 over 4 yr (published 140). The compact- and
  escaped-binary catalogues gain `snr_lisa_kpc` (ρ × D at 1 kpc, 4 yr, e ≤ 0.99, f₂₂ in 10⁻⁵–1 Hz).
- Engine pin `v2026.07.11` (fork): the `KZ(24) = 3` flag route for a list of up to 16 massive black holes named by their `dat.10` index, `mbh.45` rows ending with the body name under both routes, the list kept across restarts, a missing black hole dropped with a warning after a restart.

- Gravitational-wave strains: `peters_mathews_g` (Peters & Mathews 1963),
  the LDC 22-mode amplitude `gw_amplitude_ldc`, the harmonic and
  characteristic strains of LEGWORK (`gw_harmonic_strain`,
  `gw_characteristic_strain`) and `gw_harmonic_frequency_derivative`; the
  compact- and escaped-binary catalogues gain `amp_ldc22_kpc`, `h2_avg_kpc` and
  `hc2_kpc` (h × D at 1 kpc), and `[postprocess] ldc_export` writes the
  quasi-circular pairs as an LDC galactic-binary table
  (`write_ldc_galactic_binaries`, keys `ldc_distance_kpc`, `ldc_e_max`,
  `ldc_seed`).

- IMBH diagnostics (`[postprocess] imbh`, on by default, inert unless
  `output/merger_ic.toml` records a seeded IMBH): `imbh_trajectory` (offset and
  velocity about the stellar density centre, core and half-mass radii of the
  stars, KS partner), `imbh_wandering` with the Brownian predictions
  `brownian_rms_plummer` (Chatterjee, Hernquist & Loeb 2002) and
  `brownian_rms_core` (Lin & Tremaine 1980; Merritt 2005) and the
  `effective_mass` ⟨m²⟩/⟨m⟩, `imbh_companions` and `imbh_companion_summary`
  (the most bound two-body companion per snapshot, exchanges, longest
  residence), `imbh_events` (tidal disruptions, collisions, coalescences, GW
  mergers and recoils, escape) and `read_mbh45` for the engine's `mbh.45`, whose
  `DEN`, `RIJMAX` and `VSIGMA` columns are documented as unusable. Products
  `imbh_trajectory.csv`, `imbh_wandering.csv`, `imbh_companions.csv`,
  `imbh_events.csv`. Figures `plot_imbh_wandering` (distance from the stellar
  centre of mass and density centre over r_c and r_h, the windowed rms offset
  against the Plummer and harmonic-core predictions) and `plot_imbh_companions`
  (a and e of the bound companion by identity, KS state and IMRI candidates);
  the pipeline draws both when the IMBH products exist. Several IMBHs (the
  flag route, up to 16, `imbh.names` of the run record) are analysed one by
  one: the products carry an `imbh_name` first column, the figures are drawn
  per IMBH (`imbh_wandering_<name>`, `imbh_companions_<name>` when there are
  several), and `imbh_pairs` with `imbh_pair_summary` follow the two-body
  state of every IMBH pair (separation, ε, a, e, Kepler period, Peters time,
  KS state; product `imbh_pairs.csv`). The companion search applies the KS
  perturbation criterion: the most bound candidate is accepted only when its
  perturbation γ by the other nearest stars stays below `gamma_max`
  (`bound_gamma_max` in the pipeline), and `IMBHCompanion` records γ in
  `gamma`. `imbh_pair_hardening` fits the hardening rate s = d(1/a)/dt with
  its standard error and K = de/d ln(1/a) over the bound rows of a pair,
  whole span or windows, and `hardening_rate_dimensionless` gives
  H = s σ/(G ρ) (Quinlan 1996; Sesana & Khan 2015); product
  `imbh_pair_hardening.csv`.
- IMBH seeding of the generator (`[merger.clusterK.imbh]`, `IMBHSpec`):
  `mass` or `mass_fraction`, `placement` (`"centre"`, `"offset"`),
  `velocity` (`"rest"`, `"equipartition"` after Merritt 2005, `"explicit"`),
  `response` (`"rigid"`, `"jeans"`) and a recorded `spin`. The `kz24` route
  (`[merger.nbody6] imbh_route`, `imbh_output_dt_myr`) writes the IMBH as the
  last body of `dat.10`, sets `KZ(24) = 1` and repeats its state on the
  engine's `IMBHINIT` line in the engine's units, so the overwrite of particle
  N is an identity. The `flag` route (engine fork ≥ v2026.07.11) seeds one
  IMBH per cluster, up to 16, as the last bodies of `dat.10` in cluster order,
  sets `KZ(24) = 3` and writes the lines `NIMBHS DTBH` and the IMBH names
  after `&INSCALE`; `imbh_route = "auto"` takes `kz24` for one IMBH and
  `flag` for several (`resolved_imbh_route`). Refused: several IMBHs under
  `kz24`, more than 16, `flag` without an IMBH, a `KZ(24)` override,
  M•/M_stars > 0.05, M•/⟨m⟩ < 20, below 100 M☉ under stellar evolution and,
  there, `KZ(27) < 3`; `escapers = "remove"` warns. `merger_ic.toml` records
  the first IMBH under `[imbh]` with `route`, `names`, `clusters` and every
  IMBH in the array of tables `bodies`; `merger_summary.txt` has one `IMBH:`
  line per IMBH. `read_mbh45` reads the body name that ends the `mbh.45`
  records from fork v2026.07.11 on (`MBHRow.name`).
- Rotating King profile of the generator: `profile = { type = "rotating_king",
  W0, omega0, axis }` samples the Einsel & Spurzem (1999) model
  (`sample_rotating_king`, solved once per `(W0, omega0)`), rotates its
  angular momentum onto `axis` (`[0, 0, 1]` prograde under `KZ(14) = 1, 2`),
  scales and virialises it like the King profile, writes the model's and the
  realised λ and specific angular momentum to `merger_ic.toml`
  (`clusterN.rotation`, `rotation_moments`) and refuses primordial mass
  segregation; `model_density` gives its angle-averaged profile.
- `[merger.nbody6] gw_recoil` (`"off"`, `"fit_q"`, `"nr_fits"`,
  `"test_1e4"` → `&INBSE kicktype`), `bh_spin` (`"zero"` … `"mesa"` →
  `bhspinfl`, the unseeded draws warned) and `escapers` (`"remove"` or
  `"keep"` → `KZ(23)` 2 or 0); any recoil needs `stellar.kz19 ≥ 3`.
- Collision catalogue (`[postprocess] collision_catalogue`, default `true`):
  `collision_catalogue` tags every collision of `coll.13` (the product keeps
  the heavier star's name) and coalescence of `coal.24` with the progenitor
  cluster of each star from `merger_summary.txt`, the primordial-pair,
  mixed-origin, kicked-before and generation flags; `collision_summary`,
  `write_collision_catalogue` (`collision_catalogue.csv`).
- Survival statistics of binary lifetimes (`[postprocess] binary_survival`,
  default `false`): `event_table` from the spans on the age or the cluster
  time axis (delayed entry, the open ends censored, end classes as causes),
  `kaplan_meier` with the Greenwood variance and log–log intervals,
  `nelson_aalen`, `aalen_johansen` cumulative incidence with its variance,
  `turnbull` for interval censoring, `logrank_test`, `cox_snell_residuals`,
  and the products `binary_survival.csv`, `binary_incidence.csv`.
- Figures of the binary programme (CairoMakie extension): `plot_binary_timeline`
  (span bars by origin with end-class markers and censoring), `plot_binary_population_series`
  (f_b and f_M per shell with binomial bands), `plot_survival_curves`
  (Kaplan–Meier steps with censor ticks and a number-at-risk strip) and
  `plot_gw_planes` (a–e plane with Peters coalescence-time contours, f–e
  plane with the LISA and ground-based bands); the pipeline draws the first,
  second and fourth when the spans, the population series and the catalogues exist.
- The compact-binary catalogue keeps one row per decay application (the
  decision line is dropped when its KSTIDE line is present; `decision_lines = true`
  keeps both) and records the event kind (`record_kind`).
- Replica configuration of Gavagnin, Mapelli & Lake (2016) run M2ρ0.25 at
  reduced particle number (`verification/replicas/gavagnin2016_m2rho025`,
  explicit parabolic encounter).
- Gravitational-wave catalogues (`[postprocess] gw_catalogues`, default `false`):
  `compact_binary_catalogue` (one row per Peters-application line, NS/BH BINARY
  line or `bev.82` record of a pair of white dwarfs, neutron stars or black
  holes: masses, chirp mass, elements, GW frequencies, Peters, Mandel and
  circular coalescence times, eccentricities and times at 10 mHz and 10 Hz,
  band residence times, channel from the covering span),
  `escaped_binary_catalogue` (one row per `BINARY ESCAPE` of a compact pair,
  with the escape mode, the Peters evolution and the state at an observation
  epoch) and `gw_merger_catalogue` (one row per compact coalescence of
  `coal.24` joined with the last decay line and the recoil line: trigger
  elements, kick, retention, generation). `band_residence` and
  `eccentricity_after` evolve a state along the Peters track
  (`peters_semi_major_axis`); keys `gw_band_hz`, `gw_t_now_myr`.
- Binary pair types, hardness and element distributions:
  `binary_pair_type_series` (`binary_pair_types.csv`: MS–MS, MS–evolved,
  MS–WD, WD–WD, NS–any, BH–BH, BH–star, other and untyped pairs, the hard/soft
  split against the ⟨m⟩σ² of the systems inside the half-mass radius, median
  a, e and q per shell and census level) and `binary_distribution_series`
  (`binary_distributions.csv`: histograms of log a, e, q and log |E_b|/⟨m⟩σ²
  per snapshot and level); stages `binary_pair_types`, `binary_distributions`.
  The population frames gain `"projected_rh"` and `"milone"` (the three
  projected regions of Milone et al. 2012 with the core radius from the
  projected number-density profile), a `population_projection_axis` and a
  tidal filter `population_r_tide_nb`.
- `[merger.clusterN.binaries.massive] model = "moe2017"`: the joint
  period–mass-ratio–eccentricity distribution of Moe & Di Stefano (2017) with
  the inner-binary sampler of Moe's code (period table per primary mass, twin
  excess, small- and large-q power laws, eccentricity law with the turnover
  of `ecc_turnover`), the primary mass clamped to 0.8–40 M☉ with a count of the
  clamped primaries; `moe2017_integrals` reproduces the published companion
  frequencies and the 0.41/0.96 inner-binary fractions.
- `PowerLawIMF` (`imf = { type = "powerlaw", alpha = 2.35, bounds = [lo, hi] }`):
  a single power-law mass function sampled by the inverse cumulative
  distribution, `powerlaw_mean_mass`; the Salpeter populations of the
  published two-cluster replicas.
- `solve_rotating_king`, `sample_rotating_king`, `rotating_king_moments`,
  `RotatingKingModel`: the rotating King model of Einsel & Spurzem (1999),
  `f ∝ (e^{−βE} − 1) e^{βΩ₀J_z}`, solved self-consistently by a Legendre
  expansion and under-relaxed iteration, with exact velocity sampling at every
  position (speed by rejection against the King law, azimuthal angle by the
  closed-form inverse); model units `r_K = σ = 1`.
- Replica configurations of published two-cluster mergers under
  `input_files/verification/replicas/`: Priyatikanto et al. (2016) models
  notide, draco1, draco2 and draco5 (2 × 2048, Plummer, Salpeter 0.15–50 M☉,
  10 pc circular orbit in the solar-neighbourhood tide) and de la Fuente
  Marcos & de la Fuente Marcos (2010) q = 1 pairs (2 × 4096, S₀ = 10 pc,
  e₀ = 0 and 0.6) with their single-cluster control of 8192 stars.
- `simulation.stall_timeout` (default `0`, off): a stall watchdog armed after
  the first adjustment beyond t = 0. When neither the stdout capture grows nor
  a new restart dump appears for that wall-clock time, the engine is asked to
  stop, terminated if it has not stopped the same time later, and the segment
  is recorded as `stalled`; `resume_run` refuses such a run and a cluster job
  chain ends on it. An engine whose block time stalls on a collapsed step
  otherwise runs without output until its wall budget is spent.
- Readers of the engine's binary, few-body and gravitational-wave output.
  `read_binary_events(path)` reads `out1000` in one pass into a
  `BinaryEventLog`: KS episodes (`KSEvent`: NEW/END KSREG, NS/BH BINARY),
  chain, triple and quad regularisations (`FewBodyEvent`), stable hierarchies
  (`HierarchyEvent`), exchanges, the termination diagnostics of the fork
  (`TerminationEvent`), Peters decay steps, GW mergers and recoil, BSE
  braking (`GWEvent`), escapes of binaries and hierarchies
  (`BinaryEscapeEvent`), mass-loss terminations and kicks (`MassLossEvent`),
  tidal circularisation and capture (`TidalEvent`) and Roche-lobe overflow
  (`RocheEvent`), each record with its line, adjustment interval and time.
  File readers: `read_ks_pair_listing` (`bdat.9`), `read_wide_pair_listing`
  (`bwdat.19`), `read_hierarchy_listing` (`merger.84`), `read_hierarchy_log`
  (`hiarch.12`), `read_collision_log` (`coll.13`), `read_coalescence_log`
  (`coal.24`), `read_cmbody_log` (`cmbody.26`), `read_binary_stage_log`
  (`binev.17`), `read_degenerate_log` (`degen.4`), `read_escaped_binary_log`
  (`escbin.31`), `read_hardest_binary_log` (`hbin.39`). Formatted records are
  read by their FORMAT's field widths (`read_fixed`), since the engine glues
  fields together; values the engine prints under a wrong label or unit are
  stored under their true meaning, as each record type documents. The
  `GR CAPTURE` and `GR FLYBY` lines of hyperbolic NS/BH passages (engine fork
  v2026.07.8) are `GWEvent` kinds `:gw_capture` and `:gw_flyby`.
- Physically bound pairs and their spans from snapshots (`bound_pairs`, `bound_spans`, `BoundPair`,
  `BoundSpan`, `write_bound_spans`): mutual most-bound pairs whose apocentre perturbation by the nearest bodies is
  below 0.1, or whose dominant perturber is the bound outer body of a Mardling & Aarseth (2001) stable triple,
  plus every KS pair of the snapshot; spans over the snapshot sequence bridge single misses of a pair that stays
  bound, with interval-censored formation and end times. The stage `[postprocess] bound_spans` (default `false`; `bound_gamma_max`, `bound_n_miss`) writes
  `bound_spans.csv`.
- Gravitational-wave observables of a binary: `gw_inspiral_time` (Peters 1964 orbit average by singularity-free
  quadratures of the time factor, `gw_time_factor`, exact to 10⁻⁶ against the reference table and to 768/425 as
  e → 1, checked against an integration of the Peters equations), `gw_inspiral_time_mandel` (Mandel 2021 fit),
  `gw_zwick_factor` (the 1PN-recalibrated factor of Zwick et al. 2020, reported separately), `gw_enhancement`,
  `chirp_mass`, `orbital_frequency`, `gw_frequency` (f₂₂, Wen 2003 peak, pericentre) and
  `eccentricity_at_frequency` (the eccentricity and time at a reference frequency along the Peters track).
  QuadGK is a new direct dependency (it was already in the dependency tree).
- Binary census (`binary_census`, `CensusSpan`, `write_binary_census`): the union per pair of the overlapping or
  adjacent engine-regularised and bound spans, with both levels' limits and counts, the origin of the earlier and
  the end class of the later level; written as `binary_census.csv` when both span stages run.
- Binary population series (`binary_population_series`, `BinaryPopulationRow`, `write_binary_population`,
  `stellar_type_map`; `[postprocess] binary_population`, off by default, writes `binary_population.csv`): at every
  snapshot and for both census levels (KS pairs; bound pairs), the binary fractions by systems, stars and mass, their
  binomial error and a q-restricted fraction in a primary-mass window, over all radii and per Lagrangian or r/r_h
  shell about the shrinking-sphere centre, for all stars and per stellar class (binaries by the class of the
  primary, star and mass fractions per object) with the types of `sev.83`/`bev.82`.
- Two-cluster orbits (`orbit_mode = "kepler"`) by pericentre or apocentre, absolute or in units of the
  half-mass radius of cluster 1 (`[merger.orbit]` `pericentre`, `pericentre_rh`, `apocentre_rh`; one size key
  per config), oriented by `orbit_normal` (the direction of the orbital angular momentum; default [0, 0, −1],
  the earlier layout) and `apocentre_angle`. `[merger.output] truncate_radius_rh` truncates every cluster at a
  fixed multiple of its own half-mass radius instead of the orbit-dependent Jacobi radius; the cluster key
  `density_ratio` derives the half-mass radius of cluster N ≥ 2 from its mean density relative to cluster 1;
  `[merger] seed_streams = "per_cluster"` gives every cluster its own random stream, so progenitors are
  identical across an orbit grid. `merger_ic.toml` (schema 4) records the resolved apocentre, a, r_p, the
  period, orbital energy and angular momentum, j_orb, the Peebles spin parameter, v_p/σ₁, the Roche-lobe
  filling at apocentre and the truncated mass per cluster (`two_cluster_orbit_quantities`). Existing
  configurations generate the same `dat.10` and `.inp` as before.
- Cluster complexes (`orbit_mode = "complex"`, `[merger.complex]` with a member template
  `[merger.complex.member]`, `ComplexSpec`): member masses equal or from dN/dM ∝ M^−β, half-mass radii from a
  constant or the Marks & Kroupa (2012), FROST-CLUSTERS (Rantala et al. 2024) or Dobbs et al. (2022) size–mass
  relation with optional log-normal scatter, centres in a uniform sphere, a truncated Plummer distribution with
  Aarseth–Hénon–Wielen velocities, a Goodwin & Whitworth (2004) box fractal with inherited velocities or a
  filament, and the bulk velocities scaled to a target virial ratio of the members as softened point masses, with
  an optional solid-body rotation about +z. Every member has its own random stream; the record holds the realised
  Q, E, L and Peebles λ of the centres. The derived control of a merger configuration (`control_merger_dict`)
  resolves the new orbit size keys and `density_ratio`.
- Primordial mass segregation (`[merger.clusterN.segregation] method = "bdk08"`, `degree` S ∈ [0, 1];
  `SegregationSpec`): the scheme of Baumgardt, De Marchi & Kroupa (2008) on the systems before virialisation —
  energy-ranked phase-space slices of the unsegregated Plummer or King model handed out by cumulative mass — with
  the partial ordering of McLuster (Küpper et al. 2011, Eq. A1); the mass-density profile is preserved. Configurations
  without the table generate the same files as before.
- Massive primordial binaries (`[merger.clusterN.binaries.massive] model = "sana2012"`, `MassiveBinarySpec`): the
  stars above `m_min` are paired first with the period, mass-ratio and eccentricity power laws of Sana et al. (2012),
  the partner taken from the star list (`pairing = "pool"`, the IMF multiset kept) or given the mass q m₁
  (`"replace"`); the low-mass keys then apply to the remaining stars below `m_min`. `roche_fill_max` truncates the
  period and eccentricity laws of every pair so that neither component fills more than that fraction of its Roche
  lobe (Eggleton 1983) at periastron, with the engine's ZAMS radii at `merger.stellar.zmet` (`zams_radius`, the
  Tout et al. 1996 fit of SSE). Configurations without the new keys generate the same files as before.
- Complexes from one star list and their controls: `[merger.complex] imf_partition = "global"` draws one star
  list from the member IMF and deals it out to the members (`ExplicitMassesIMF` carries a member's stars), so the
  IMF realisation is the same across arms; `control = "monolithic"` (C-E: one virial Plummer cluster of the same
  stars with the complex's total energy) and `control = "cold"` (C-cold: the same energy and global virial ratio)
  replace the complex by its control for the same seed; the record holds the matched E and Q. With primordial
  binaries the control's energy differs from the target by the internal energy of its re-drawn pairs.
- Tidal frame of generated configurations: under `kz14 = 1, 2` the engine integrates in the frame rotating
  with the circular Galactic orbit (Ω along +z) and takes the `dat.10` velocities as velocities in that frame.
  `[merger.tidal] velocity_frame = "inertial"` (the default) writes v − Ω × r, `"rotating"` keeps the sampled
  velocities as they are. A Kepler pair whose apocentre reaches its pair Jacobi radius is refused (warned
  above half of it); `tidal_frame_rotation`, `pair_jacobi_radius`, `to_rotating_frame!`. The IC record gains Ω,
  the apocentre over the pair Jacobi radius and the bound 4u·max|x|/RS0 on the FP32 regular-force error from the
  coordinate offset, warned above 10⁻⁴.
- Binary spans from the event records (`binary_spans`, `BinarySpan`,
  `write_binary_spans`): the KS episodes of each pair of component names,
  joined when the gap is at most `n_p` periods or a chain or hierarchy holding
  both components covers it, with the origin (primordial by the name-parity
  rule, reformed, exchange, dynamical with GW or tidal capture and three-body
  sublabels), the end class (GW merger, stellar merger, collision, escape,
  exchange, supernova disruption, flyby, disruption, unresolved, censored)
  and the elements of the opening and closing records.
- `binary_physics = "inherited" | "full"` in `[merger.nbody6]`: the
  few-body and binary options of the generated input. `"inherited"` (the
  default) keeps the block written so far, without the chain, stable
  hierarchies or the gravitational-wave decay of compact pairs.
  `"full"` writes the set adopted for the binary programme: chain and
  hierarchies (`KZ(15) = 2`, `KZ(30) = 2`), slow-down `KZ(26) = 2`, Peters
  decay with sequential tides `KZ(27) = 3`, `KZ(28) = 1`, Roche transfer
  `KZ(34) = 2`, the hierarchy census `KZ(18) = 1`, binary records also
  without primordial pairs `KZ(8) = 2`, the binary event files `KZ(9) = 3`
  and KS event lines `KZ(10) = 2`; it requires stellar evolution. Explicit
  `kz` keys override either set; `KZ(18) ≥ 2` (the engine's primordial-triple
  generator) is refused and `KZ(46) > 0` (per-binary custom output) warns.
- `capacity` section of the validity record (schema version 2): the
  headroom of the engine's SIMD irregular-force library (KS pairs beyond
  `NBIN0 + 100` overrun it) and of the merger table of stable hierarchies
  (`MMAX − 1` entries), with a verdict. `AdjustRecord` gains `nmerge`,
  `DiagnosticsData` gains `nbin0` (from the `&INDATA` echo), and the build
  record's `engine_limits` gains `MMAX`.
- Validity record of a run (`validity_record`, `validity.toml`,
  `validity_snapshots.csv`): energy, mass and angular-momentum checks with a
  verdict, bound-set convergence, the snapshot cadence against the crossing
  and relaxation times, the windows that exclude snapshots from equilibrium
  estimators (violent relaxation, pericentres, coalescence phase), the times
  of virialisation, kinematic relaxation and mixing, the calibrated bias and
  scatter of the tracked estimators at the bound star count, and the masking
  rules; ten `[postprocess]` keys (`validity`, `validity_*`) hold the
  thresholds. `load_calibration` and `calibrated` read the shipped
  calibration table.
- Wall time of every post-processing stage in `results[:timings]`, the log
  and `RUN_INFO.toml` (`[pipeline.postprocess_seconds]`).
- `RemnantDiagnostics` keeps the per-pair density-centre separations and
  thresholds of the coalescence test (`coalescence_pairs`,
  `coalescence_separation`, `coalescence_threshold`).
- `rotation_analysis(...; peebles = false)` skips λ_P and its pair sum.
- Angular-momentum budget (`angular_momentum_budget`, `angular_momentum.csv`):
  the internal angular momentum of the stars (about their centre of mass,
  invariant under the engine's centre-of-mass corrections) closed against
  escapers, newcomers, stellar mass loss and the kicked remnants named by
  the engine's events, by exact set differences, with the angular-momentum
  content `l_scale` as the reference of the residual, the rotation of the bound set inside its Lagrangian
  radii and per initial-mass class about one spin axis (`spin_axis` of
  `rotation_analysis`), and the elapsed relaxation times `∫dt/t_rh`;
  `[postprocess]` keys `angular_momentum`, `mass_class_edges`,
  `mass_class_n_min`.
- Equipartition mass of Bianchini et al. (2016) (`equipartition_fit`,
  `equipartition_series`, `equipartition.csv`); keys `equipartition`,
  `equipartition_bin_width`, `equipartition_n_min`.
- Merger tree and per-progenitor budget for multi-cluster runs
  (`merger_tree`, `progenitor_budget`, `merger_tree.csv`,
  `progenitor_budget.csv`): persistent pairwise joins with union–find, the
  exact mass split of every progenitor into present, removed and shed mass,
  and the mixing of its bound members in the product; `coalescence_time`
  returns the pair list and the presence matrix; key `merger_tree`.
- Engine source amendments `tidal-energy-total` and `tidal-energy-total-mpi`:
  the whole-system call of `xtrnlv.F` is restored in the energy evaluation
  for a linearised tide (`KZ(14) = 1, 2`), so that the potential energy of
  the field enters `ETIDE`, the engine's total and its energy check, and the
  external virial term enters `Q`, as in the original NBODY6; the
  post-processing then treats the engine's `DE` of such a run as an error
  measure (`engine_energy_valid(mode; tidal_energy_amended)`, from the
  build record copied into the run).
- `scripts/calibrate_estimators.jl`: bias and variance of every estimator
  versus N on the static models, seeded with `StableRNGs`, written as the
  versioned table `assets/calibration/estimators.csv` with its sidecar
  `estimators.toml`.
- Static test models, each with a known answer for one estimator:
  `sample_plummer_om` (the Osipkov–Merritt Plummer sphere,
  `β(r) = r²/(r² + r_a²)`, `r_a ≥ 0.75 a`), `lynden_bell_flip!` (rotation
  by sign flips, `⟨v_φ⟩ = (2p − 1)⟨|v_φ|⟩`), `stretch_positions!` (axis
  ratios `q`, `s`) and `rank_masses_by_energy!` (energy-ranked mass
  segregation of degree `S`).
- Centre: `shrinking_sphere_centre` returns the centre with the radius and
  membership of the final set and the centroid noise
  `radius/√(5 n_eff)`.
- Core radius from the number density next to the mass density
  (`r_core_number`), and the core density (`rho_core`).
- `lagrangian_grid`: the 18 engine fractions by mass or number, masked
  where fewer than `n_min` effective particles lie on either side, with the
  binomial noise of every radius.
- `radial_profile` errors on the dispersions and the anisotropy, and
  logarithmic density shells merged to a least membership (`r_log`,
  `rho_log`, `n_log`).
- `relaxation_times` (half-mass and core relaxation times for two
  Coulomb-logarithm factors, crossing time) and `local_relaxation_time`.
- Mass segregation: the median-edge ratio `Λ̃_MSR` and the geometric-mean
  ratio `Γ_MSR` next to `Λ_MSR`, over a scan of tree sizes.
- Rotation: sign-flip null floors of `v_rot`, `λ_R` and `λ_P`, the
  debiased shell amplitude, the analytic floor `0.295/√N_eff` and the
  Bianchini rotation-curve fit (`v_peak`, `r_peak`).
- Shape, segregation and mixing (`ShapeShell`, `shape_tensor`,
  `projected_ellipticity`, `aplus`, `two_sample_d`, `mixing`): axis ratios
  from the iterative unweighted shape tensor, projected ellipticities, the
  A⁺ index with a jackknife error, the two-sample D with its null floor,
  and the mixing of two tagged populations.
- `core_collapse_markers` (smoothed minimum of the core radius, maximum of
  the core density) and the pair-based markers of the remnant diagnostics.
- `local_density`, the Casertano–Hut density on a k-d tree, and the
  snapshot binary finder (`snapshot_pairs`, `SnapshotPair`,
  `reconcile_pairs`): mutually bound neighbours joined most bound first,
  with a tidal filter, hardness and the comparison with the KS pairs.
- Twenty-five `[postprocess]` keys for the thresholds of these estimators:
  `centre_n_stop`, `centre_stop_fraction`, `centre_n_floor`,
  `centre_shrink`, `lagr_n_min`, `profile_nbins`, `profile_n_min_sigma`,
  `profile_n_min_beta`, `profile_n_min_density`, `density_neighbours`,
  `msr_n_tracer`, `msr_scan`, `msr_n_random`, `msr_n_random_small`,
  `msr_n_small`, `msr_seed`, `msr_threshold`, `rotation_n_min`,
  `rotation_nbins_max`, `rotation_n_null`, `shape_n_min_shell`,
  `shape_n_min_enclosed`, `pair_k`, `pair_tidal_factor`,
  `relaxation_gamma`.

### Changed

- The restart input carries the `&INSSE`, `&INBSE` and `&INCOLL` blocks of
  the original input after `&ININPUT`: the engine reads them again at a
  restart, and without them non-default stellar, binary-evolution and
  collision parameters reverted to the Level defaults.
- `resume_run` and `restart_simulation` read the subsystem counter `NSUB` from
  the header of a dump and do not restart from one written while a triple,
  quad or chain was active: such a dump does not hold the subsystem, and the
  engine crashes on it. `resume_run` takes the previous restartable dump with
  a warning; `restart_simulation` does the same by default and refuses such a
  `dump` named explicitly. Builds before `v2026.07.6` wrote one at a
  run's end and at an energy-check halt.
- The exact potential runs on the CPU as a threaded, vectorised loop over
  tiles; the potential of a set on itself visits every pair once. At 10⁵
  bodies on 8 threads it takes 1.9 s instead of 9.2 s, and it agrees with the
  previous kernel to 10⁻¹⁵ (summation order). The KernelAbstractions kernel
  remains as the device form.
- The angular-momentum budget no longer computes λ_P for every Lagrangian
  fraction and mass class, a pair sum per call that it did not use.
- The engine is cloned from the package's fork,
  [PaulGoG/Nbody6PPGPU-beijing](https://github.com/PaulGoG/Nbody6PPGPU-beijing),
  at the tag `v2026.07.9` by default (`install.source_url`,
  `install.ref`; the shipped pipeline configurations pin the same tag). The
  fork's branch `main` (named `campaign` until its tags `v2026.07-campaign.1`
  to `.6`; later tags are `v2026.07.N`) carries the three source amendments and the CUDA 13
  helper headers as commits on upstream v2026.07, and no longer tracks the
  outputs of `configure`, so a build from it records the amendments as found
  in place and its `backend_commit` is clean (an upstream checkout reports
  `-dirty` after every `configure`). `deps/engine/amendments.toml` and
  `deps/cuda/` remain for a build from an upstream checkout. The fork also
  corrects engine defects the amendments did not cover: an output interval
  without a short exact binary expansion no longer hangs the run at its first
  output; the end-of-run, STOP-file and halt dumps are written whatever
  `NCOMM`, on a fixed unit; the `COMMON SAVED` line prints its values under
  their labels; `configure` finds `nvcc` under `--with-cuda`; more than 32
  OpenMP threads no longer abort the AVX build; and the supernova-ghost and
  `lagr.7` fixes of upstream `dev` are included. From `campaign.4` the
  Milky-Way potential mode (`KZ(14) = 5`) runs: escapers and mass changes no
  longer carry the absolute Galactic potential into the energy bookkeeping,
  and the NFW and bulge jerks are corrected. From `campaign.5` the
  gravitational-wave decay of compact KS pairs under `KZ(27) > 2` follows the
  Peters equations: decay below a relative change of 10⁻⁴ per step is
  accumulated instead of discarded, the KS slow-down is included, the decay
  is integrated over the accumulated interval and applied at any orbital
  phase (an unperturbed eccentric pair gained eccentricity at every
  application, merged early or reached e > 1), the stellar-evolution look-up
  no longer applies it a second time, and a decaying pair is no longer
  treated as a chaotic binary; the speed of light is 299 792.458 km/s instead
  of 3×10⁵ km/s. Runs with `KZ(27) ≤ 2` are unchanged, and restart dumps of
  earlier builds cannot be read by `campaign.5`. From `campaign.6` chain
  regularization (`KZ(15) > 0`) runs: five FORMAT statements that gfortran
  rejects at run time are repaired (the first binary–binary chain ended every
  run); a run reaching its end while a triple, quad or chain is active
  terminates the subsystem and ends at the next adjustment (`END RUN
  DEFERRED`) instead of writing a dump that crashes the restart; a dump
  skipped during a chain is written at its end also under `KZ(2) = 1`; the
  limit on tiny chain steps acts per chain and terminates the chain, not the
  run; `KZ(26)` survives the absorption of an inert binary; and `MIX` no
  longer overwrites the `&INSSE` `nsflag`. From `v2026.07.7` a body inside
  a perturbed KS pair whose step has collapsed no longer stalls the block
  time (the pair is terminated), and every mass change of a KS component
  corrects the KS orbit and books its energy: below 10⁻⁸ N-body mass units the
  binding energy of a hard pair changed without a counterpart, which in a
  metal-poor cluster of 10⁴ stars cost up to 7×10⁻³ of the cluster energy per
  adjustment. From `v2026.07.8` a hyperbolic passage of two neutron stars or
  black holes radiates the quadrupole energy of the passage at its pericentre
  and is captured when that exceeds the orbital energy (`GR CAPTURE`,
  `GR FLYBY` lines), and small mass changes in KS pairs of merged hierarchies
  are booked as well. From `v2026.07.9` a merged hierarchy terminated by `SEARCH` is restored by `RESET`; the
  time offset of `KZ(35) > 0` shifts the reference epochs of the gravitational-wave decay of KS pairs; the KS
  slow-down factor applies once after a re-initialisation by that decay; `ROCHE` no longer applies a second
  decay to compact pairs under `KZ(27) > 2`; a FORMAT statement of a chain diagnostic is repaired; and the second
  component of a pair in `bev.82` evolves with its own main-sequence time. The fork's `NOTICE.md` lists
  the corrections by tag and states the provenance, the credit and the
  licensing. An existing
  engine checkout under `install.install_dir` is reused as it is; set
  `install.reinstall = true` once to replace an upstream checkout with the fork.
- `remnant_diagnostics` takes `settings::PostprocessConfig` instead of
  `n_massive`, `n_random`, `seed`, `lambda_threshold`, `nbins` and
  `overlap_factor`.
- `RadialProfile` has new trailing fields, and its kinematic shells are of
  equal membership; the figures are unchanged.
- `RotationProfile` and `RemnantDiagnostics` have new trailing fields, and
  `remnant_diagnostics.csv` has new columns and header scalars (a
  minor-version API change).
- `coalescence_time` uses per-tag bound sets with their density centres and
  half-mass radii and requires the single group to persist to the last
  snapshot; it returns the `separation` and `threshold` matrices and no
  longer depends on `overlap_factor`.
- The shrinking-sphere centre is number-weighted with the stop rule of
  Power et al. (2003) (was mass-weighted, stopping at 20 particles or 1 %).
- `mass_segregation` takes a tracer class and a scan of tree sizes (was the
  50 most massive stars by present mass against 50 random sets).
- The sixth-neighbour density runs on a k-d tree (was O(N²)).
- New dependency: NearestNeighbors 0.4.
- Generated initial conditions. Every cluster is truncated at its Roche lobe with respect to its nearest
  neighbour (Eggleton 1983, `roche_truncation_radius`) by default, since the Hill radius exceeds the inner Lagrange point at
  comparable masses; `[merger.output] truncate_rule = "hill"` restores the earlier radius. Under `kz14 = 1, 2` the
  sampled inertial velocities are converted to the engine's rotating frame by default (`velocity_frame =
  "inertial"`); `"rotating"` restores the earlier output. A truncated Kepler pair is shifted to its centre-of-mass
  frame. The global IMF partition of a complex hits the target mass of every member. Fractal centre velocities
  are scaled by 1/2 per generation (Goodwin & Whitworth 2004). Cluster tables are read strictly: a value of the
  wrong kind and a mix of flat and structured keys are refused, and errors in the member template name
  `[merger.complex.member]`. An invalid binary specification raises an `ArgumentError`. The new key
  `[merger.clusterN.segregation] max_points` bounds the number of model points of the segregation scheme, whose
  memory grows with the mass range of the IMF.
- Binary analysis. The q-restricted fraction of the population series takes the primary window 0.47–0.76 M☉ of
  Milone et al. (2012) by default and, when stellar types are available, main-sequence pairs only. A merged
  hierarchy (a negative centre-of-mass name in `conf.3`) enters both census levels, the KS pairs and the bound
  pairs, as its inner binary with the outer body as a single, and the energy budget no longer adds the `bev.82` energy of its inner
  binary a second time. The end class `:exchange` needs an exchange within the join tolerance of the span's close;
  an open chain episode closes at the next opening; the census keeps apart bound spans that a miss separates.
  Records that a restart writes twice are dropped from `coll.13` and `coal.24`. The stellar types of a snapshot
  fall back to the latest earlier `sev.83`/`bev.82` epoch when no epoch matches its time. The binary-span stage
  needs `KZ(10) ≥ 2` and `parse_stdout`; NBIN0 falls back to `merger_ic.toml` when the stdout capture lacks it.
  Unparseable ADJUST records are skipped with a warning, and a missing T* or M* gives `NaN`.
- Run infrastructure. A fresh run into a directory that holds a `RUN_INFO.toml` is refused; such a run continues
  with `resume_run` or `resume_pipeline`. A resubmit chain stops after a failed or killed segment without progress,
  or after two failed segments in a row, and records `chain_stopped` in the job ledger. Any exception while the
  engine runs terminates it and closes the segment. A sweep point counts as done only when its run completed, and
  ensembles use completed runs only. The launch takes the CUDA toolkit recorded at build time. An existing
  checkout at a commit other than `install.ref` is reported. Every segment record carries its own backend commit
  and hardware. Configurations that cannot be honoured are refused at load: `simulation.run_test` together with
  `postprocess.data_dir`, `postprocess.binary_spans` without `parse_stdout`, and an empty `binary_name`.

### Deprecated

- `preset = "campaign"` in `[merger.nbody6]` is now `preset = "baseline"`;
  the former name is read as `"baseline"` with a deprecation warning. The
  same holds for `binary_physics = "campaign"`, read as `"full"`.

## [0.5.0] — 2026-10-15

### Added

- Exact potential and bound sets of snapshots. `pair_potential` is the
  Newtonian pair sum in Float64, written as one KernelAbstractions kernel
  and run on the CPU threads; a subset form gives the potential of given
  sources at given points. `reduce_pairs` turns the regularised pairs into
  their centres of mass (`SystemSet`). `bound_set` replaces the bound-member
  selection of the remnant, per-cluster and binary diagnostics: iterative
  energetic unbinding with the survivors' potential updated by subtraction,
  pairs as centres of mass (with the companion's potential included, the
  internal binding of a hard pair kept an escaping pair in the bound set),
  and an explicit status (`converged`, `pass_limit` with a warning,
  `dissolved`) instead of a silent stop after eight passes. Its `T` and `W`
  feed the per-cluster virial ratio, the dispersions and the Peebles spin
  parameter, which no longer recompute the pair sum. Configuration keys
  `[postprocess] bound_max_passes` and `bound_min_members`.
- Snapshot integrals (`snapshot_integrals`, `SnapshotIntegrals`,
  `write_snapshot_integrals`): mass, centre of mass, linear and angular
  momentum, the stars' kinetic energy, the kinetic and potential energy of
  the reduced system (the engine's `EKIN` and `POT`), the regularised pairs'
  internal energy (`EBIN`) and the bound set, per snapshot; written by the
  pipeline as `snapshot_integrals.csv` (`[postprocess] snapshot_integrals`).
- Readers of the engine's events. `read_engine_events` returns the stamped
  event lines of `out1000` as `EngineEvent` records, sixteen kinds
  (`ENGINE_EVENT_KINDS`: KS regularisations, remnant formation, kicks,
  collisions, mergers, coalescences, escapes, supernovae without a remnant,
  chains), and
  `read_event_counters` the rows of `event.35` as `EventCounters`. The
  ADJUST routine evaluates the energy, removes the escapers and then writes
  its output, so every event line between two ADJUST lines is assigned to the
  interval that ends at the second.
- Energy-jump localisation and mass and energy budgets. `energy_intervals`
  returns an `EnergyEventAnalysis` with one `EnergyInterval` per adjustment
  interval: the engine's `DE`, the increments of its correction channels and
  the counts of the events in it, flagged when |DE| reaches the larger of a
  floor and a multiple of the robust scale of the run's DE;
  `energy_events_summary` counts the flagged intervals the log does not
  explain. The pipeline writes `energy_intervals.csv` and
  `engine_events.csv` (`[postprocess] energy_events`,
  `energy_jump_threshold`, `energy_jump_sigma`). `mass_budget`
  (`MassBudgetRow`, `mass_budget_summary`) sets the mass of every snapshot
  against the escapers, the stellar-evolution loss of `event.35` and the
  collision and coalescence losses, `energy_budget` (`EnergyBudgetRow`,
  `energy_budget_summary`) its Jacobi integral against the energy of the
  removed escapers and the engine's corrections, both from `event.35` at
  full precision when present, with the pairs' internal energy from
  `bev.82` where it covers the snapshot time and the engine's `DETOT` for
  comparison; written as `mass_budget.csv` and `energy_budget.csv`
  (`[postprocess] mass_budget`, `events_file`).
- Tidal handling. `AdjustRecord` keeps the energy terms of the ADJUST line
  (`EKIN`, `POT`, `ETIDE` and the correction channels), `DiagnosticsData`
  the options echo `kz` and the linearised tidal field `tidal`.
  `snapshot_integrals` takes `tidal` and `snapshot_integrals.csv` gains
  `w_tidal` and the Jacobi integral `e_jacobi`; `tidal_mode` and
  `engine_energy_valid` classify `KZ(14)`. The engine never adds the
  potential energy of a linearised field to its total, so its `DE` is a
  drift there and the pipeline flags no interval.
- The activation scripts resolve a manifest that a change of the project, or
  of the package an auxiliary environment takes by path, has left stale
  (`deps/activation.jl`); the manifests are not tracked, so a pulled
  dependency no longer fails at precompilation.
- Slurm job layer (`[cluster]`, `ClusterConfig`). `submit_run` and
  `scripts/run_cluster.jl` turn a run into a chain of queue jobs, one per
  engine segment: the job script is generated into `<run_dir>/cluster/`
  from the section's keys (partition, account, qos, counts, memory, gres,
  time limit, extra options, prologue lines) with `--signal=B:TERM` before
  the limit, and `cluster_segment` runs a segment inside the job (the
  pipeline on the first, a resume afterwards), resubmitting its successor
  (`chain = "resubmit"`) or relying on a chain submitted at once
  (`chain = "dependency"`). Job events are appended to `cluster/jobs.csv`
  and `<runs_dir>/cluster_jobs.csv` (`read_job_ledger`). A configuration
  whose segment does not fit the time limit, or whose time limit exceeds
  the partition's, is refused at load. `--dry-run` renders the script and
  the submission commands.

- Cost model (`[cost]`, `CostConfig`). `estimate_cost` derives the wall
  time, the number of wall-budget segments and the disk of a run from a
  table of seconds per N-body time unit against particle number
  (`cost_rate`; built-in rows measured on one H200 NVL device, replaceable
  through `table`), with a factor for two-cluster configurations. Every
  engine launch logs the estimate, writes it into the segment record
  (`cost_*` keys) and warns or refuses against `budget_hours`.

- Engines per device in sweeps. `[sweep] devices` and `engines_per_device`
  assign a CUDA device to each point when it starts (the least-loaded one)
  and admit at most that many engines per device, in addition to
  `concurrency`; the point's frozen `config.toml`, the index and the
  summary (`device` column) record the assignment.

- Surface-density rendering of particle projections. `plot_snapshot`,
  `plot_snapshot_evolution` and `animate_cluster` draw the projected surface
  mass density (log₁₀ Σ in M☉ pc⁻², one colour scale per figure or
  animation) instead of the mass-coloured scatter, whose markers overlap into
  a flat disc above a few thousand particles. `[visualization.style]` gains
  `snapshot_render` (`"auto"`, `"scatter"`, `"density"`), `density_min_n`,
  `density_bins`, `density_decades` and `density_mass_frac`; the limits of a
  density panel enclose that mass fraction, so escapers no longer set the
  scale.

- Energy bookkeeping of the engine in the diagnostics reader. `AdjustRecord`
  gains `de_abs` (the engine's `DELTA`, the energy change of one adjustment
  interval) and `detot` (`DETOT`, its running sum, an absolute energy);
  `cumulative_energy_error` returns the cumulative relative and absolute
  series per adjustment and `read_energy_totals` the totals of the `END RUN`
  line. Code that constructs `AdjustRecord` positionally passes two more
  arguments.

- Segment status in `RUN_INFO.toml`. Every engine launch is recorded when it
  starts (`status = "running"`, launch time, host, process id, package
  commit, start time in N-body units, stdout offset) and closed at exit with
  one of `completed`, `stopped`, `halted`, `watchdog`, `killed`, `failed`;
  `run.status` repeats the last segment's. A halt by the engine's energy
  check and a stop on request are told apart from a crash.

- Wall budget and stop requests. `simulation.wall_budget` asks the engine to
  stop `stop_margin` seconds before the budget expires, through the `STOP`
  file it polls for; it writes a restart dump and exits, and the segment is
  recorded as `stopped`. A driver that receives SIGTERM makes the same
  request for its running engines, waits for them and closes their records,
  so a job ended by a scheduler leaves a dump and no engine behind.

- Build-limit check before launch. The particle number, the number of
  primordial binaries and the neighbour number of an input are compared
  with `NMAX`, `KMAX` and `LMAX` of the configured engine tree
  (`include/params.h`), under the conditions the engine itself applies at
  start-up; an input that does not fit is refused with the limit and the
  remedy. `BUILD_INFO.toml` records the limits as `engine_limits`.

- Checkpoint mode of the generated merger input. `checkpoint = true` in
  `[merger.nbody6]` makes the engine write a restart dump at every
  adjustment (`KZ(2) = 1`); the generator logs the size of one dump and of
  the whole series.

- Retention of periodic restart dumps. `simulation.checkpoint_keep = k`
  keeps the newest `k` dumps of a checkpointed run and deletes older ones
  while the engine runs; `0`, the default, keeps all.

- `resume_run(run_dir)` continues an interrupted run to the end time of its
  input and can be called again safely. It starts from the last complete
  dump at the exact time the engine reported, and after a kill it moves
  what the dead segment wrote beyond that dump (stdout tail, later records
  of the series the package reads, later snapshots and dumps) to
  `output/discarded/`, so the series stay single-valued; nothing is deleted.

- `resume_pipeline(run_dir)` and `scripts/run_resume.jl` continue an
  interrupted run from the configuration frozen in its directory and, once
  it has reached its end time, perform post-processing and figures. The
  call can be repeated, one per queue segment.

- Single-cluster mode of the generator. `orbit_mode = "single"` with
  `n_clusters = 1` samples one cluster, places it at the origin at rest
  without truncation and writes the same files as a merger; `position`,
  `velocity` and `[merger.orbit]` are refused or ignored. The isolated
  controls of a sweep and `gpu/single_600k.toml` use it.

- Single-cluster science cases as generator configurations under
  `input_files/clusters/`: a globular cluster with a black-hole subsystem,
  runaway collisions in a dense young cluster, a young massive cluster with
  a binary fraction of 0.5, and an open cluster of Hyades-like mass with its escapers
  kept. Each has been run through its first time units on the CPU build.

- `merger.nbody6.preset`: `"engine"` (the rules of the engine's example
  inputs, the default) or `"campaign"` (the calibration baseline: η_I 0.01,
  η_R 0.02, NNBOPT 100, RMIN three times the 90° deflection scale of the
  smallest member, DTMIN 0.4 of the Aarseth close-encounter step, no
  automatic re-derivation of the integration parameters). A zero of
  `etai`, `etar`, `etau`, `nnbopt`, `rs0`, `rmin` or `dtmin` now means the
  preset's value or rule; explicit keys override it.

### Changed

- The static-QA dependency JET is 0.12 (was 0.9–0.10): the General registry
  no longer offers 0.10 on Julia 1.13, which left the test environment
  unresolvable. JET 0.12 reports a call on a regex capture group as a
  possible error on its `Nothing` branch, so the readers and the launcher
  narrow their captures with `something` where the group cannot be absent;
  `pair_potential` types its `backend` keyword as a KernelAbstractions
  backend. No behaviour changes.
- `[postprocess] pair_sum_max_n` defaults to 2 000 000 (was 100 000): the
  pair sum is threaded and computed once per snapshot. The four 6 × 10⁵-body
  probe pipelines set 100 000 and keep their diagnostics off.
- New dependency: KernelAbstractions 0.9.
- `AdjustRecord` and `DiagnosticsData` gained fields; the previous
  positional constructors remain. `SnapshotIntegrals` gained
  `tidal_potential` and `snapshot_integrals.csv` the columns `w_tidal` and
  `e_jacobi` (a minor-version API change).
- The launch script owns the stop request. `_launch.sh` stays the parent of
  the engine: it starts the engine in a subshell that ignores SIGTERM, turns
  a SIGTERM to itself into the `STOP` file, waits, and exits the way the
  engine did (its exit status, or the signal re-raised). A scheduler's
  job-wide SIGTERM therefore stops the engine with a dump; a termination by
  the package is a stop request followed, 15 s later, by a SIGKILL of the
  process group. Segment records gain `engine_pid` next to `pid` (the
  script); `output/engine.pid` holds it while the engine runs. An engine
  killed at its wall budget is recorded with exit status −9 (was −15); an
  operator interrupt closes the record as `stopped` with the dump when the
  engine honoured the request (`stop_requested = "interrupt"`), else
  `killed`. A SIGTERM sent to the engine process by hand no longer ends it;
  a SIGKILL of the launch script alone orphans the engine — kill
  `engine_pid`, or the process group.

- The defaults of `Nbody6ParameterSpec` for `etai`, `etar` and `etau` are
  `0.0` (resolved from the preset at generation time; the engine preset
  gives the former 0.02, 0.02, 0.1). A specification passed directly to
  `generate_merger_inp` must carry nonzero values, as it already must for
  the derived keys.

- The shipped engine inputs `N1k_quick` to `N100k_production` write a
  restart dump at every adjustment (`NCOMM = 1`, was 10: with the larger
  value the dump of an end, a stop or a halt was written one time in ten).
  The 1k and 5k inputs are isolated (`KZ(14) = 0`): they requested a
  point-mass field without its namelist, which the engine read as a galaxy
  of zero mass. The 25k and 100k inputs generate their primordial binaries
  with the engine's `BINPOP` (`KZ(8) = 1`): `KZ(8) = 2` with internally
  generated initial conditions declared the first `2·NBIN0` bodies to be
  pairs. The 10k input has no binaries and says so (`KZ(8) = 0`).

- The five science inputs `gc_bh_subsystem`, `imbh_runaway`, `pop3_cluster`,
  `tidal_tails` and `young_massive_binaries` are withdrawn: they generated
  Plummer models where their headers said King, declared binaries the
  engine never generated, quoted spans in Myr wrong by factors of three to
  fifty, and the Population III case cannot start (the engine refuses
  `ZMET` below 10⁻⁴). The configurations under `input_files/clusters/`
  replace four of them.

- With the default `snapshot_render = "auto"`, snapshots of 20 000 particles
  or more are drawn as surface density; `"scatter"` restores the former
  figures.

- The start-up watchdog and the completion monitor of a restart read only
  the part of the stdout capture written by that segment; an `END RUN` or
  an adjustment line of an earlier segment no longer counts.

- `merger.nbody6.ncomm` defaults to 1 (was 10). The engine counts every
  dump call and writes one in `ncomm`, so a larger value could skip the
  dump of a stop request or of an energy halt; inputs without periodic
  dumps are unaffected.

- A restart no longer keeps backups of `output/comm.1`: it is a working
  copy of a dump that stays under its own name, and it is removed when the
  engine exits. The restart input carries the time increment unrounded.

- `run_pipeline` ends after a simulation phase that stopped on request
  (`wall_budget`, or a signal): post-processing and figures are left to
  the completed run instead of being made from every segment.

### Fixed

- Snapshots no longer count regularised pairs twice. The engine writes
  NTOT = N + NPAIRS entries to `conf.3`, the N stars followed by one
  centre-of-mass entry per KS pair carrying the pair's mass, and
  `read_conf3` returned all of them as stars. Every sum over a snapshot
  therefore included each regularised pair's mass twice: up to 23 % excess
  mass in a 4920-star merger with 819 primordial pairs, 0.2 % in a
  48 000-body merger with one dynamically formed pair. The reader now drops the
  centre-of-mass entries, and the centre-of-mass body of an active chain
  regularisation (NAME = 0), which the engine leaves beside the chain
  members. `Snapshot` gains `npairs`, the components of pair k being stars
  2k − 1 and 2k (`pair_indices`), and `pair_name`, the names of the pairs'
  centre-of-mass entries (negative for a hierarchical merger), and validates
  its arrays on construction. Remnant diagnostics, per-cluster structure, profiles, the
  binary hardness scale and the snapshot figures of runs with regularised
  pairs change accordingly.
- `animate_cluster` fits its canvas to the square axis, as `plot_snapshot`
  does: a blank strip about a quarter of the frame wide separated the axis
  from the colourbar. Under adaptive zoom the widest tick labels of the
  animation are reserved, so the axis no longer shifts between frames.
- The binary-population figures no longer run an ungated O(N²) pair sum:
  their hard/soft scale selected the bound systems of every snapshot
  whatever `pair_sum_max_n`, forty minutes of the post-processing of the
  575 080-body probe. Above the limit the scale is now taken over every
  system, with a warning; `binary_scales` takes the limit as a keyword.
- The telemetry figure's legend is at most two columns wide. With a device
  present it carries six entries with their summary values, and three
  columns of those overran the canvas on every campaign run.
- A step that removes more than 1000 escapers no longer ends a run. The
  engine writes the escaper names of one adjustment interval with a format
  holding a thousand of them and aborted on the next (`Expected REAL … in
  formatted transfer`, exit status 2), as a 27-cluster cold collapse did at
  1442 escapers. The install phase now corrects that format in the engine
  tree before the build (`deps/engine/amendments.toml`) and records the
  amendments in effect as `source_amendments` in `BUILD_INFO.toml`; an
  engine built earlier needs a rebuild.
- GPU telemetry follows `simulation.gpu_list`. The sampler queried every
  device of the host, so a run on one of two cards recorded half its
  utilisation and the power of both; it now names the run's devices to
  `nvidia-smi`. With a device list the launch script also exports
  `CUDA_DEVICE_ORDER=PCI_BUS_ID`, so that an index means the same device
  for the engine and for `nvidia-smi`.
- The input-file reference described `TCRTP0` as a wall-clock limit in
  seconds. It is the engine's termination time in Myr; the run ends at the
  earlier of `TCRIT` and `TCRTP0`.

## [0.4.0] — 2026-09-26

### Added

- `[merger] virial_max_n` (default 200 000): the largest N, per cluster and
  for the combined system, for which the initial-condition generator
  evaluates the exact O(N²) potential. A cluster above it is refused when the
  configuration is loaded, naming the key, instead of failing inside the
  sampler; large initial conditions raise it deliberately.
- `[postprocess] pair_sum_max_n` (default 100 000): the largest snapshot
  particle count for which the O(N²) pair-sum diagnostics run (remnant
  diagnostics, per-cluster virial ratio and structure, bound-member
  profiles). Above it they are skipped with a warning naming the key; the
  readers and the other figures are unaffected. `generate_plots` takes the
  same limit as a keyword.
- `bench/fp32_peak_probe.jl`: the measured FP32 peak of the device with the
  peak probe of GPUDiagnostics.jl, written as `fp32_peak_<hostname>.toml`
  for the fraction-of-peak panel of `gpu_cells_figures.jl`. The script keeps
  its own shared environment (`@nb6_fp32_peak`) and installs
  GPUDiagnostics, KernelAbstractions and CUDA there on first use.
- The probes above 5 × 10⁵ bodies under `input_files/gpu/`:
  `merger_600k.toml` (two King clusters of 300 000 stars on the orbit of
  `merger_50k.toml`) and `single_600k.toml` (one King cluster of 600 000 at
  rest), each for two N-body time units, with the CUDA and AVX pipeline
  configurations that run them on the trees the recipe builds. The
  benchmark case raises its virialisation limit to the engine's `b1m`
  capacity.
- `run_gpu_validation`: the four probe pipelines as stages
  (`gpu_merger_600k`, `gpu_single_600k`, `cpu_merger_600k`,
  `cpu_single_600k`, opt-in) and `stop_on_failure` (`--stop-on-failure`),
  which skips every stage after a failed one and runs nothing needing `nvcc`
  when the host-compiler probe did not pass, so a workstation campaign is one
  gated invocation. The probe and benchmark stages inherit
  `JULIA_NUM_THREADS` or get `auto`.
- `bench/gpu_cells.jl`: benchmark cells on the device, a grid of (cell, N,
  host threads, `GPU_LIST`, MPI ranks) points run with post-processing off
  and read back into one CSV row per run (wall time, backend timing table,
  kernel throughput, GPU utilisation, power and memory, host RSS, CPU
  efficiency, machine identity, run ID). `bench/merger_case.jl` gains the
  single-cluster cell (`single_toml`) next to the two-cluster case and
  `cell_toml` to select either.
- `bench/gpu_cells_figures.jl`: the scaling figure (strong, weak and
  host-thread scaling of the two-device machine) and the cross-hardware
  figure (wall time per card with the regular-force share as a tick; kernel
  rate as a fraction of the FP32 peak) from the cell CSVs, a console table,
  and a `--synthetic` rehearsal mode.

### Changed

- `input_files/` is laid out by purpose: `engine/` (the ten single-cluster
  engine inputs), `mergers/` (the seven merger configurations),
  `verification/` (the two targets of the verification suite), `sweeps/`
  (the demonstration sweep), next to the unchanged `showcase/` and `gpu/`.
  File names are unchanged; `example_input` resolves a bare name across the
  folders, so `example_input("N1k_quick.inp")` and the other names of 0.3.0
  keep working, while a name that ships in more than one place must be given
  with its folder. The shipped pipeline and sweep TOMLs point at the new
  paths; a project's own configuration that named a shipped input by its old
  flat path must add the folder. `input_files/README.md` maps the folders to
  the documentation.
- The root `config.toml` runs the two-cluster demo merger
  (`mergers/merger_demo_small.toml`, seconds) instead of the 27-cluster
  cubic grid, a cold-collapse stress test outside the engine's regime that
  is kept under `mergers/` and described as such.
- The five science engine inputs carry a short factual header; their
  science cases, expected phenomena, cost estimates and references (with
  DOIs) moved to the Input Files page, which is organised by folder. A new
  documentation page, Showcase Cases, describes the five showcase
  configurations, their reference runs of 2026-09-11 (wall times, energy
  errors, run identifiers) and what a run produces; the flagship case is
  identified with the validation merger of `gpu/merger_50k.toml`, whose
  integration is timed on every validated host. The manual's validated
  hardware table carries the H200 NVL node. The default of
  `simulation.input_file` names a file that ships
  (`input_files/engine/N1k_quick.inp`); it named a path that did not exist.
- The package's author line in `Project.toml` carries the name only, as the
  licence does.

### Fixed

- A retried validation stage starts from a clean run directory: the
  crashed attempt's `runs/<run_id>` is kept as
  `runs/<run_id>.attempt<k>.signal<N>` beside its log, where the rerun used
  to append a second engine segment to the same record and accumulate the
  elapsed time. This makes `--retry-stages` usable for the pipeline stages,
  which the host with the JIT crashes needs.
- The start-up watchdog and the completion monitor terminate the engine
  before they report it, and `_terminate` sends SIGKILL before it reports the
  escalation. The report came first, and a pipeline whose driver had died
  wrote it to a closed pipe: the watchdog task ended on `EPIPE` with the
  kill never sent, and the engine it should have ended ran for thirteen
  hours beside its rerun (2026-09-25). The console sink of a run's logger
  now absorbs a failed write as well (`_ResilientLogger`), so a pipeline
  whose launcher is gone still writes its run record and its file log.
- An operator interrupt reaches the engine. The validation driver and every
  entry script that starts a stage or an engine set
  `Base.exit_on_sigint(false)`, so SIGINT raises `InterruptException` instead
  of ending the script at once — the forwarding of `dbf7274` never ran,
  because a non-interactive Julia exits on SIGINT before any handler. Inside
  a pipeline the helper tasks (telemetry sampler, start-up watchdog,
  completion monitor) hand an interrupt that lands in them to the task
  waiting on the engine, whose handler terminates it: SIGINT is delivered to
  whichever task is current, and under a long wait that is usually a helper.
  A SIGTERM or SIGKILL of a pipeline still leaves its engine (own session)
  running; the manual names the process sweep that ends the whole tree.
- The run record's `package_commit` and `backend_commit` are captured when
  the engine is launched, not when the record is written: a `git pull` on
  the host during a long run used to stamp the record with a commit that
  had not run.
- `startup_timeout` of the four 6 × 10⁵-body probe pipelines under
  `input_files/gpu/` raised from 3600 s to 14 400 s: the AVX build needs more
  than an hour to its first adjustment on a slow host (i7-10750H, EPYC 7551P),
  and the watchdog killed the `cpu_merger_600k` probe there at 3600 s.
- `gpu_cells_figures.jl`: FP32 peak records are matched by host *and*
  device, so two cards in hosts of the same name (one workstation name, two
  machines) each take their own measured peak instead of one overwriting the
  other in the lookup; the host comparison ignores the domain part, which
  `gethostname()` includes on some machines and the cards file does not.
- Stage processes of the validation driver and the engine itself start in
  their own session (`detach`). A terminal closing above a `nohup`-ed
  driver used to kill the running stage and its engine: `nohup` shields
  the driver alone, a child spawned by Julia has libuv's default signal
  dispositions. Two campaigns of 2026-09-23/24 lost their running stage on
  every host that way. An operator interrupt (Ctrl-C) is forwarded
  explicitly: SIGINT to a stage, SIGTERM then SIGKILL to the engine.
- `bench/gpu_cells_figures.jl`: the logarithmic floor of the hardware
  figure's wall-time panel is derived from the regular-force times as well
  as the wall times, so the regular-force tick of a bar is never clipped
  below the axis (it was, for every card whose regular-force time fell under
  the first decade of the wall times).

## [0.3.0] — 2026-09-22

First public release. Nbody6Dynamics.jl automates the lifecycle of
Nbody6++GPU star-cluster simulations from one TOML configuration: it clones
and builds the engine (CPU, GPU and MPI variants, CUDA architectures
resolved from the visible devices), generates multi-cluster merger initial
conditions, runs the integration with live monitoring, watchdogs, restarts
from the engine's dumps and hardware telemetry, reads every standard output
file into typed records, derives the diagnostics of the run, and draws
publication figures and animations through a Makie extension. Every run
directory carries its frozen configuration, the resolved environment, the
package and engine commits and a hardware fingerprint.

### What the release contains

- **Configuration.** One `config.toml` drives the pipeline; the merger
  generator and the parameter sweeps have their own TOML schemas. The
  parsers reject unknown keys and wrong types and raise an `ArgumentError`
  naming `section.key`; every default is stated once, in the configuration
  structs. Relative paths resolve against the directory of the file
  (`cfg.config_dir`), which is where the engine tree and the run directories
  are created, so an installation by URL behaves like a checkout;
  `example_input(name)` reaches the shipped inputs either way.
- **Engine build.** Clone at the validated commit, configure, HDF5 patch,
  parallel make; CUDA toolkit detection, `nvcc` host-compiler probe,
  `-gencode` entries per architecture, `BUILD_INFO.toml` next to the binary.
- **Merger initial conditions.** King and Plummer samplers, Kroupa IMF in
  natural, rescaled and equal-mass forms, primordial binaries, Kepler or
  explicit orbits, Jacobi truncation, external tidal fields, engine
  parameters derived from the smallest member cluster, output intervals as
  dyadic rationals the engine's digit counter can terminate on, seeds
  recorded for reproduction.
- **Runs.** Isolated `runs/<id>/` directories, a shell-safe launch script,
  OpenMP and `GPU_LIST` control, start-up and completion watchdogs
  (SIGTERM, then SIGKILL), restarts from COMMON dumps with per-segment
  bookkeeping, CPU, memory and GPU telemetry, records written atomically
  and never overwritten, a completion marker that requires the engine's
  `END RUN`.
- **Readers and diagnostics.** `conf.3`, `out1000`, `lagr.7`, `esc.11`,
  `sev.83_*` and `bev.82_*` in the engine's current and documented layouts,
  with skipped lines reported; per-cluster structure and radial profiles,
  binary population with the Heggie split, stellar classes and a class
  census, remnant diagnostics (core radius, rotation, mass segregation,
  coalescence time), written as CSV data products with or without a figure
  backend.
- **Sweeps and ensembles.** Cartesian grids over merger keys times seeds,
  run as concurrent worker processes with an index kept current, seeded
  ensembles with median and central intervals, isolated single-cluster
  controls per point.
- **Figures.** The publication layout: canvases in layout units exported at
  a printed width, Computer Modern type, one formatter for every number in
  figure text, a run-level HR layout with a census strip, montage,
  telemetry, sweep, ensemble and control figures, GIF animations. The figure
  routines are declared by the package and implemented by the
  `Nbody6DynamicsMakieExt` extension; without a backend a call is a
  `MethodError` whose message names the remedy, and the orchestration entry
  points refuse before doing any work.
- **Validation of a CUDA host.** `run_gpu_validation` runs the GPU-gated
  suite, the GPU and CPU pipelines and the scaling benchmark as logged
  stages with a retry policy, identifies the machine by hostname, hardware
  and GPU UUID, and judges each pipeline stage by the run directory it
  assigned.
- **Tooling.** A component-split test suite with static QA (Aqua, JET,
  ExplicitImports) and engine- and GPU-gated sets, a `Documenter` site with
  a Literate walkthrough and DOI-keyed references, benchmarks, and a
  `CITATION.cff`.

### Compatibility

Julia 1.13 or later; CairoMakie 0.13 or 0.15 (Makie 0.22 or 0.24) for the
figure extension, both series tested. The engine is Nbody6PPGPU-beijing at
its v2026.07 commit `618d7a4`, cloned at build time and not redistributed.
The strict parser refuses a frozen `config.toml` of an earlier run that
carries a key the schema has since dropped (`visualization.figsize`); remove
the key to load or restart such a run.

Earlier versions were private development releases; their history is in the
repository.
