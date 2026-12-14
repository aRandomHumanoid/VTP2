# VTP2: viscous thread printing simulator

Implementation of the [VTP simulator design document](https://claude.ai/artifact/TrTtmMTZZ6uki8QFdSsKp9) and its build plan, the [VTP2 design document](https://claude.ai/artifact/K4yPziSq3deQsoe6nHbjaL) (Klipper printer, this workstation, milestones M0 to M6).

The thread is a discrete viscoelastic rod (Discrete Elastic Rods family) with barrier contact. One implicit Newton solve per time step couples inertia, gravity, viscoelasticity, contact, tack and welds; a staggered thermal step follows. Nozzle motion and feed come from Klipper batch-mode replays.

## Setup

```
python -m venv .venv
.venv/Scripts/python -m pip install -e .[test]      # numpy, scipy, jax[cpu], ipctk, h5py, pyyaml, pytest
.venv/Scripts/python -m pytest -q                    # 94 tests, about 30 s
```

## Viewing runs

Every case now writes an interactive page next to its run file (`runs/m4/<tag>.html` beside `runs/m4/<tag>.h5`). Open it in a browser: the thread is drawn as shaded tubes over the bed, the history plays with a scrubber, the colour can follow temperature, solid fraction, deposition time, radius, speed, height or arc length, and a click on a strand lists that vertex's values and welds. The page is self-contained (data quantized to 16 bits, delta-coded, gzipped) and needs no server.

```
.venv/Scripts/python -m vtp2.viewer runs/m0/belt_ratio_0.40.h5 --open          # any saved run, old or new layout
.venv/Scripts/python -m vtp2.viewer runs/m0/belt_ratio_*.h5 -o runs/m0/sweep.html  # several runs, one page, run picker
.venv/Scripts/python -m vtp2.viewer RUN.h5 --vtk runs/vtk                         # ParaView time series (.vtk.series)
.venv/Scripts/python -m vtp2.viewer RUN.h5 --site out/                            # index.html + one .json per run
```

Runs saved before the viewer have less to show: M0 runs get deposition time and speed reconstructed (vertices keep their indices there), M3/M4 runs have deposition time, radius and welds only in the final frame, and the earlier M1 runs hold only the final shape. A demo with the M0 belt sweep, the Klipper wiggle and the M4 line is published, private to you: [VTP2 run viewer](https://claude.ai/artifact/AhmHkfWCSPGKFrY9UkWA11).

## Layout

| Path | What it is | Milestone |
| --- | --- | --- |
| `vtp2/rod/` | Discrete rod: stretch, bend and twist energies with exact derivatives from JAX; Maxwell modes (exact recursive-convolution update); insertion, refinement, coarsening | M0, M1, M2 |
| `vtp2/contact/tube.py` | Thread-thread contact for thick threads: vertex-segment log barrier with thickness and conservative CCD on the same pairs; same-thread pairs held at the chord 2 r sin(L / 2 r) of their arc length L (full thickness past a half-turn), so thread may coil to radius r but never through itself; only near neighbours are left out | M0 |
| `vtp2/contact/plane.py` | Bed or moving belt: barrier, smoothed Coulomb friction, tack well | M0, M4 |
| `vtp2/contact/ties.py` | No-slip ties for a wetting liquid: thread that touches another strand or the plate stays where it landed (springs on the full relative position, plate anchors) | M1 |
| `vtp2/contact/nozzle_collider.py` | The nozzle tip (flat face and cone) as a moving rigid collider attached to the exit vertex, with the clamped edge as a capsule stub below the face (it leaves thread contact); the fresh extrudate is exempt | M3 |
| `vtp2/solver/stepper.py` | Incremental potential, Newton with true-Hessian-first directions, predictor, intersection-free line search, adaptive barrier stiffness; prescribed nozzle motion that would collide is reached through a penalty instead of a jump | M0, M3 |
| `vtp2/nozzle.py`, `vtp2/feed.py` | Material entering at the nozzle (clamped edge, insertion at 2 h0), analytic nozzle paths | M1 |
| `vtp2/thermal.py`, `vtp2/material.py` | Radial-shell heat model, convection correlations, radiation, contact conduction, Nakamura solidification, latent heat; YAML material cards | M2 |
| `vtp2/klipper/replay.py` | Klipper dump reader (queue_step decoding), CoreXY and Cartesian kinematics, half-step path reconstruction, nozzle from replay | M3 |
| `vtp2/extruder.py` | Gear slip, filament spring, melt compressibility, nozzle flow; first-order fit | M3 |
| `vtp2/welding.py` | Welds: formed when the interface (the mean of the two skin temperatures) is hot enough, holding from first contact as ties on the full relative position, Pokluda neck growth, a healing integral and a strength capacity | M4 |
| `vtp2/simulation.py` | Coupled VTP step: insertion, material from T and chi, tack, welds, mechanics, heat, remeshing; stops when the pile under the nozzle leaves less than half the stand-off; HDF5 output, manifest, checkpoints | M4, M5 |
| `vtp2/active_set.py` | Static/dynamic split of deposited thread | M5 |
| `vtp2/metrics.py` | Inverted crossings, Gauss linking, arch catalog, single-line pattern descriptors | M5 |
| `vtp2/studies.py` | Ensembles, Sobol indices, Gaussian-process surrogate, blind-prediction records | M6 |
| `vtp2/viewer/` | Run viewer: reads every saved layout, writes a self-contained WebGL page (`python -m vtp2.viewer`) | |
| `vtp2/vtk.py` | Legacy VTK export: one frame, or a whole run as a ParaView time series | |
| `cases/` | Runnable cases: `m0_belt_coiling.py`, `m1_viscous_coiling.py`, `m4_single_line.py`; `klipper_sample/` holds a genuine Klipper batch-mode dump | |
| `materials/` | Material cards; `ninjaflex85a_placeholder.yaml` is order-of-magnitude placeholders only | M2 |
| `bench/` | Contact and solver benchmark behind the design document's compute budget | |

## Status by milestone

| Milestone | Built | Verified here (tests) | Waits on |
| --- | --- | --- | --- |
| M0 Core rod and contact | Rod energies, contact, Newton stepper, feeding through a clamped guide | Energies, gradients and Hessians vs finite differences; circle bending and uniform twist closed forms; cantilever vs beam theory (3%); no penetration of the bed; intersection-free contact; parallel stacked threads | Jawed et al. 2014 numbers for the belt-coiling comparison (paper not reachable from here) |
| M1 Viscous thread | Newtonian limit, insertion, refinement, coarsening, no-slip ties to the pile and plate, coiling and sewing-machine cases | Trouton stretching 3 mu A eps_dot; volume conservation of insertion; refinement/coarsening conserve mass, volume, momentum; tie derivatives vs finite differences, ties resist sliding, ties follow remeshing | Ribe / Brun reference curves for the 2% frequency gate |
| M2 Viscoelasticity, heat, solidification | Maxwell modes, radial shells, convection, radiation, Nakamura, latent heat, material cards | Maxwell relaxation exact; lumped cooling (2%); radial conduction vs Bessel series at Bi = 1 (2%); Nakamura; adiabatic latent-heat rise | Measured material card; IR cooling curve of a hanging strand |
| M3 Process inputs | Klipper replay, CoreXY/Cartesian, extruder model | Synthetic step streams reconstructed within one microstep; a genuine Klipper batch dump (CoreXY, MZV shaping, pressure advance): 21 mm of filament, every wiggle corner within 0.35 mm, print time consistent; extruder step response and slip | The printer's own printer.cfg and MCU dictionary; accelerometer, video and flow-step data; nozzle-exit CFD table |
| M4 Single-line VTP | Coupled VTP step with tack and welds; single-line and stationary cases | Neck growth vs Frenkel-Pokluda small-angle solution (5%); welds form at the mean skin temperature (a hot strand welds to a cooler one), hold and resist sliding from first contact, heal by the quarter-power law, keep their force through remeshing; tack mechanics | Single-line prints, video, IR, two-strand tests |
| M5 Multilayer, arches, tangling | Active set, metrics | Gauss linking of linked rings = 1; inverted-crossing detection; arch catalog; coiling frequency recovered from deposition times | Comb prints, layer heights, micro-CT |
| M6 Studies | Ensemble runner, Sobol, GP surrogate, prediction records | Ishigami Sobol indices directly and through a GP fitted to 300 noisy runs | Blind prints |

Every result computed with the placeholder material card is a code exercise, not a prediction.

## Engineering findings recorded during the build

- IPC Toolkit 1.6.1, default collision set: parallel edge pairs in thick contact get zero barrier force (the edge-edge mollifier) and no edge-vertex pairs are generated, so stacked threads fall through each other's barrier.
- Its IMPROVED_MAX_APPROX set fixes the force but is not repeatable on several threads (identical calls 0.2% apart; exact on one thread).
- VTP2 therefore uses its own vertex-segment contact for thick threads (`contact/tube.py`), deterministic, with barrier and CCD on the same pairs.
- Projected-Newton directions stall at buckling (compressed rods); trying the true Hessian first cut Newton iterations from 11 to 3 per step in belt coiling. A velocity predictor cut them from 8.6 to 1.9 in the coupled VTP step.
- Klipper batch mode cannot sense endstops, so homing runs full length; replays are aligned on a known position.
- Vertex-segment contact cannot see two edge interiors that cross closer than the thickness (by up to L^2 / 8D: about 60 um for M1's 1 mm edges, three times dhat). In the M1 2 cm run, refinement split such an edge at 8.07 s and its new vertex started 1.1 um inside another strand. With the energy infinite, the solver's round-off test passed for any slope, so it reported zero-length steps as converged for 29 steps, until the prescribed nozzle vertex passed through the stalled one, the edge folded back 180 degrees and the bend Hessian went NaN (the crash at 8.12 s). Fixes: refinement skips edges whose midpoint would land in another strand's contact range (`TubeContact.can_split`, in `Rod.refine` and the VTP driver); a step that starts inadmissible raises `InfeasibleStepError` naming the pair; convergence is judged on the Newton direction, not on the collision-limited step.
- A liquid thread has to stick where it lands. With frictionless strand-strand contact and Coulomb friction on the plate, M1's falling thread slid off its own pile and never settled into coiling at 2, 4 or 8 cm. Tying touching strands at their relative position (`contact/ties.py`) made the 2 cm thread coil steadily and stack a coil column; tying it to the plate alone changed nothing. A tie has to hold the full relative offset: a distance spring such as a weld bond resists sliding only to second order.
- Two strands of one material meet at the mean of their skin temperatures, so weld formation is now judged on that mean, not on each skin. The old gate (both skins at 170 C) refused a 225 C thread landing on a 120 C strand although they meet at 172 C. New welds were also born with a 0.25 um neck and so were slack: with the old card nothing whose interface was below about 200 C ever held. Welds now hold from first contact (hot contacts resist deposition loads by orders of magnitude) and track healing and strength separately; the evidence is in `reports/Strand weld strength vs temperature.md`.
- Thread contact excluded neighbours by vertex count (18 vertices, 0.9 mm at the nominal edge length). Under a stationary nozzle the falling thread compresses to half length, so 19 vertices spanned 0.49 mm, less than a thickness, and insertion at the nozzle shifted counts across the boundary while the pair overlapped. Neighbours are now excluded by arc length on the current curve, and pairs within a further thickness of arc join only once separated (on a folded hairpin the legs touch right at the boundary). M0 and M1 results are unchanged.
- Self-contact of a thick thread is now a chord rule: two points an arc length L apart along the same thread must be at least 2 r sin(L / 2 r) apart, the full thickness 2 r once L passes the half-turn pi r. A thread may coil to radius r but not through itself, and the requirement rises to the thickness without a cutoff for pairs to cross (the earlier hard window let a stationary coil wrap through its own fresh extrudate, and pairs crossing its edge started steps inside the barrier). Same-thread pairs join only once separated, so contact never creates an overlap; overlaps that already exist, from bends tighter than r within the near-neighbour length that contact cannot see, are tolerated until they separate and counted in the run summary. M0, M1, M3 and the M4 single line are unchanged, with no tolerated overlaps.
- The clamped edge at the nozzle exit now belongs to the nozzle collider (a capsule stub of thread radius below the face) instead of thread contact, so inserting a vertex there never brings an overlapping pair into contact. Prescribed nozzle motion that would collide is reached through a stiff penalty, so the line search pushes the obstacle aside.

## Runs so far (placeholder material where it applies)

| Case | Result |
| --- | --- |
| M0 belt coiling, belt speed / feed speed 0 to 1.2, 30 s each | No unconverged steps; contact never below 1.004 of the required distance (ratio 0 rerun with the chord rule: unchanged); 2.0 to 3.4 Newton iterations per step; 2 to 10 min per run. Coiling at 0 and 0.2 (static belt: 3.7 turns at radius 1.01 gravito-bending lengths), meandering at 0.4, loops at 0.6 and 0.8, straight from 1.0. One seed each; thresholds still to compare with Jawed et al. 2014 |
| M1 viscous coiling without ties, 2, 4 and 8 cm, 12 s each | All three ran to 12 s (6000 steps each) with no unconverged steps; the earlier crash at 8.12 s is fixed (see the contact finding above). Newton iterations per step 4.2, 5.3 and 6.9; vertices 491, 933 and 1791; wall time 11, 20 and 53 min (`runs/m1/sweep4.log`). The thread never settled into coiling: measured at 0.35 H, clear of the pile, over the last 7 s it turned in half-second spells of up to 1 to 2 turns per second, either way but mostly clockwise, gaining only 1.0 to 1.8 net turns out of 4.6 to 9.6 turned in all (sampled at 5 Hz), and its crossing point wandered within about 3 mm of the axis instead of circling it. The logged frequencies (0.28, 0.08 and 0.14 Hz) came from a 3 mm probe that the pile covered and are not valid. Charts: `runs/view/m1_rotation.html`; 3D: `runs/view/m1_heights.html` |
| M1 with no-slip ties, 2 cm | Ties between touching strands make the thread coil. From 1.5 s it rotates one way and stacks a coil column, at 1.2 rising to 1.7 turns per second as the column rises; rate times the remaining fall height stays between 18 and 22 turns mm/s, consistent with a frequency that scales as 1/height (over falls of 17 to 11 mm only). The run stops at 3.4 s, when the column reaches a third of the nozzle height (no nozzle collider yet). Plate ties alone change nothing: that run went to 12 s and still never settled. No unconverged steps; 2.5 Newton iterations per step (4.1 for plate ties only). Ties are now the M1 default. Charts: `runs/view/m1_ties_rotation.html`; 3D: `runs/view/m1_ties.html`. Still to do: longer runs (taller nozzles or the collider), frequency against the fall height above the column at several heights, the Ribe / Brun reference curves, and a pile that slumps |
| M3 Klipper-driven wiggle, 0.5 s | The real Klipper dump drives the coupled simulation end to end: 789 vertices, 6.0 Newton iterations per step, no unconverged steps. With the nozzle collider no strands touch within the half second, so no welds form (15 with the interface-temperature welds but no collider, 10 originally) |
| M4 single line, V* = 0.3, H* = 3, 1 s | With the nozzle collider, seeds 0 and 1 both run the full second: 600 vertices, 5.2 Newton iterations per step, no unconverged steps. The thread does not lay down as a line: it throws loops that rise beside the nozzle and tip over about every 0.4 s, each taller than the last (seed 0: 3.7 mm at 0.24 s, 4.4 mm at 0.64 s, 6.1 mm at 1 s, with the exit at 1.5 mm). At 1 s only 100 of 605 vertices are on the bed and 271 are more than 2 mm up (seed 1 reaches 6.7 mm); the "meandering" label and its 3.7 mm radius describe only the laid part. The loops are fully molten (184-202 C) and barely touch the nozzle; they stand because at this melt viscosity a loop that size takes minutes to sag under its own weight. Standing loops like these are the first thing to compare against a real print at this stand-off. The loose start no longer piles up beside the nozzle, so the thread does not cross itself and forms no welds. The original run, before the collider, reached the full second with loops only about 3 mm high, because they passed through where the nozzle body is (up to 217 vertices inside it); its 324 welds came mostly from the piled-up start. With interface-temperature welds but no collider, seed 0 stopped at 0.37-0.44 s, the nozzle sweeping the clamped thread into that pile. The card's raised ordering temperature (145 C) changes nothing within 1 s: the deposited thread stays above 167 C |
| M4 stationary nozzle, H* = 3 | Stops at 0.30 s, when the pile under the nozzle is 0.68 mm below the exit, less than half the 1.5 mm stand-off (34 welds, 6.7 Newton iterations per step, 22 of 370 steps unconverged, up to 84 tolerated self-overlaps as the coil first jams). Without the stop it ran the full second with the nozzle buried in its pile: 493 of 1250 steps unconverged, 42 min |

## Not built yet

- The nozzle-exit flow table (OpenFOAM + rheoTool); die swell is a fixed thread radius for now.
- Coulomb friction between solid threads (bed friction is in; M1's liquid thread uses no-slip ties instead); per-pair contact thickness from the current radius.
- From the weld report (`reports/Strand weld strength vs temperature.md`): breaking single-crossing welds whose load exceeds their pull-off capacity (about 1.5 pi W a, 24-236 uN) before a neck grows; the Gurrala-Regalla cylinder neck law for parallel contacts; bed tack judged at the contact temperature with the bed. The weld temperature, healing time and NinjaFlex rheology are placeholders until measured (a peel test of threads laid on strands held at controlled temperatures would fix the first two).
- Bends tighter than the thread radius within the near-neighbour length (0.42 mm for the M4 thread) are not prevented; the overlaps they cause are tolerated and counted.
- Slumping of a deposited liquid pile: ties make it a solid, while a real 5 mm pile of M1's silicone oil would spread at roughly 3 mm/s.
- Error-controlled time steps (the step is fixed by the insertion rule); checkpoint resume (checkpoints are written).
- A Python wrapper around Klipper batch mode in WSL2 (the commands are in the design document; `~/vtp2-klipper` in WSL holds a working setup).
- The virtual peel test (M5), Bayesian calibration of contact conductance and tack/weld thresholds (M4), micro-CT and video processing for validation.
