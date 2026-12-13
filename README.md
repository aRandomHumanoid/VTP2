# VTP2: viscous thread printing simulator

Implementation of the [VTP simulator design document](https://claude.ai/artifact/TrTtmMTZZ6uki8QFdSsKp9) and its build plan, the [VTP2 design document](https://claude.ai/artifact/K4yPziSq3deQsoe6nHbjaL) (Klipper printer, this workstation, milestones M0 to M6).

The thread is a discrete viscoelastic rod (Discrete Elastic Rods family) with barrier contact. One implicit Newton solve per time step couples inertia, gravity, viscoelasticity, contact, tack and welds; a staggered thermal step follows. Nozzle motion and feed come from Klipper batch-mode replays.

## Setup

```
python -m venv .venv
.venv/Scripts/python -m pip install -e .[test]      # numpy, scipy, jax[cpu], ipctk, h5py, pyyaml, pytest
.venv/Scripts/python -m pytest -q                    # 71 tests, about 35 s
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
| `vtp2/contact/tube.py` | Thread-thread contact for thick threads: vertex-segment log barrier with thickness and conservative CCD on the same pairs | M0 |
| `vtp2/contact/plane.py` | Bed or moving belt: barrier, smoothed Coulomb friction, tack well | M0, M4 |
| `vtp2/solver/stepper.py` | Incremental potential, Newton with true-Hessian-first directions, predictor, intersection-free line search, adaptive barrier stiffness | M0 |
| `vtp2/nozzle.py`, `vtp2/feed.py` | Material entering at the nozzle (clamped edge, insertion at 2 h0), analytic nozzle paths | M1 |
| `vtp2/thermal.py`, `vtp2/material.py` | Radial-shell heat model, convection correlations, radiation, contact conduction, Nakamura solidification, latent heat; YAML material cards | M2 |
| `vtp2/klipper/replay.py` | Klipper dump reader (queue_step decoding), CoreXY and Cartesian kinematics, half-step path reconstruction, nozzle from replay | M3 |
| `vtp2/extruder.py` | Gear slip, filament spring, melt compressibility, nozzle flow; first-order fit | M3 |
| `vtp2/welding.py` | Weld formation, Pokluda neck growth, bond springs | M4 |
| `vtp2/simulation.py` | Coupled VTP step: insertion, material from T and chi, tack, welds, mechanics, heat, remeshing; HDF5 output, manifest, checkpoints | M4, M5 |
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
| M1 Viscous thread | Newtonian limit, insertion, refinement, coarsening, coiling and sewing-machine cases | Trouton stretching 3 mu A eps_dot; volume conservation of insertion; refinement/coarsening conserve mass, volume, momentum | Ribe / Brun reference curves for the 2% frequency gate |
| M2 Viscoelasticity, heat, solidification | Maxwell modes, radial shells, convection, radiation, Nakamura, latent heat, material cards | Maxwell relaxation exact; lumped cooling (2%); radial conduction vs Bessel series at Bi = 1 (2%); Nakamura; adiabatic latent-heat rise | Measured material card; IR cooling curve of a hanging strand |
| M3 Process inputs | Klipper replay, CoreXY/Cartesian, extruder model | Synthetic step streams reconstructed within one microstep; a genuine Klipper batch dump (CoreXY, MZV shaping, pressure advance): 21 mm of filament, every wiggle corner within 0.35 mm, print time consistent; extruder step response and slip | The printer's own printer.cfg and MCU dictionary; accelerometer, video and flow-step data; nozzle-exit CFD table |
| M4 Single-line VTP | Coupled VTP step with tack and welds; single-line and stationary cases | Neck growth vs Frenkel-Pokluda small-angle solution (5%); weld and tack mechanics | Single-line prints, video, IR, two-strand tests |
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

## Runs so far (placeholder material where it applies)

| Case | Result |
| --- | --- |
| M0 belt coiling, belt speed / feed speed 0 to 1.2, 30 s each | No unconverged steps; contact never below 1.004 thickness; 2.0 to 3.4 Newton iterations per step; 2 to 10 min per run. Coiling at 0 and 0.2 (static belt: 3.7 turns at radius 1.01 gravito-bending lengths), meandering at 0.4, loops at 0.6 and 0.8, straight from 1.0. One seed each; thresholds still to compare with Jawed et al. 2014 |
| M1 viscous coiling, 2, 4 and 8 cm, 12 s each | All three ran to 12 s (6000 steps each) with no unconverged steps; the earlier crash at 8.12 s is fixed (see the contact finding above). Newton iterations per step 4.2, 5.3 and 6.9; vertices 491, 933 and 1791; wall time 11, 20 and 53 min (`runs/m1/sweep4.log`). **No coiling frequency yet:** the logged values (0.28, 0.08 and 0.14 Hz) are not valid. The thread does not settle into one rotation direction, and from about 4 s the pile (3 to 7 mm) covers the 3 mm probe. Measured instead at 0.35 H, clear of the pile, over the last 7 s: the thread turns in half-second spells of up to 1 to 2 turns per second, either way but mostly clockwise, with stalls between; it gains only 1.0 to 1.8 net turns out of 4.6 to 9.6 turned in all (sampled at 5 Hz); and the crossing point wanders within about 3 mm of the axis (median 1 mm) instead of circling it. Charts: `runs/view/m1_rotation.html`; 3D: `runs/view/m1_heights.html`. Steady coiling is expected at these settings, so the cause needs finding before any comparison with Ribe / Brun. Runs still stop at a third of the height, since the nozzle collider is not built |
| M3 Klipper-driven wiggle, 0.5 s | The real Klipper dump drives the coupled simulation end to end: 789 vertices, 6.1 Newton iterations per step, no unconverged steps |
| M4 single line, V* = 0.3, H* = 3, 1 s | 605 vertices, 324 welds, 7.3 Newton iterations per step, one unconverged step |

## Not built yet

- The nozzle tip as a moving rigid collider (M3); a pile that reaches the nozzle is out of scope until then.
- The nozzle-exit flow table (OpenFOAM + rheoTool); die swell is a fixed thread radius for now.
- Friction between threads (bed friction is in); per-pair contact thickness from the current radius.
- Error-controlled time steps (the step is fixed by the insertion rule); checkpoint resume (checkpoints are written).
- A Python wrapper around Klipper batch mode in WSL2 (the commands are in the design document; `~/vtp2-klipper` in WSL holds a working setup).
- The virtual peel test (M5), Bayesian calibration of contact conductance and tack/weld thresholds (M4), micro-CT and video processing for validation.
