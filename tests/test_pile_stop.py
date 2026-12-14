"""The VTP driver stops when the pile under the nozzle leaves too little room below the exit."""
from pathlib import Path

import numpy as np

import vtp2  # noqa: F401
from vtp2.nozzle import AnalyticNozzle
from vtp2.rod import Rod
from vtp2.simulation import VTPConfig, VTPSimulation

ROOT = Path(__file__).resolve().parents[1]
H, R = 1.5e-3, 2.5e-4


def _sim_with_strand_under_nozzle(z_strand):
    """A stationary nozzle H above the bed, and a thread whose oldest part lies across under it at z_strand;
    the thread reaches the exit the long way round, so that part is more than 2 H back along the thread."""
    cfg = VTPConfig(material=str(ROOT / "materials" / "ninjaflex85a_placeholder.yaml"), thread_radius=R)
    nozzle = AnalyticNozzle(position0=(0.0, 0.0, H), velocity=(0.0, 0.0, 0.0), axis=(0, 0, -1), speed=0.03)
    sim = VTPSimulation(cfg, nozzle, out=None, verbose=False)
    h = 0.05e-3
    strand = np.stack([np.arange(2e-3, -2e-3 - 1e-12, -h), np.zeros(81), np.full(81, z_strand)], axis=1)
    up = np.stack([np.full(20, -2e-3), np.zeros(20), np.linspace(z_strand, H, 21)[1:]], axis=1)
    over = np.stack([np.linspace(-2e-3, 0.0, 41)[1:], np.zeros(40), np.full(40, H)], axis=1)
    sim.rod = Rod(np.vstack([strand, up, over]), radius=R, density=1200.0, E=1e5, G=1e5 / 3)
    return sim


def test_strand_on_the_bed_leaves_room():
    sim = _sim_with_strand_under_nozzle(R)
    assert abs(sim.pile_clearance() - (H - 2 * R)) < 1e-9
    assert sim.pile_stop() is None


def test_pile_reaching_up_under_the_nozzle_stops_the_run():
    sim = _sim_with_strand_under_nozzle(0.6e-3)
    assert abs(sim.pile_clearance() - (H - 0.6e-3 - R)) < 1e-9   # 0.65 mm: more than a thread diameter of room
    assert sim.pile_stop() is None
    sim = _sim_with_strand_under_nozzle(0.85e-3)
    assert abs(sim.pile_clearance() - (H - 0.85e-3 - R)) < 1e-9  # 0.40 mm: less than a 0.5 mm thread diameter
    assert sim.pile_stop() is None                                # not yet: a moving nozzle may pass over a fold
    sim.t += 0.5 * sim.cfg.pile_stop_time
    assert sim.pile_stop() is None
    sim.t += 0.5 * sim.cfg.pile_stop_time
    assert sim.pile_stop() is not None                            # still there after pile_stop_time: buried
    sim.cfg.pile_stop_diameters = None
    assert sim.pile_stop() is None


def test_a_fold_that_passes_resets_the_clock():
    sim = _sim_with_strand_under_nozzle(0.85e-3)
    assert sim.pile_stop() is None
    sim.t += 0.6 * sim.cfg.pile_stop_time
    sim.rod.x[:81, 2] = R                                         # the fold is left behind: room again
    assert sim.pile_stop() is None
    sim.rod.x[:81, 2] = 0.85e-3
    sim.t += 0.1 * sim.cfg.pile_stop_time
    assert sim.pile_stop() is None                                # back: the clock restarts here
    sim.t += 0.6 * sim.cfg.pile_stop_time
    assert sim.pile_stop() is None                                # 1.3 x pile_stop_time after the first sighting
    sim.t += 0.6 * sim.cfg.pile_stop_time
    assert sim.pile_stop() is not None


def test_thread_beside_the_face_does_not_count():
    """Old thread under the cone, just outside the face, may sit above the exit without blocking it."""
    sim = _sim_with_strand_under_nozzle(R)
    sim.rod.x[:81, 1] = 0.6e-3                   # the old strand runs 0.6 mm off the axis, beyond the 0.5 mm face
    sim.rod.x[:81, 2] = 1.2e-3
    assert sim.pile_clearance() == np.inf
    assert sim.pile_stop() is None
