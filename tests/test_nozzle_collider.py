"""The nozzle tip as a moving rigid collider, and prescribed nozzle motion that would collide."""
import math

import numpy as np
import pytest

import vtp2  # noqa: F401
from vtp2.contact import NozzleCollider, TubeContact
from vtp2.rod import Rod
from vtp2.solver import Stepper

R_TIP, R_THREAD, DHAT = 5e-4, 5e-5, 2e-5


def _collider(**kw):
    c = NozzleCollider(R_TIP, math.radians(45.0), 3e-3, radius=R_THREAD, dhat=DHAT, kappa=1.0, **kw)
    c.n_exempt = 1  # only the anchor (the last vertex) is exempt in these tests
    return c


def test_gaps_follow_the_face_and_the_cone():
    c = _collider()
    anchor = np.array([0.0, 0.0, 1e-3])
    pts = np.array([
        [2e-4, 0.0, 1e-3 - 3e-4],                       # under the face: 0.3 mm below the exit plane
        [R_TIP + 1e-4 + 2e-4, 0.0, 1e-3 + 1e-4],        # beside the cone, 0.1 mm above the face
        [1e-4, 0.0, 1e-3 + 1e-4],                       # inside the tip
    ])
    g = c.gaps(np.vstack([pts, anchor]))
    assert g[0] == pytest.approx(3e-4 - R_THREAD)
    # cone line rho = R_TIP + a at 45 degrees: distance from (R_TIP + 3e-4, 1e-4) is (3e-4 - 1e-4) / sqrt(2)
    assert g[1] == pytest.approx(2e-4 / math.sqrt(2) - R_THREAD)
    assert g[2] < 0
    assert c.energy(np.vstack([pts, anchor])) == np.inf


RHO_CONE = R_TIP + 1e-5 + (R_THREAD + 0.5 * DHAT) * math.sqrt(2)  # at height 1e-5 above the face


def test_gradient_matches_finite_differences_and_hessian_is_psd():
    rng = np.random.default_rng(2)
    c = _collider()
    anchor = np.array([0.0, 0.0, 1e-3])
    pts = np.array([
        [1e-4, 5e-5, 1e-3 - R_THREAD - 0.6 * DHAT],                # just under the face
        [0.8 * RHO_CONE, 0.6 * RHO_CONE, 1e-3 + 1e-5],             # half the barrier range from the cone
        [2e-3, 0.0, 0.0],                                          # far away
    ])
    x = np.vstack([pts, anchor])
    assert np.all(c.gaps(x)[:2] < DHAT)
    g, H = c.gradient_hessian(x)
    assert np.linalg.norm(g) > 0
    eps = 1e-10
    for _ in range(6):
        d = rng.standard_normal(x.shape)
        fd = (c.energy(x + eps * d) - c.energy(x - eps * d)) / (2 * eps)
        assert fd == pytest.approx(g @ d.ravel(), rel=1e-4)
    assert abs(g.reshape(-1, 3).sum(axis=0)).max() < 1e-9 * abs(g).max()  # translation invariant
    assert np.linalg.eigvalsh(H.toarray()).min() > -1e-9 * abs(H).max()


def test_exempt_extrudate_is_ignored():
    c = _collider()
    x = np.array([[0.0, 0.0, 1e-3 - 1e-5], [0.0, 0.0, 1e-3]])  # touching the face
    c.n_exempt = 2
    assert c.energy(x) == 0.0
    c.n_exempt = 1
    assert c.energy(x) == np.inf


def test_step_size_stops_the_tip_short_of_a_vertex():
    c = _collider()
    x0 = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1e-3]])
    x1 = x0.copy()
    x1[1, 2] = 0.0                     # the nozzle plunges through the vertex
    alpha = c.step_size(x0, x1)
    g0 = c.gaps(x0)[0]
    xa = x0 + alpha * (x1 - x0)
    assert 0 < alpha < 1
    assert c.gaps(xa)[0] >= 0.1 * g0 * 0.999
    x2 = x0.copy()
    x2[0, 0] += 1e-4                   # sliding sideways far below the face: free
    assert c.step_size(x0, x2) == 1.0


def _thread_under_nozzle():
    """A free strand lying under the nozzle face, joined by a long edge to the anchor at the exit."""
    r = R_THREAD
    xs = np.linspace(-4e-4, 4e-4, 9)
    strand = np.stack([xs, np.zeros(9), np.zeros(9)], axis=1)
    x = np.vstack([strand, [[7e-4, 2e-4, 6e-4], [0.0, 2e-4, 6e-4]]])  # the last vertex is the anchor
    return Rod(x, radius=r, density=1200.0, E=1e5, G=1e5 / 3, natural="initial")


def test_nozzle_plunging_onto_a_strand_pushes_it_instead_of_failing():
    """The prescribed anchor jumps 0.58 mm down, which would put the tip inside the strand. The step must fall
    back to reaching the target through a penalty and push the strand ahead of the face."""
    rod = _thread_under_nozzle()
    c = _collider(exempt_length=0.0)
    st = Stepper(rod, h=1e-2, gravity=(0, 0, 0), extras=[c], max_iter=100)
    c.begin_step(rod.x)
    c.n_exempt = 2
    target = rod.x[-1] + np.array([0.0, 0.0, -5.8e-4])
    dofs = rod.position_dofs([rod.n - 1])
    info = st.step(dofs, target)
    assert info.soft_prescribed
    assert info.prescribed_residual < 1e-6
    assert np.all(c.gaps(rod.x) > 0)
    assert rod.x[:9, 2].mean() < -1e-4    # the strand under the face was pushed down (and tilted aside)


def test_prescribed_vertex_sweeping_into_a_strand_pushes_it():
    """The M4 failure: the clamped thread at the exit is moved into another strand by the nozzle's motion."""
    r = R_THREAD
    xs = np.linspace(0.0, 1e-3, 21)
    strand = np.stack([xs, np.zeros(21), np.zeros(21)], axis=1)                 # vertices 0..20
    up = np.array([[1e-3, 0.0, 3e-4], [1e-3, 0.0, 6e-4], [6e-4, 1.5 * r, 6e-4], [6e-4, 1.5 * r, 2 * r - 2e-6]])
    rod = Rod(np.vstack([strand, up]), radius=r, density=1200.0, E=1e5, G=1e5 / 3, natural="initial")
    sc = TubeContact(thickness=2 * r, dhat=0.1 * r, kappa=1.0)
    sc.kappa = sc.kappa_for_load(1e-6)
    sc.set_topology(rod.x)
    st = Stepper(rod, h=1e-2, gravity=(0, 0, 0), self_contact=sc, max_iter=100)
    n = rod.n
    # the last two vertices are clamped at the nozzle; move them 0.1 mm towards -y, across the strand
    dofs = rod.position_dofs([n - 2, n - 1])
    target = np.concatenate([rod.x[n - 2] + [0.0, -1e-4, 0.0], rod.x[n - 1] + [0.0, -1e-4, 0.0]])
    info = st.step(dofs, target)
    assert info.soft_prescribed
    assert info.prescribed_residual < 1e-6
    sc.build_candidates(rod.x)
    assert sc.min_gap(rod.x) > 0


def test_stub_keeps_thread_a_full_thickness_from_the_clamped_edge():
    """With the clamped edge as a stub of thread radius below the face, a vertex beside it needs 2 r of clearance."""
    c = _collider(stub_length=1e-4)
    anchor = np.array([0.0, 0.0, 1e-3])
    beside = np.array([2.5 * R_THREAD, 0.0, 1e-3 - 9e-5])   # beside the stub, nearer it than the face
    below = np.array([0.0, 0.0, 1e-3 - 1e-4 - 3 * R_THREAD])  # below the stub's end
    g = c.gaps(np.vstack([beside, below, anchor]))
    assert g[0] == pytest.approx(2.5 * R_THREAD - R_THREAD - R_THREAD)  # distance to the stub side minus r
    assert g[1] == pytest.approx(3 * R_THREAD - R_THREAD - R_THREAD)  # the capsule's rounded end reaches r further
    inside = np.array([0.5 * R_THREAD, 0.0, 1e-3 - 5e-5])
    assert c.energy(np.vstack([inside, anchor])) == np.inf


def test_inactive_tail_leaves_the_clamped_edge_out_of_thread_contact():
    r = R_THREAD
    xs = np.linspace(0.0, 1e-3, 21)
    strand = np.stack([xs, np.zeros(21), np.zeros(21)], axis=1)
    hook = np.array([[1e-3, 0.0, 3e-4], [5e-4, 0.0, 3e-4], [5e-4, 0.0, 2 * r + 1e-6], [5e-4, 0.0, 2 * r + 5e-5]])
    x = np.vstack([strand, hook])            # the last two vertices sit over vertex 10 of the strand
    sc = TubeContact(thickness=2 * r, dhat=0.1 * r)
    sc.set_topology(x)
    c_all = sc.build_candidates(x)
    n = len(x)
    assert np.any(c_all[:, 0] >= n - 2) or np.any(c_all[:, 1] >= n - 2)
    sc.inactive_tail = 2
    c = sc.build_candidates(x)
    assert len(c) and np.all(c[:, 0] < n - 2) and np.all(c[:, 1] < n - 2)
