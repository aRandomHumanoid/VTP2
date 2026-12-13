import numpy as np

from vtp2.contact import Ties


def _two_strands():
    """Two parallel strands 2 mm apart, as one rod folded back (vertex 0..9 out, 10..19 back)."""
    s = np.linspace(0.0, 9e-3, 10)
    out = np.stack([s, np.zeros(10), np.zeros(10)], axis=1)
    back = np.stack([s[::-1], np.full(10, 2e-3), np.zeros(10)], axis=1)
    return np.concatenate([out, back])


def test_gradient_and_hessian_match_finite_differences():
    rng = np.random.default_rng(1)
    x = _two_strands()
    t = Ties(k=50.0, exclude=4, spacing=2)
    assert t.detect_pairs(x, 2.1e-3) > 0
    assert t.detect_anchors(x, np.full(len(x), 1e-3), gap=2e-3) == len(x)
    t.a, t.p = t.a[:5], t.p[:5]
    x1 = x + 1e-4 * rng.standard_normal(x.shape)
    g, H = t.gradient_hessian(x1)
    eps = 1e-8
    q = x1.ravel()
    for idx in rng.choice(q.size, 12, replace=False):
        dq = np.zeros_like(q)
        dq[idx] = eps
        fd = (t.energy((q + dq).reshape(-1, 3)) - t.energy((q - dq).reshape(-1, 3))) / (2 * eps)
        assert abs(fd - g[idx]) < 1e-6 * max(1.0, abs(g[idx]))
        gp, _ = t.gradient_hessian((q + dq).reshape(-1, 3))
        gm, _ = t.gradient_hessian((q - dq).reshape(-1, 3))
        np.testing.assert_allclose((gp - gm) / (2 * eps), H[:, idx].toarray().ravel(), atol=1e-4)


def test_ties_resist_sliding_not_only_separation():
    x = _two_strands()
    t = Ties(k=50.0, exclude=4, spacing=2)
    t.detect_pairs(x, 2.1e-3)
    slid = x.copy()
    slid[10:, 0] += 0.2e-3  # the return strand slides 0.2 mm along the first, keeping its distance
    assert t.energy(x) == 0.0
    assert t.energy(slid) > 0.5 * 50.0 * (0.2e-3) ** 2 * len(t.i) * 0.99


def test_neighbours_along_the_thread_never_tie():
    x = _two_strands()
    t = Ties(k=1.0, exclude=4, spacing=1)
    t.detect_pairs(x, 5e-3)  # reach covers several vertices along each strand
    assert np.all(t.j - t.i > 4)


def test_one_tie_per_block_and_no_duplicates_on_redetection():
    x = _two_strands()
    t = Ties(k=1.0, exclude=4, spacing=2)
    n1 = t.detect_pairs(x, 2.1e-3)
    assert t.detect_pairs(x, 2.1e-3) == 0
    keys = set(zip((t.i // 2).tolist(), (t.j // 2).tolist()))
    assert len(keys) == n1


def test_anchors_only_for_vertices_touching_the_plate():
    x = _two_strands()
    x[:, 2] = np.linspace(1e-3, 3e-3, len(x))
    t = Ties(k=1.0)
    n = t.detect_anchors(x, np.full(len(x), 1e-3), gap=0.2e-3)
    assert n > 0 and np.all(x[t.a, 2] - 1e-3 < 0.2e-3)
    assert t.detect_anchors(x, np.full(len(x), 1e-3), gap=0.2e-3) == 0


def test_remap_keeps_ties_on_the_same_material_points():
    x = _two_strands()
    t = Ties(k=1.0, exclude=4, spacing=2)
    t.detect_pairs(x, 2.1e-3)
    t.detect_anchors(x, np.full(len(x), 0.0), gap=1e-9)  # all at z = 0: every vertex anchored
    pts = {(int(a), int(b)) for a, b in zip(t.i, t.j)}
    # split edge 3: vertices above 3 shift up by one
    t.remap_split(3)
    shift = lambda v: v + 1 if v > 3 else v
    assert {(int(a), int(b)) for a, b in zip(t.i, t.j)} == {(shift(a), shift(b)) for a, b in pts}
    assert 4 not in set(t.a.tolist()) and t.a.size == len(x)
    # merge vertex 7 (after the split): ties on it are dropped, indices above shift down
    before = {(int(a), int(b)) for a, b in zip(t.i, t.j)}
    t.remap_merge(7)
    down = lambda v: v - 1 if v > 7 else v
    assert {(int(a), int(b)) for a, b in zip(t.i, t.j)} == {(down(a), down(b)) for a, b in before if 7 not in (a, b)}
    assert t.a.size == len(x) - 1
    # insert before last on a rod of n vertices: only the old last vertex moves
    n = int(max(t.j.max(), t.a.max())) + 1
    t.remap_insert_before_last(n)
    assert n in set(t.a.tolist()) and (n - 1) not in set(t.a.tolist())


def test_anchors_follow_the_belt():
    x = np.zeros((3, 3))
    t = Ties(k=1.0, velocity=(0.01, 0.0))
    t.detect_anchors(x, np.zeros(3), gap=1e-6)
    t.advance(0.5)
    np.testing.assert_allclose(t.p[:, 0], 0.005)
