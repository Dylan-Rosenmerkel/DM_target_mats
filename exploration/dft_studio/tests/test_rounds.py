"""The rounds of exact exchange: which mixture of the earlier ones to go on with, and which states to fill at the start."""

import numpy as np
import pytest

from studio.planewave.exchange import Exchange
from studio.planewave.levels import pick
from studio.planewave.rounds import Rounds, difference
from studio.planewave.scf import outside

SIZE, FILLED = 40, 4


class Model:
    """Electrons on SIZE places at two momenta. The exchange takes the product of the density matrix and a positive matrix K, place by place, so it is linear
    and lowers the filled states like the real one. strength: how strongly the states depend on it."""

    def __init__(self, strength):
        rng = np.random.default_rng(4)
        x = np.arange(SIZE)
        self.K = strength * np.exp(-((x[:, None] - x) ** 2) / 18)
        self.weights = [0.25, 0.75]
        self.H = []
        for _ in self.weights:
            hop = -0.5 * (np.eye(SIZE, k=1) + np.eye(SIZE, k=-1)) + np.diag(rng.normal(size=SIZE) / 4)
            self.H.append(hop + 0.2j * (np.eye(SIZE, k=1) - np.eye(SIZE, k=-1)))

    def exchange(self, states):
        """V for each momentum."""
        P = sum(w * 2 * x @ x.conj().T for w, x in zip(self.weights, states))
        return [-self.K * P / 2 for _ in states]

    def lowest(self, V):
        return [np.linalg.eigh(H + v)[1][:, :FILLED] for H, v in zip(self.H, V)]

    def run(self, keep, most=100):
        """(rounds, the last states)"""
        states, past = self.lowest([0, 0]), Rounds(keep)
        for n in range(most):
            vectors = [Exchange.shaped(x, v @ x)[0] for x, v in zip(states, self.exchange(states))]
            past.add(states, [np.full(FILLED, 2.0)] * 2, self.weights, vectors)
            if n and past.step() < 1e-12:
                return n, states
            vectors, energy = past.go_on(states, vectors, Exchange.shaped, 1e-13)
            if n < 2:  # still the exchange of the last states alone, which is known exactly
                own = zip(self.weights, states, self.exchange(states))
                assert energy == pytest.approx(sum(w * np.vdot(x, v @ x).real for w, x, v in own), rel=1e-6)
            assert past.inputs[-1].sum() == pytest.approx(1)
            states = self.lowest([-F @ F.conj().T for F in vectors])
        return most, states


def test_mixing_ends_at_the_same_states():
    """Where the plain way works as well, and in fewer rounds where it is slow."""
    model = Model(1.0)
    plain, x = model.run(1)
    mixed, y = model.run(4)
    assert 80 < plain < 100 and mixed < 0.4 * plain
    assert sum(difference(a, b) for a, b in zip(x, y)) < 1e-9
    # and those are states in their own exchange
    for H, v, a in zip(model.H, model.exchange(y), y):
        out = (H + v) @ a
        assert np.abs(out - a @ (a.conj().T @ out)).max() < 1e-5


def test_the_difference_of_nearly_equal_states():
    """In single precision, where the difference of the squares would have no correct digit."""
    rng = np.random.default_rng(1)
    a = np.linalg.qr(rng.normal(size=(300, 12)) + 1j * rng.normal(size=(300, 12)))[0]
    b = np.linalg.qr(a + 1e-5 * rng.normal(size=a.shape))[0]
    want = (np.abs(a @ a.conj().T - b @ b.conj().T) ** 2).sum()
    assert want < 1e-6
    assert difference(a.astype(np.complex64), b.astype(np.complex64)) == pytest.approx(want, rel=0.02)


@pytest.mark.parametrize(
    'e, n, want',
    [
        # whole levels are filled from below
        ([0, 1, 1, 1, 3, 3, 3], 4, [0, 1, 2, 3]),
        # a single level has come below the threefold one: it stays empty
        ([0, 0.9, 1, 1, 1, 3, 3, 3], 4, [0, 2, 3, 4]),
        # filled and empty levels, of which the last may go on
        ([0, 1, 1, 1, 1.5, 1.5, 3], 6, [0, 1, 2, 3, 4, 5]),
        # not even then may a deep level be empty
        ([0, 9, 9, 9, 12, 12], 3, None),
        ([0, 9, 9, 9, 12, 12], 5, None),
    ],
)
def test_whole_levels(e, n, want):
    found = pick(0.05 * np.array(e) + 1e-6 * np.arange(len(e)), n)
    assert (found is None and want is None) or list(found) == want


def test_an_empty_state_below_a_filled_one():
    """The states that a search adds to the filled ones, wherever they are in the order of the energies."""
    q = np.linalg.qr(np.random.default_rng(2).normal(size=(50, 6)))[0]
    below, x = q[:, [0, 1, 3]], q[:, :5]
    new = outside(below, x)
    assert new.shape == (50, 2) and np.allclose(below.T @ new, 0) and np.allclose(new.T @ new, np.eye(2))
    assert np.allclose(new @ (new.T @ q[:, [2, 4]]), q[:, [2, 4]])
