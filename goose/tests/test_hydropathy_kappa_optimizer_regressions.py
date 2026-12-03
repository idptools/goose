"""Regression coverage for the class-preserving hydropathy optimizer and the kappa minimizer."""

import numpy as np
import pytest

from goose.backend_property_calculation.calculate_kappa import kappa
from goose.backend_property_calculation.calculate_properties_batch import sequences_to_matrices
from goose.backend_property_optimization import optimize_kappa as kappa_optimizer
from goose.backend_property_optimization.minimize_kappa import efficient_kappa_minimization
from goose.backend_property_optimization.optimize_hydropathy import (
    optimize_hydropathy_within_class_avoid_original_residues,
)


SEGREGATED = 'K' * 10 + 'G' * 20 + 'E' * 10


def test_class_hydropathy_optimizer_stops_at_the_target():
    # Only position 5 can change, and M at that position gives exactly the target hydropathy.
    result = optimize_hydropathy_within_class_avoid_original_residues(
        'GGGGGAGGGG', 'GGGGGIGGGG', target_hydropathy=4.33, hydropathy_tolerance=0.07)
    assert result == 'GGGGGMGGGG'


def test_class_hydropathy_optimizer_rejects_moves_away_from_the_target():
    # Every allowed replacement for M (I, L or V) moves the hydropathy further from the target.
    result = optimize_hydropathy_within_class_avoid_original_residues(
        'GGGGGAGGGG', 'GGGGGMGGGG', target_hydropathy=4.25, max_iterations=5, hydropathy_tolerance=0.07)
    assert result == 'GGGGGMGGGG'


def seed_numpy_calls(monkeypatch):
    seed = np.random.RandomState(7)
    for name in ('choice', 'shuffle', 'permutation'):
        monkeypatch.setattr(np.random, name, getattr(seed, name))


def test_kappa_minimization_returns_the_lowest_kappa_sequence(monkeypatch):
    seed_numpy_calls(monkeypatch)
    # Alternating charges are already as well mixed as possible. No swap improves the
    # sequence, so the minimizer shuffles it and has to return the starting sequence.
    start = np.array([[1, -1] * 20], dtype=np.int8)
    result = efficient_kappa_minimization(start.copy(), max_iterations=4)
    np.testing.assert_array_equal(result, start)


def test_kappa_minimization_lowers_kappa_of_segregated_charges(monkeypatch):
    seed_numpy_calls(monkeypatch)
    # Ten iterations are not enough to get stuck here, so the lower kappa
    # sequence is only returned because kappa is checked again at the end.
    start = np.array([[1] * 10 + [0] * 20 + [-1] * 10], dtype=np.int8)
    result = efficient_kappa_minimization(start.copy(), max_iterations=10)
    assert kappa(result, is_ternarized=True)[0] < kappa(start, is_ternarized=True)[0]
    assert sorted(result[0]) == sorted(start[0])


def test_kappa_optimizer_shuffles_a_sequence_the_minimizer_cannot_improve(monkeypatch):
    seed_numpy_calls(monkeypatch)
    shuffled = []
    shuffle = kappa_optimizer.shuffle_sequence_return_matrix

    def record_shuffle(seq_array, num_shuffles, fixed_indices=None):
        shuffled.append(fixed_indices)
        return shuffle(seq_array, num_shuffles=num_shuffles, fixed_indices=fixed_indices)

    # Neither step changes the sequence, so it is stuck when the minimizer is called.
    monkeypatch.setattr(kappa_optimizer, 'decrease_kappa', lambda seqs, fixed_indices=None: seqs)
    monkeypatch.setattr(kappa_optimizer, 'efficient_kappa_minimization', lambda seqs, iters, fixed_indices=None: seqs)
    monkeypatch.setattr(kappa_optimizer, 'shuffle_sequence_return_matrix', record_shuffle)
    result = kappa_optimizer.optimize_kappa(sequences_to_matrices([SEGREGATED]), 0.05, num_iterations=2,
                                            only_return_within_tolerance=False, fixed_indices=[0, 39])
    assert shuffled == [[0, 39]]
    assert result[0] != SEGREGATED and sorted(result[0]) == sorted(SEGREGATED)
    assert (result[0][0], result[0][39]) == ('K', 'E')


def test_kappa_optimizer_keeps_a_sequence_the_minimizer_improved(monkeypatch):
    mixed = np.array([[1, 0, -1, 0] * 10], dtype=np.int8)

    def unexpected(*args, **kwargs):
        pytest.fail('A sequence with lower kappa should not be shuffled.')

    monkeypatch.setattr(kappa_optimizer, 'decrease_kappa', lambda seqs, fixed_indices=None: seqs)
    monkeypatch.setattr(kappa_optimizer, 'efficient_kappa_minimization', lambda seqs, iters, fixed_indices=None: mixed)
    monkeypatch.setattr(kappa_optimizer, 'shuffle_sequence_return_matrix', unexpected)
    result = kappa_optimizer.optimize_kappa(sequences_to_matrices([SEGREGATED]), 0.05, num_iterations=2,
                                            only_return_within_tolerance=False)
    assert result == ['KGEG' * 10]
