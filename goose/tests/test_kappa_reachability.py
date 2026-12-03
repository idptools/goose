"""Verify kappa rounding, exact small-space rejection, and API acceptance."""

import importlib
from itertools import combinations

import numpy as np
import pytest

from goose import create
from goose.backend_property_calculation.calculate_kappa import (
    _small_composition_kappas,
    analytical_deltamax,
    analytical_deltamax_vectorized,
    kappa,
    kappa_target_is_unreachable,
)
from goose.backend_property_calculation.calculate_properties_batch import sequences_to_matrices
from goose.backend_property_optimization.optimize_kappa import optimize_kappa
from goose.backend_sequence_generation import sequence_generation
from goose.goose_exceptions import GooseFail


SPARSE_SEQUENCE = 'KE' + 'G' * 48


def legacy_ordered_normalization(charges, window, overall):
    """Reference for the original small-batch accumulation order."""
    length = len(charges)
    positive = np.count_nonzero(charges == 1)
    negative = np.count_nonzero(charges == -1)
    segregated = np.zeros(length + 2 * window, dtype=np.int8)
    segregated[window:window + positive] = 1
    segregated[window + length - negative:window + length] = -1
    n_windows = len(segregated) - window + 1
    total = 0.0
    for start in range(n_windows):
        segment = segregated[start:start + window]
        fa = np.count_nonzero(segment == 1) * (1.0 / window)
        fb = np.count_nonzero(segment == -1) * (1.0 / window)
        local = (fa - fb) * (fa - fb) / (fa + fb) if fa + fb else 0.0
        difference = local - overall
        total += difference * difference
    return total * (1.0 / n_windows)


@pytest.mark.parametrize(('rows', 'length'), [(1, 6), (10, 100), (50, 200)])
@pytest.mark.parametrize('window', [5, 6])
def test_vectorized_small_batch_keeps_legacy_summation(rows, length, window):
    rng = np.random.default_rng(12)
    charges = rng.integers(-1, 2, size=(rows, length), dtype=np.int8)
    overall = rng.uniform(0.0, 1.0, size=rows)
    expected = np.array([legacy_ordered_normalization(row, window, value)
                         for row, value in zip(charges, overall)])
    np.testing.assert_array_equal(analytical_deltamax(charges, window, overall), expected)


@pytest.mark.parametrize(('rows', 'length'), [(51, 200), (10, 201)])
def test_large_batch_retains_its_original_normalization(rows, length):
    rng = np.random.default_rng(7)
    charges = rng.integers(-1, 2, size=(rows, length), dtype=np.int8)
    overall = rng.uniform(0.0, 1.0, size=rows)
    np.testing.assert_array_equal(analytical_deltamax(charges, 6, overall),
                                  analytical_deltamax_vectorized(charges, 6, overall))


def test_reachability_checks_discrete_scores_and_leaves_large_spaces_to_search():
    # With one charge of each sign at length 50, no pattern has kappa near
    # zero or 0.25. The second target is in the range but between scores.
    assert kappa_target_is_unreachable(50, 1, 1, 0, 0.03)
    assert kappa_target_is_unreachable(50, 1, 1, 0.25, 0.03)
    adjacent = kappa(sequences_to_matrices([SPARSE_SEQUENCE]))[0]
    assert not kappa_target_is_unreachable(50, 1, 1, adjacent, 0)
    assert not kappa_target_is_unreachable(50, 10, 10, 0, 0.03)
    assert kappa_target_is_unreachable(128, 1, 1, 0, 0.03)


@pytest.mark.parametrize(('length', 'positive', 'negative'), [(6, 2, 1), (10, 1, 3), (12, 2, 2)])
def test_anchored_patterns_cover_every_unrestricted_score(length, positive, negative):
    positions = set(range(length))
    patterns = []
    for positives in combinations(sorted(positions), positive):
        for negatives in combinations(sorted(positions.difference(positives)), negative):
            pattern = np.zeros(length, dtype=np.int8)
            pattern[list(positives)] = 1
            pattern[list(negatives)] = -1
            patterns.append(pattern)

    unrestricted = np.unique(kappa(np.array(patterns), is_ternarized=True))
    anchored = _small_composition_kappas(length, positive, negative)
    nearest = np.min(np.abs(unrestricted[:, None] - anchored), axis=1)
    assert np.all(nearest < 1e-12)


def test_fixed_charge_preflight_rejects_before_sampling(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail('Impossible target reached the candidate sampler.')

    monkeypatch.setattr(sequence_generation.SequenceGenerator, 'generate_sequences_vectorized', unexpected)
    with pytest.raises(GooseFail, match='unreachable.*1 positive and 1 negative'):
        create.sequence(50, FCR=0.041, NCPR=0, kappa=0.25)


def test_feasible_kappa_still_uses_disorder_filter_and_exact_tolerance(monkeypatch):
    matrix = sequences_to_matrices([SPARSE_SEQUENCE])
    target = kappa(matrix)[0]
    predictions = []

    def predict(sequences, **kwargs):
        predictions.extend(sequences)
        return [(sequence, np.ones(len(sequence))) for sequence in sequences]

    monkeypatch.setattr(sequence_generation.SequenceGenerator, 'generate_sequences_vectorized',
                        lambda *args, **kwargs: matrix.copy())
    monkeypatch.setattr(sequence_generation.meta, 'predict_disorder', predict)
    assert create.sequence(50, FCR=0.04, NCPR=0, kappa=target, kappa_tolerance=0,
                           attempts=1, batch_size=1) == SPARSE_SEQUENCE
    assert predictions == [SPARSE_SEQUENCE]
    assert optimize_kappa(matrix, target, kappa_tolerance=0, num_iterations=0) == [SPARSE_SEQUENCE]
    assert optimize_kappa(matrix, np.nextafter(target, 0), kappa_tolerance=0, num_iterations=0) is None


def test_optimizer_preserves_best_effort_mode_for_unreachable_targets(monkeypatch):
    module = importlib.import_module('goose.backend_property_optimization.optimize_kappa')
    moves = []

    def decrease(sequences, **kwargs):
        moves.append(True)
        return sequences

    monkeypatch.setattr(module, 'decrease_kappa', decrease)
    matrix = sequences_to_matrices([SPARSE_SEQUENCE])
    assert optimize_kappa(matrix, 0, kappa_tolerance=0.03, num_iterations=1) is None
    assert moves == []
    assert optimize_kappa(matrix, 0, kappa_tolerance=0.03, num_iterations=1,
                          only_return_within_tolerance=False) == [SPARSE_SEQUENCE]
    assert moves
