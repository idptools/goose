"""Check that normalization reuse leaves kappa values and tolerance gates intact."""

from collections import OrderedDict

import numpy as np
import pytest

from goose.backend_property_calculation import calculate_kappa as scoring
from goose.backend_property_optimization.optimize_kappa import optimize_kappa


@pytest.fixture(autouse=True)
def empty_normalization_cache(monkeypatch):
    monkeypatch.setattr(scoring, '_normalization_cache', OrderedDict())


def uncached_kappa(charges, *, flatten=False):
    """Score each normalization from the whole input batch as before caching."""
    valid = np.any(charges == 1, axis=1) & np.any(charges == -1, axis=1)
    valid_charges = charges[valid]
    values = []
    for window in (5, 6):
        padded = np.pad(valid_charges, ((0, 0), (window, window)))
        overall = scoring.global_asymmetry(padded)
        delta = scoring.patterning_asymmetry(padded, window, overall)
        deltamax = scoring.analytical_deltamax(valid_charges, window, overall)
        values.append(delta * (1.0 / deltamax))
    average = (values[0] + values[1]) * 0.5
    result = np.full(len(charges), -1.0)
    result[valid] = np.minimum(average, 1.0) if flatten else average
    return result


@pytest.mark.parametrize(('rows', 'length'), [(1, 10), (50, 200), (51, 200), (8, 201)])
@pytest.mark.parametrize('flatten', [False, True])
def test_cold_and_warm_scores_match_uncached_scores_exactly(rows, length, flatten):
    rng = np.random.default_rng(5)
    charges = rng.choice([-1, 0, 1], size=(rows, length), p=[0.2, 0.65, 0.15]).astype(np.int8)
    charges[:, :2] = [1, -1]
    expected = uncached_kappa(charges, flatten=flatten)
    np.testing.assert_array_equal(scoring.kappa(charges, is_ternarized=True, flatten=flatten), expected)
    np.testing.assert_array_equal(scoring.kappa(charges, is_ternarized=True, flatten=flatten), expected)


def test_arrangements_reuse_normalization_and_misses_stay_batched(monkeypatch):
    charges = np.array([
        [1, -1, 1, 0, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0, 1, -1],
        [-1, -1, 1, 0, 0, 0, 0, 0],
    ], dtype=np.int8)
    expected = uncached_kappa(charges)
    assert expected[0] != expected[1]

    calls = []
    normalize = scoring._deltamax_from_counts

    def record(length, positive, negative, window, overall, *, ordered_sum):
        calls.append((length, tuple(zip(positive, negative)), window, ordered_sum))
        return normalize(length, positive, negative, window, overall, ordered_sum=ordered_sum)

    monkeypatch.setattr(scoring, '_deltamax_from_counts', record)
    np.testing.assert_array_equal(scoring.kappa(charges, is_ternarized=True), expected)
    np.testing.assert_array_equal(scoring.kappa(charges[::-1], is_ternarized=True), expected[::-1])
    assert calls == [(8, ((2, 1), (1, 2)), window, True) for window in (5, 6)]

    scoring.kappa(np.pad(charges[:1], ((0, 0), (0, 1))), is_ternarized=True)
    assert calls[-2:] == [(9, ((2, 1),), window, True) for window in (5, 6)]


def test_cache_distinguishes_summation_order_by_valid_batch_size():
    charges = np.array([[1, -1, 0, 0, 1, 0, -1, 0] * 20], dtype=np.int8)
    large = np.repeat(charges, 51, axis=0)
    # More than 50 input rows, but just one row with both charge signs.
    mostly_neutral = np.zeros_like(large)
    mostly_neutral[10] = charges[0]

    np.testing.assert_array_equal(scoring.kappa(large, is_ternarized=True), uncached_kappa(large))
    np.testing.assert_array_equal(scoring.kappa(mostly_neutral, is_ternarized=True), uncached_kappa(mostly_neutral))
    assert set(scoring._normalization_cache) == {(160, 40, 40, False), (160, 40, 40, True)}

    target = uncached_kappa(charges)[0]
    letters = {-1: 'E', 0: 'G', 1: 'K'}
    sequence = ''.join(letters[charge] for charge in charges[0])
    options = dict(num_iterations=0, kappa_tolerance=0, num_copies=1, avoid_shuffle=True,
                   inputting_matrix=False, convert_input_seq_to_matrix=True)
    assert optimize_kappa([sequence], target, **options) == [sequence]
    assert optimize_kappa([sequence], np.nextafter(target, 0), **options) is None


def test_cache_bound_can_evict_compositions_without_losing_batch_rows(monkeypatch):
    monkeypatch.setattr(scoring, '_NORMALIZATION_CACHE_SIZE', 2)
    charges = np.array([
        [1, -1, 0, 0, 0, 0, 0, 0],
        [1, -1, 1, 0, 0, 0, 0, 0],
        [1, -1, -1, 0, 0, 0, 0, 0],
    ], dtype=np.int8)
    expected = uncached_kappa(charges)
    np.testing.assert_array_equal(scoring.kappa(charges, is_ternarized=True), expected)
    assert list(scoring._normalization_cache) == [(8, 2, 1, True), (8, 1, 2, True)]

    np.testing.assert_array_equal(scoring.kappa(charges[1:2], is_ternarized=True), expected[1:2])
    np.testing.assert_array_equal(scoring.kappa(charges[:1], is_ternarized=True), expected[:1])
    assert list(scoring._normalization_cache) == [(8, 2, 1, True), (8, 1, 1, True)]
