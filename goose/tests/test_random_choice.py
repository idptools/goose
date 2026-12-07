"""Coverage for goose.backend.random_choice and for predictions without gradient tracking.

The functions in random_choice stand in for np.random.choice. They have to return the same values with
the same types and leave the random number generator in the same state, so that sequences that are
generated with a seed do not change."""

import numpy as np
import pytest
import torch
from sparrow.protein import Protein

from goose.backend import predict_features, random_choice
from goose.backend_property_optimization import optimize_dimensions


def numpy_state():
    state = np.random.get_state()
    return state[1].tobytes(), state[2], state[3], state[4]


def same_choice(reference, replacement, seed):
    """Run both with the same seed. True if the results, their types and the random state are the same."""
    np.random.seed(seed)
    expected = reference()
    expected_state = numpy_state()
    np.random.seed(seed)
    result = replacement()
    return (type(expected) is type(result) and np.shape(expected) == np.shape(result)
            and getattr(expected, 'dtype', None) == getattr(result, 'dtype', None)
            and np.array_equal(expected, result) and expected_state == numpy_state())


@pytest.mark.parametrize('dtype', [np.int64, np.int32, np.int8, np.float64])
def test_choices_are_the_choices_of_numpy(dtype):
    for seed in range(300):
        rng = np.random.RandomState(seed)
        size = int(rng.randint(1, 80))
        values = rng.randint(0, 1000, size=size).astype(dtype)
        number = int(rng.randint(0, size + 1))
        assert same_choice(lambda: np.random.choice(values), lambda: random_choice.choose_one(values), seed)
        assert same_choice(lambda: np.random.choice(size), lambda: random_choice.choose_one_position(size), seed)
        assert same_choice(lambda: np.random.choice(values, size=number, replace=False),
                           lambda: random_choice.choose_without_replacement(values, number), seed)
        assert same_choice(lambda: np.random.choice(size, number, replace=False),
                           lambda: random_choice.choose_positions_without_replacement(size, number), seed)
        assert same_choice(lambda: np.random.choice(values, size=number),
                           lambda: random_choice.choose_with_replacement(values, number), seed)


def test_choices_with_probabilities_are_the_choices_of_numpy():
    for seed in range(600):
        rng = np.random.RandomState(seed)
        size = int(rng.randint(1, 40))
        values = rng.randint(0, 20, size=size)
        # some probabilities are 0, as for amino acids that are excluded
        probabilities = rng.random(size) * (rng.random(size) > 0.25)
        if probabilities.sum() == 0:
            probabilities[0] = 1.0
        assert random_choice.probabilities_can_be_used(probabilities)
        probabilities = probabilities / probabilities.sum()
        number = int(rng.randint(0, 120))
        assert same_choice(lambda: np.random.choice(values, size=number, p=probabilities),
                           lambda: random_choice.choose_with_probabilities(values, number, probabilities), seed)


def test_single_choices_with_probabilities_are_the_choices_of_numpy():
    """The fraction based sequence generator chooses one amino acid at a time with the same probabilities."""
    for seed in range(300):
        rng = np.random.RandomState(seed)
        size = int(rng.randint(1, 21))
        probabilities = rng.random(size) * (rng.random(size) > 0.25)
        if probabilities.sum() == 0:
            probabilities[0] = 1.0
        # a list of Python floats, as the generator passes it
        probabilities = [float(p) / float(probabilities.sum()) for p in probabilities]
        cumulative = random_choice.cumulative_probabilities(size, probabilities)
        assert cumulative is not None

        def several(choose):
            return [choose() for _ in range(25)]

        np.random.seed(seed)
        expected = several(lambda: np.random.choice(size, p=probabilities))
        expected_state = numpy_state()
        np.random.seed(seed)
        result = several(lambda: random_choice.choose_one_position_with_cumulative(cumulative))
        assert result == expected and numpy_state() == expected_state
        assert all(type(a) is type(b) for a, b in zip(result, expected))


def test_cumulative_probabilities_are_not_made_for_arguments_that_numpy_could_reject(monkeypatch):
    assert random_choice.cumulative_probabilities(2, [0.5, 0.5]) is not None
    assert random_choice.cumulative_probabilities(3, [0.5, 0.5]) is None             # sizes differ
    assert random_choice.cumulative_probabilities(2, [0.5, 0.6]) is None             # do not add up to 1
    assert random_choice.cumulative_probabilities(2, [1.5, -0.5]) is None            # negative
    assert random_choice.cumulative_probabilities(2, [float('nan'), 1.0]) is None
    assert random_choice.cumulative_probabilities(0, []) is None
    assert random_choice.cumulative_probabilities(2, ['a', 'b']) is None
    monkeypatch.setattr(np.random, 'choice', lambda *args, **kwargs: 0)
    assert random_choice.cumulative_probabilities(2, [0.5, 0.5]) is None             # np.random.choice was replaced


def test_probabilities_that_numpy_rejects_cannot_be_used():
    assert random_choice.probabilities_can_be_used(np.array([[0.0, 0.5], [2.0, 0.1]]))
    assert not random_choice.probabilities_can_be_used(np.array([0.5, -0.1]))
    assert not random_choice.probabilities_can_be_used(np.array([0.5, np.nan]))
    assert not random_choice.probabilities_can_be_used(np.array([0.5, np.inf]))
    assert not random_choice.probabilities_can_be_used(np.array([1, 2]))
    assert not random_choice.probabilities_can_be_used([0.5, 0.5])


def test_errors_are_the_errors_of_numpy():
    values = np.array([3, 5, 8])
    for replacement, reference in (
            (lambda: random_choice.choose_one(np.array([])), lambda: np.random.choice(np.array([]))),
            (lambda: random_choice.choose_one_position(0), lambda: np.random.choice(0)),
            (lambda: random_choice.choose_without_replacement(values, 4), lambda: np.random.choice(values, size=4, replace=False)),
            (lambda: random_choice.choose_positions_without_replacement(3, 4), lambda: np.random.choice(3, 4, replace=False)),
            (lambda: random_choice.choose_with_replacement(np.array([]), 2), lambda: np.random.choice(np.array([]), size=2)),
            (lambda: random_choice.choose_with_probabilities(values, 2, np.array([0.5, 0.5])),
             lambda: np.random.choice(values, size=2, p=np.array([0.5, 0.5])))):
        with pytest.raises(ValueError) as expected:
            reference()
        with pytest.raises(ValueError) as raised:
            replacement()
        assert str(raised.value) == str(expected.value)


def test_lists_are_chosen_from_like_numpy_does():
    """Values that are not a numpy array are passed on to np.random.choice."""
    values = [4, 8, 15, 16, 23, 42]
    assert same_choice(lambda: np.random.choice(values), lambda: random_choice.choose_one(values), 3)
    assert same_choice(lambda: np.random.choice(values, size=3, replace=False),
                       lambda: random_choice.choose_without_replacement(values, 3), 3)
    assert same_choice(lambda: np.random.choice(values, size=4),
                       lambda: random_choice.choose_with_replacement(values, 4), 3)


def test_a_replaced_numpy_choice_is_used(monkeypatch):
    """A test (or a user) that replaces np.random.choice still controls what is chosen."""
    calls = []

    def always_last(values, size=None, replace=True, p=None):
        calls.append((size, replace))
        values = np.arange(values) if isinstance(values, (int, np.integer)) else np.asarray(values)
        return values[-1] if size is None else np.repeat(values[-1], size)

    monkeypatch.setattr(np.random, 'choice', always_last)
    values = np.array([4, 8, 15])
    assert random_choice.choose_one(values) == 15
    assert random_choice.choose_one_position(7) == 6
    assert random_choice.choose_without_replacement(values, 2).tolist() == [15, 15]
    assert random_choice.choose_positions_without_replacement(5, 2).tolist() == [4, 4]
    assert random_choice.choose_with_replacement(values, 3).tolist() == [15, 15, 15]
    assert random_choice.choose_with_probabilities(values, 2, np.array([0.2, 0.3, 0.5])).tolist() == [15, 15]
    assert len(calls) == 6


# ----------------------------------------------------------------------------------------
# predictions without gradient tracking
# ----------------------------------------------------------------------------------------

SEQUENCE = 'MSEDKQRTYHLNVAIGPKWFSDEEKRKSGSNQTPQGSDEERKKSGSTPQN'


def test_dimensions_are_the_same_without_gradient_tracking():
    assert optimize_dimensions.predict_rg(SEQUENCE) == Protein(SEQUENCE).predictor.radius_of_gyration(use_scaled=True)
    assert optimize_dimensions.predict_re(SEQUENCE) == Protein(SEQUENCE).predictor.end_to_end_distance(use_scaled=True)


def test_feature_predictions_are_the_same_without_gradient_tracking():
    assert np.array_equal(predict_features.predict_NLS(SEQUENCE, return_raw=True),
                          Protein(SEQUENCE).predictor.nuclear_import_signal())
    assert np.array_equal(predict_features.predict_TAD(SEQUENCE, return_raw=True),
                          Protein(SEQUENCE).predictor.transactivation_domains())


def test_gradient_tracking_is_only_switched_off_during_a_prediction():
    assert torch.is_grad_enabled()
    optimize_dimensions.predict_rg(SEQUENCE)
    predict_features.predict_polymer_props(SEQUENCE)
    assert torch.is_grad_enabled()
