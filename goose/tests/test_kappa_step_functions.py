"""Coverage for the functions that move charged residues to change kappa, and for how optimize_kappa uses them."""

import numpy as np
import pytest

from goose.backend_property_calculation.calculate_kappa import kappa
from goose.backend_property_calculation.calculate_properties_batch import sequences_to_matrices
from goose.backend_property_optimization import modify_kappa
from goose.backend_property_optimization import optimize_kappa as kappa_optimizer


def same_generator_state(state, other_state):
    return state[0] == other_state[0] and np.array_equal(state[1], other_state[1]) and state[2:] == other_state[2:]


def random_ternary_sequences(num_sequences, seed):
    # sequences of different lengths and with different amounts of each charge
    rng = np.random.RandomState(seed)
    sequences = []
    for _ in range(num_sequences):
        length = int(rng.choice([6, 9, 10, 21, 50, 100]))
        fraction_charged = rng.choice([0.1, 0.3, 0.6, 1.0])
        fraction_positive = rng.choice([0.2, 0.5, 0.8])
        probabilities = [fraction_charged * (1 - fraction_positive), 1 - fraction_charged, fraction_charged * fraction_positive]
        sequences.append(rng.choice([-1, 0, 1], size=length, p=probabilities).astype(np.int8))
    return sequences


@pytest.mark.parametrize('num_values', [1, 2, 3, 7, 50, 1000])
def test_choose_random_value_matches_numpy_choice(num_values):
    values = np.arange(num_values) * 3 + 1
    for seed in range(50):
        np.random.seed(seed)
        expected = np.random.choice(values)
        expected_state = np.random.get_state()
        np.random.seed(seed)
        chosen = modify_kappa.choose_random_value(values)
        assert chosen == expected and type(chosen) == type(expected)
        assert same_generator_state(np.random.get_state(), expected_state)


def test_choose_random_value_uses_a_replaced_numpy_choice(monkeypatch):
    # tests replace np.random.choice to control which value is chosen, so that still has to work.
    monkeypatch.setattr(np.random, 'choice', lambda values: values[-1])
    assert modify_kappa.choose_random_value(np.array([4, 8, 15])) == 15


@pytest.mark.parametrize('use_fixed_indices', [False, True])
def test_single_sequence_increase_kappa_matches_the_function_for_many_sequences(use_fixed_indices):
    # A sequence without charged residues is never changed and does not use any random numbers.
    # Adding one makes increase_kappa_aggressive use the code for many sequences, which
    # has to make the same change to the first sequence as the code for a single sequence.
    num_changed = 0
    for seed, sequence in enumerate(random_ternary_sequences(300, seed=11)):
        fixed_indices = None
        if use_fixed_indices:
            fixed_indices = sorted(np.random.RandomState(seed).choice(len(sequence), size=len(sequence) // 3, replace=False).tolist())
        not_charged = np.zeros(len(sequence), dtype=np.int8)

        np.random.seed(seed)
        expected = modify_kappa.increase_kappa_aggressive([sequence, not_charged], fixed_indices=fixed_indices)
        expected_state = np.random.get_state()
        np.random.seed(seed)
        result = modify_kappa.increase_kappa_aggressive([sequence], fixed_indices=fixed_indices)
        state = np.random.get_state()

        assert len(expected) == 2 and len(result) == 1
        np.testing.assert_array_equal(result[0], expected[0])
        np.testing.assert_array_equal(expected[1], not_charged)
        assert result[0].dtype == expected[0].dtype
        assert same_generator_state(state, expected_state)
        num_changed += not np.array_equal(result[0], sequence)
    # make sure the comparison is not only of sequences that were left alone
    assert num_changed > 100


def test_single_sequence_increase_kappa_keeps_fixed_positions_and_composition():
    fixed_indices = [0, 5, 10, 15, 20, 39]
    num_increased = 0
    for seed in range(100):
        np.random.seed(seed)
        start = np.random.choice([-1, 0, 1], size=40, p=[0.25, 0.5, 0.25]).astype(np.int8)
        original = start.copy()
        result = modify_kappa.increase_kappa_aggressive_single_sequence(start, fixed_indices=fixed_indices)
        # the sequence that was passed in is not changed
        np.testing.assert_array_equal(start, original)
        np.testing.assert_array_equal(result[fixed_indices], original[fixed_indices])
        assert sorted(result) == sorted(original)
        num_increased += kappa(np.array([result]), is_ternarized=True)[0] > kappa(np.array([original]), is_ternarized=True)[0]
    # one step does not always increase kappa, but it should most of the time
    assert num_increased > 50


@pytest.mark.parametrize('sequence', [
    [0, 0, 0, 0, 0, 0],       # no charged residues
    [1, 0, 1, 0, 0, 1],       # no negative residues
    [-1, 0, -1, 0, 0, -1],    # no positive residues
])
def test_single_sequence_increase_kappa_needs_both_charges(sequence):
    np.random.seed(0)
    state = np.random.get_state()
    result = modify_kappa.increase_kappa_aggressive(np.array([sequence], dtype=np.int8))
    assert len(result) == 1
    np.testing.assert_array_equal(result[0], sequence)
    # nothing can be moved, so no random numbers are used
    assert same_generator_state(np.random.get_state(), state)


def test_kappa_optimizer_only_converts_the_sequences_it_returns(monkeypatch):
    converted = []
    convert = kappa_optimizer.optimized_convert_ternarized_to_amino

    def record_convert(ternarized_sequences, original_sequence, fixed_indices=None):
        converted.append(len(ternarized_sequences))
        return convert(ternarized_sequences, original_sequence, fixed_indices=fixed_indices)

    monkeypatch.setattr(kappa_optimizer, 'optimized_convert_ternarized_to_amino', record_convert)
    sequence = 'KEGS' * 4 + 'G' * 12 + 'KKKK' + 'S' * 8 + 'EEEE' + 'GS' * 8
    np.random.seed(3)
    result = kappa_optimizer.optimize_kappa([sequence], 0.3, num_iterations=200, convert_input_seq_to_matrix=True,
                                            inputting_matrix=False, return_when_num_hit=1, num_copies=10)
    # ten copies are optimized, but only the ones within tolerance are converted and returned.
    assert converted == [len(result)] and 1 <= len(result) <= 10
    errors = [abs(kappa(sequences_to_matrices([seq]))[0] - 0.3) for seq in result]
    assert errors == sorted(errors) and errors[-1] <= 0.03
    assert all(sorted(seq) == sorted(sequence) for seq in result)

    # if sequences that are not within tolerance are also returned, all of them are converted.
    converted.clear()
    np.random.seed(3)
    result = kappa_optimizer.optimize_kappa([sequence], 0.3, num_iterations=1, convert_input_seq_to_matrix=True,
                                            inputting_matrix=False, only_return_within_tolerance=False, num_copies=10)
    assert converted == [10] and len(result) == 10
