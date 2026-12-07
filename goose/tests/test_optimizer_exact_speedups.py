"""Check that the faster property calculations for one sequence give exactly the values that Sparrow and NumPy give.
(The values for many sequences at once are in test_optimizer_swaps_and_batches.py.)"""

from itertools import product
import random

import numpy as np
import pytest
import sparrow

from goose.backend.optimizer_properties import (
    FCR, NCPR, Hydrophobicity, Kappa, MatchingResidues, _cached_sequence_kappa,
)


AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'


def random_sequences(seed, lengths, per_length=10):
    """Sequences with every residue, and sequences with many or few charged residues."""
    rng = random.Random(seed)
    sequences = []
    for length in lengths:
        for _ in range(per_length):
            sequences.append(''.join(rng.choices(AMINO_ACIDS, k=length)))
            charged = rng.choice(['KR', 'DE', 'KRDE', 'KE'])
            fraction_charged = rng.random()
            sequences.append(''.join(rng.choice(charged) if rng.random() < fraction_charged else rng.choice('AGSTQNP')
                                     for _ in range(length)))
    return sequences


def assert_same_kappa(sequence):
    expected = sparrow.Protein(sequence).kappa
    actual = Kappa(target_value=0).calculate_raw_value(sparrow.Protein(sequence))
    # exactly the same value, and -1 stays an int or a float as Sparrow returns it
    assert actual == expected
    assert type(actual) is type(expected)


def test_kappa_matches_sparrow_for_random_sequences():
    for sequence in random_sequences(seed=7, lengths=list(range(1, 31)) + [50, 100, 250]):
        assert_same_kappa(sequence)
        # the second value comes from the cache
        assert_same_kappa(sequence)


@pytest.mark.parametrize('sequence', [
    'K' * 30, 'E' * 30, 'A' * 30, 'K' * 15 + 'E' * 15, 'KE' * 15, 'RD' * 15, 'KEKEK', 'KEKEKE',
    'kekekeAAAkkkeee', 'KXEXBZKEKEUO', 'GSGSGSKGSGSGSE',
])
def test_kappa_matches_sparrow_for_special_sequences(sequence):
    assert_same_kappa(sequence)


def test_kappa_matches_sparrow_for_every_charge_pattern():
    # every order of positive, negative and neutral residues, with each of the residues of a kind
    rng = random.Random(3)
    kinds = {'+': 'KR', '-': 'DE', '0': 'ACFGHILMNPQSTVWY'}
    for pattern in product('+-0', repeat=7):
        assert_same_kappa(''.join(rng.choice(kinds[kind]) for kind in pattern))


def test_kappa_of_a_sequence_is_reused_for_the_same_charge_pattern():
    _cached_sequence_kappa.cache_clear()
    try:
        prop = Kappa(target_value=0)
        first = prop.calculate_raw_value(sparrow.Protein('KKAAEEGSGSKE'))
        info = _cached_sequence_kappa.cache_info()
        # the same positive, negative and neutral positions with different residues
        second = prop.calculate_raw_value(sparrow.Protein('RKGSDDQNTPRD'))
        assert second == first
        assert _cached_sequence_kappa.cache_info().hits == info.hits + 1
        assert _cached_sequence_kappa.cache_info().misses == info.misses
        # a different pattern is calculated
        prop.calculate_raw_value(sparrow.Protein('RKGSDDQNTPRG'))
        assert _cached_sequence_kappa.cache_info().misses == info.misses + 1
    finally:
        _cached_sequence_kappa.cache_clear()


def test_kappa_target_from_a_sequence_and_errors_match_sparrow():
    target = 'MSEDKQRTYHLNVAIGPKWFSDEEKRKSGS'
    prop = Kappa(target_sequence=target)
    assert prop.target_value == sparrow.Protein(target).kappa
    for sequence in random_sequences(seed=5, lengths=[30, 60], per_length=5):
        kappa = sparrow.Protein(sequence).kappa
        assert prop.calculate(sparrow.Protein(sequence)) == (kappa, abs(kappa - prop.target_value))


@pytest.mark.parametrize('window', [6, 9, 15])
def test_kappa_profile_matches_sparrow_for_each_window(window):
    prop = Kappa(target_value=0, window_size=window, end_mode='clip')
    for sequence in random_sequences(seed=window, lengths=[40], per_length=5):
        expected = [sparrow.Protein(sequence[i:i + window]).kappa for i in range(len(sequence) - window + 1)]
        np.testing.assert_array_equal(prop.calculate_linear_profile(sequence), np.array(expected))


@pytest.mark.parametrize('property_class', [FCR, NCPR, Hydrophobicity, Kappa])
@pytest.mark.parametrize('window', [1, 2, 5, 6, 9, 20, 59, 60])
@pytest.mark.parametrize('end_mode', ['extend', 'zeros'])
def test_profile_ends_are_the_same_as_np_pad(property_class, window, end_mode):
    prop = property_class(target_value=0, window_size=window, end_mode=end_mode)
    for sequence in random_sequences(seed=window, lengths=[60, 61], per_length=3):
        values = prop._calculate_linear_profile_fast(sequence)
        left = window // 2
        expected = np.pad(values, (left, window - 1 - left), mode='edge' if end_mode == 'extend' else 'constant')
        actual = prop.calculate_linear_profile(sequence)
        assert actual.dtype == expected.dtype
        np.testing.assert_array_equal(actual, expected)
        assert len(actual) == len(sequence)


def test_matching_residues_counts_the_positions_that_match():
    rng = random.Random(2)
    for _ in range(200):
        length = rng.randint(1, 60)
        sequence = ''.join(rng.choices('GSKE', k=length))
        # the target can be longer than the sequence
        target = ''.join(rng.choices('GSKE', k=length + rng.randint(0, 3)))
        expected = sum(1 for i in range(length) if sequence[i] == target[i])
        matching = MatchingResidues(target_sequence=target, target_value=0).calculate_raw_value(sparrow.Protein(sequence))
        assert matching == expected
        assert type(matching) is int
