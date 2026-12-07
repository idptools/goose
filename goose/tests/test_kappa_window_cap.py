"""Coverage for the kappa that sequence and variant generation use: it is the kappa that Sparrow gives.

Sparrow sets the kappa of each window size (5 and 6) to 1 if it is above 1 before it takes the average.
The kappa optimizer, the kappa minimization and the check for kappa values that cannot be reached calculate
kappa in the same way (flatten_each_window=True). This only makes a difference for sequences with many more
charges of one sign than of the other and a kappa close to 1."""

import random
from itertools import combinations

import numpy as np
import pytest
from sparrow.protein import Protein

from goose import create
from goose.backend import parameters
from goose.backend_property_calculation.calculate_kappa import (
    _small_composition_kappas, kappa as calculate_kappa, kappa_target_is_unreachable,
)
from goose.backend_property_calculation.calculate_properties_batch import sequences_to_matrices
from goose.backend_property_optimization import minimize_kappa as minimize_kappa_module
from goose.backend_property_optimization import optimize_kappa as optimize_kappa_module
from goose.backend_property_optimization.optimize_kappa import optimize_kappa


AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'
KAPPA_TOLERANCE = parameters.MAXIMUM_KAPPA_ERROR
# how far GOOSE's kappa can be from the kappa that Sparrow gives (Sparrow calculates with 32 bit numbers)
KAPPA_DIFFERENCE = 1e-5

# a sequence in which every residue is charged, with 92 positive and 8 negative residues
NEARLY_ALL_POSITIVE = ('RRKKRKKDRKRKKRDDRRREKRKKKRERKREKRRRRRKRRRRKRRRRRRRRKKRKRKRRKKRKRKKRRRRRKKKRKRKRKRRRRKKDRKKKDRK'
                       'KRRKRR')


def uneven_charge_sequences(length, positive, negative, number=10, seed=0):
    """Sequences with positive (K), negative (E) and neutral (G) residues in a random order."""
    rng = random.Random(seed)
    sequences = []
    for _ in range(number):
        residues = ['K'] * positive + ['E'] * negative + ['G'] * (length - positive - negative)
        rng.shuffle(residues)
        sequences.append(''.join(residues))
    return sequences


def seed_everything(seed):
    random.seed(seed)
    np.random.seed(seed)


def within_tolerance_of_sparrow(sequence, target):
    return abs(Protein(sequence).kappa - target) <= KAPPA_TOLERANCE + KAPPA_DIFFERENCE


def optimize_to_kappa_of_1(sequences):
    return optimize_kappa(sequences_to_matrices(sequences), 1.0, return_when_num_hit=2,
                          only_return_within_tolerance=True, kappa_tolerance=KAPPA_TOLERANCE, num_iterations=300)


# ----------------------------------------------------------------------------------------
# kappa optimizer
# ----------------------------------------------------------------------------------------

@pytest.mark.parametrize('length, positive, negative', [(50, 46, 2), (100, 92, 8), (100, 91, 4), (200, 184, 16)])
def test_optimized_sequences_are_within_tolerance_of_the_kappa_from_sparrow(length, positive, negative):
    """The kappa of one window size can be above 1 for these compositions. Without the cap, the optimizer
    returned sequences with a kappa as low as 0.94 for a target of 1 and a tolerance of 0.03."""
    for seed in range(8):
        seed_everything(seed)
        optimized = optimize_to_kappa_of_1(uneven_charge_sequences(length, positive, negative, seed=seed))
        assert optimized
        for sequence in optimized:
            assert within_tolerance_of_sparrow(sequence, 1.0)


def test_kappa_of_1_is_reached_when_nearly_all_residues_have_the_same_charge():
    """Without the cap, the kappa of every one of these sequences is above 1.03, so none of them counted as a
    kappa of 1 and the optimizer could not bring them into the tolerance."""
    for seed in range(4):
        sequences = uneven_charge_sequences(100, 96, 4, seed=seed)
        assert np.all(calculate_kappa(sequences_to_matrices(sequences)) > 1.0 + KAPPA_TOLERANCE)
        seed_everything(seed)
        optimized = optimize_to_kappa_of_1(sequences)
        assert optimized
        for sequence in optimized:
            assert within_tolerance_of_sparrow(sequence, 1.0)


def test_sequences_that_have_the_target_kappa_are_returned_as_they_are():
    sequences = uneven_charge_sequences(200, 196, 4)
    # Sparrow gives a kappa of 1 for all of these sequences
    assert all(abs(Protein(sequence).kappa - 1.0) <= KAPPA_DIFFERENCE for sequence in sequences)
    optimized = optimize_kappa(sequences_to_matrices(sequences), 1.0, num_iterations=0, only_return_within_tolerance=True)
    assert optimized is not None
    assert sorted(optimized) == sorted(sequences)


def test_ordinary_sequences_are_optimized_in_the_same_way_as_without_the_cap(monkeypatch):
    """The cap only changes kappa values above 1, so sequences with an ordinary charge composition have to be
    optimized exactly as they would be without it."""

    def kappa_without_cap(seq_matrix, flatten=False, is_ternarized=False, flatten_each_window=False):
        return calculate_kappa(seq_matrix, flatten=flatten, is_ternarized=is_ternarized)

    rng = random.Random(2)
    sequences = [''.join(rng.choices(AMINO_ACIDS, k=80)) for _ in range(8)]
    for target in (0.1, 0.3, 0.6):
        seed_everything(3)
        with_cap = optimize_kappa(sequences_to_matrices(sequences), target, num_iterations=300)
        with monkeypatch.context() as patch:
            patch.setattr(optimize_kappa_module, 'kappa', kappa_without_cap)
            patch.setattr(minimize_kappa_module, 'kappa', kappa_without_cap)
            seed_everything(3)
            without_cap = optimize_kappa(sequences_to_matrices(sequences), target, num_iterations=300)
        assert with_cap
        assert with_cap == without_cap


# ----------------------------------------------------------------------------------------
# check for kappa values that cannot be reached
# ----------------------------------------------------------------------------------------

def test_reachability_check_agrees_with_the_kappa_from_sparrow():
    """Every arrangement of 6 positive and 1 negative residue in 12 residues is scored with Sparrow. A target
    is unreachable if none of them is within the tolerance of it."""
    length, positive, negative = 12, 6, 1
    sparrow_values = []
    for positive_positions in combinations(range(length), positive):
        for negative_position in set(range(length)).difference(positive_positions):
            residues = ['G'] * length
            for position in positive_positions:
                residues[position] = 'K'
            residues[negative_position] = 'E'
            sparrow_values.append(Protein(''.join(residues)).kappa)
    sparrow_values = np.array(sparrow_values)

    # without the cap, the highest score was 1.017 and a kappa of 0.96 counted as unreachable
    assert _small_composition_kappas(length, positive, negative).max() <= 1.0
    assert not kappa_target_is_unreachable(length, positive, negative, 0.96, KAPPA_TOLERANCE)

    checked = 0
    for target in np.arange(0.0, 1.0001, 0.02):
        distance = np.abs(sparrow_values - target).min()
        if abs(distance - KAPPA_TOLERANCE) < 1e-4:
            # too close to the edge of the tolerance to decide with the rounding of Sparrow
            continue
        assert kappa_target_is_unreachable(length, positive, negative, target, KAPPA_TOLERANCE) == (distance > KAPPA_TOLERANCE)
        checked += 1
    assert checked > 40


# ----------------------------------------------------------------------------------------
# sequences and variants
# ----------------------------------------------------------------------------------------

def test_nearly_all_charged_sequence_with_a_kappa_of_1_is_generated():
    """Sparrow gives a kappa of 1 for the arrangements of 196 positive and 4 negative residues. Without the
    cap, GOOSE's kappa for them was far above 1 and create.sequence kept trying to lower it."""
    for seed in range(3):
        seed_everything(seed)
        sequence = create.sequence(200, FCR=1.0, NCPR=0.96, kappa=1.0, attempts=3, max_kappa_iterations=50)
        assert sum(sequence.count(residue) for residue in 'KR') == 196
        assert sum(sequence.count(residue) for residue in 'DE') == 4
        assert within_tolerance_of_sparrow(sequence, 1.0)


def test_variant_with_a_kappa_target_of_1_is_within_tolerance_of_the_kappa_from_sparrow():
    for seed in range(8):
        seed_everything(seed)
        variant = create.variant(NEARLY_ALL_POSITIVE, 'change_any_properties', target_kappa=1.0)
        assert sorted(variant) == sorted(NEARLY_ALL_POSITIVE)
        assert within_tolerance_of_sparrow(variant, 1.0)
