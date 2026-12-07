"""Coverage for the candidates that swap two positions, the default number of starting candidates and the
batch calculation of Kappa, RadiusOfGyration, EndToEndDistance and MatchSequenceDisorder."""

import random

import numpy as np
import pytest
import sparrow

from goose.backend.optimizer_properties import (
    FCR, CustomProperty, EndToEndDistance, FractionDisorder, Hydrophobicity, Kappa, MatchSequenceDisorder,
    RadiusOfGyration,
)
from goose.backend_property_calculation.calculate_kappa import kappa as calculate_kappa
from goose.backend_property_calculation.calculate_properties_batch import sequences_to_matrices
from goose.optimize import SequenceOptimizer


SEQUENCE = 'MSEDKQRTYHLNVAIGPKWFSDEEKRKSGSNQTPQGSDEERKKSGSTPQN'
AMINO_ACIDS = 'ACDEFGHIKLMNPQRSTVWY'

# how far a value from a batch can be from the value for one sequence at a time
KAPPA_DIFFERENCE = 1e-5
DIMENSIONS_DIFFERENCE = 1e-4
DISORDER_DIFFERENCE = 1e-3


def proteins(sequences):
    return [sparrow.Protein(sequence) for sequence in sequences]


def random_sequences(seed, number, length, residues=AMINO_ACIDS):
    rng = random.Random(seed)
    return [''.join(rng.choices(residues, k=length)) for _ in range(number)]


def uneven_charge_sequences():
    """Sequences with many positive and a few negative residues. Kappa of one of the two window sizes
    is above 1 for some of them, and Sparrow sets it to 1 before it takes the average."""
    rng = random.Random(5)
    sequences = []
    for _ in range(200):
        residues = ['K'] * 92 + ['E'] * rng.randint(1, 4)
        residues += ['G'] * (100 - len(residues))
        rng.shuffle(residues)
        sequences.append(''.join(residues))
    return sequences


def positions_that_differ(sequence, other):
    return [i for i, (residue, other_residue) in enumerate(zip(sequence, other)) if residue != other_residue]


class OrderOnly(CustomProperty):
    """The number of positions that differ from a target. A sequence that does not have the same residues as
    the target has a far higher value, so the value can only be lowered by changing the order of the residues."""

    def __init__(self, target, **kwargs):
        super().__init__(target_value=0, **kwargs)
        self.target = target

    def calculate_raw_value(self, protein):
        if sorted(protein.sequence) != sorted(self.target):
            return 1000.0
        return float(len(positions_that_differ(protein.sequence, self.target)))


class RoundedDifferently(CustomProperty):
    """FCR for many sequences at once, with last digits that depend on the number of sequences (as the
    values of a property can when numbers are added up in another order)."""
    calculate_in_batch = True

    def calculate_raw_value(self, protein):
        return protein.FCR

    def calculate_raw_value_batch(self, proteins):
        return [protein.FCR * (1 + 1e-15 * len(proteins)) for protein in proteins]


class TenTimesKappa(Kappa):
    """A subclass that changes the value of one sequence, but not the batch calculation."""

    def calculate_raw_value(self, protein):
        return super().calculate_raw_value(protein) * 10


# ---------------------------------------------------------------------------------------------
# candidates that swap two positions
# ---------------------------------------------------------------------------------------------

def test_every_iteration_has_a_candidate_that_swaps_two_positions():
    optimizer = SequenceOptimizer(target_length=50, verbose=False, seed=1)
    assert optimizer.num_swap_candidates == 1
    # iteration 50 shuffles, which does not take the place of the swap
    for iteration in range(1, 61):
        candidates = optimizer._generate_candidates(SEQUENCE, iteration)
        assert len(candidates) == optimizer.num_candidates + 1
        swapped = candidates[-1]
        first, second = positions_that_differ(swapped, SEQUENCE)
        assert swapped[first] == SEQUENCE[second] and swapped[second] == SEQUENCE[first]


@pytest.mark.parametrize('num_swap_candidates', [0, 1, 3])
def test_num_swap_candidates_sets_how_many_candidates_swap_positions(num_swap_candidates):
    optimizer = SequenceOptimizer(target_length=50, verbose=False, seed=2, num_candidates=4, num_swap_candidates=num_swap_candidates)
    candidates = optimizer._generate_candidates(SEQUENCE, 3)
    # the swaps are made in addition to num_candidates
    assert len(candidates) == 4 + num_swap_candidates
    assert candidates[0] == SEQUENCE
    for swapped in candidates[4:]:
        assert sorted(swapped) == sorted(SEQUENCE)
        assert len(positions_that_differ(swapped, SEQUENCE)) == 2


def test_number_of_swap_candidates_can_not_be_below_0():
    with pytest.raises(ValueError, match='num_swap_candidates can not be below 0, got -1'):
        SequenceOptimizer(target_length=50, verbose=False, num_swap_candidates=-1)


def test_swap_candidates_are_not_added_when_the_composition_can_not_change():
    # every mutation is already a swap when aa_fraction_ranges sets the number of every residue
    optimizer = SequenceOptimizer(target_length=40, verbose=False, seed=1, aa_fraction_ranges={aa: 0.05 for aa in AMINO_ACIDS})
    sequence = AMINO_ACIDS * 2
    candidates = optimizer._generate_candidates(sequence, 3)
    assert len(candidates) == optimizer.num_candidates
    assert all(sorted(candidate) == sorted(sequence) for candidate in candidates)


def test_swap_candidates_do_not_move_fixed_positions():
    fixed = {0: 'M', 10: 'W', 25: 'C', 49: 'K'}
    optimizer = SequenceOptimizer(target_length=50, verbose=False, seed=1, fixed_positions=fixed, num_swap_candidates=4)
    sequence = optimizer._apply_fixed(SEQUENCE)
    for iteration in range(1, 40):
        swapped_candidates = optimizer._generate_candidates(sequence, iteration)[optimizer.num_candidates:]
        assert len(swapped_candidates) == 4
        for swapped in swapped_candidates:
            assert sorted(swapped) == sorted(sequence)
            assert all(swapped[position] == residue for position, residue in fixed.items())


def test_swap_candidates_are_made_with_aa_fraction_ranges():
    # a swap does not change the composition, so it can always be made
    optimizer = SequenceOptimizer(target_length=50, verbose=False, seed=1, num_swap_candidates=3,
                                  aa_fraction_ranges={'W': 0.02, 'C': 0.0, 'G': (0.04, 0.12)})
    sequence = optimizer._build_constrained_random_sequence(50)
    for iteration in range(1, 20):
        swapped_candidates = optimizer._generate_candidates(sequence, iteration)[optimizer.num_candidates:]
        assert len(swapped_candidates) == 3
        assert all(sorted(swapped) == sorted(sequence) for swapped in swapped_candidates)


@pytest.mark.parametrize('num_swap_candidates', [0, 1])
def test_swaps_improve_a_property_that_only_depends_on_the_order(num_swap_candidates):
    # every mutation changes the composition (there is one mutation in a multi-mutation and nothing is shuffled),
    # which makes the error far higher. Only a swap can lower the error.
    target = SEQUENCE[25:] + SEQUENCE[:25]
    optimizer = SequenceOptimizer(target_length=50, verbose=False, seed=1, max_iterations=200, enable_shuffling=False,
                                  min_mutations=1, max_mutations=1, num_swap_candidates=num_swap_candidates)
    optimizer.add_property(OrderOnly, target=target, tolerance=0.5)
    optimizer.set_initial_sequence(SEQUENCE)
    result = optimizer.run()
    start_error = len(positions_that_differ(SEQUENCE, target))
    if num_swap_candidates == 0:
        assert result == SEQUENCE
    else:
        assert sorted(result) == sorted(SEQUENCE)
        assert len(positions_that_differ(result, target)) < start_error - 5


# ---------------------------------------------------------------------------------------------
# starting candidates
# ---------------------------------------------------------------------------------------------

def test_100_starting_candidates_are_evaluated_by_default():
    optimizer = SequenceOptimizer(target_length=50, verbose=False, seed=1, max_iterations=0)
    assert optimizer.num_starting_candidates == 100
    optimizer.add_property(FCR, target_value=0.3, tolerance=0.01)
    optimizer.run()
    # no iterations, so the starting candidates are the only sequences that were evaluated
    assert optimizer._cache_misses == 100


# ---------------------------------------------------------------------------------------------
# kappa of many sequences
# ---------------------------------------------------------------------------------------------

def test_properties_that_are_calculated_in_batches():
    for property_class in (Kappa, RadiusOfGyration, EndToEndDistance, MatchSequenceDisorder, FractionDisorder):
        assert property_class.calculate_in_batch is True
    for property_class in (FCR, Hydrophobicity, CustomProperty):
        assert property_class.calculate_in_batch is False


@pytest.mark.parametrize('length', [6, 7, 10, 25, 50, 100, 250, 600])
@pytest.mark.parametrize('residues', [AMINO_ACIDS, 'KEGS', 'KDGSTQNP', 'KE'])
def test_batch_kappa_is_the_kappa_that_sparrow_gives(length, residues):
    sequences = random_sequences(seed=length, number=30, length=length, residues=residues)
    prop = Kappa(target_value=0.3)
    batch = prop.calculate_raw_value_batch(proteins(sequences))
    assert len(batch) == len(sequences)
    for sequence, value in zip(sequences, batch):
        assert type(value) is float
        assert value == pytest.approx(sparrow.Protein(sequence).kappa, abs=KAPPA_DIFFERENCE)


def test_batch_kappa_is_set_to_1_for_each_window_size_as_sparrow_does():
    sequences = uneven_charge_sequences()
    expected = np.array([sparrow.Protein(sequence).kappa for sequence in sequences])
    batch = np.array(Kappa(target_value=0.3).calculate_raw_value_batch(proteins(sequences)))
    assert np.max(np.abs(batch - expected)) < KAPPA_DIFFERENCE
    # these sequences need it: kappa is far from the value of Sparrow if the window sizes are not set to 1
    not_flattened = calculate_kappa(sequences_to_matrices(sequences))
    assert np.max(np.abs(not_flattened - expected)) > 0.01
    assert np.max(batch) <= 1.0


def test_flatten_each_window_only_changes_kappa_above_1():
    ordinary = sequences_to_matrices(random_sequences(seed=3, number=50, length=80))
    np.testing.assert_array_equal(calculate_kappa(ordinary, flatten_each_window=True), calculate_kappa(ordinary))
    # not set by default, and never higher when it is set
    uneven = sequences_to_matrices(uneven_charge_sequences())
    np.testing.assert_array_equal(calculate_kappa(uneven, flatten_each_window=False), calculate_kappa(uneven))
    assert np.all(calculate_kappa(uneven, flatten_each_window=True) <= calculate_kappa(uneven))
    assert np.any(calculate_kappa(uneven, flatten_each_window=True) < calculate_kappa(uneven))


def test_batch_kappa_is_minus_1_when_kappa_is_not_defined():
    prop = Kappa(target_value=0.3)
    # no charged residues, only positive, only negative
    assert prop.calculate_raw_value_batch(proteins(['GSGSGSGS', 'KKRKGSGS', 'EDEEGSGS'])) == [-1.0, -1.0, -1.0]
    # shorter than the largest window
    assert prop.calculate_raw_value_batch(proteins(['KEKEK', 'GSGSG'])) == [-1.0, -1.0]
    # a sequence with both is still calculated when the others are not defined
    values = prop.calculate_raw_value_batch(proteins(['GSGSGSGS', 'KEGSGSGS']))
    assert values[0] == -1.0
    assert values[1] == pytest.approx(sparrow.Protein('KEGSGSGS').kappa, abs=KAPPA_DIFFERENCE)


def test_batch_kappa_of_sequences_with_different_lengths_is_calculated_one_at_a_time():
    sequences = ['KEKEKEGSGS', 'KKEEGSGSGSGSKE', 'GSKEGSKEGSKEGSKEGS']
    prop = Kappa(target_value=0.3)
    assert prop.calculate_raw_value_batch(proteins(sequences)) == [prop.calculate_raw_value(protein) for protein in proteins(sequences)]


@pytest.mark.parametrize('length', [30, 100, 200, 201, 250])
def test_batch_kappa_of_a_sequence_does_not_depend_on_the_other_sequences(length):
    # exactly the same value (not only close), for batches below and above the size that GOOSE's kappa
    # calculation changes its order of addition at, and for lengths on both sides of its length limit
    sequences = random_sequences(seed=length, number=120, length=length)
    prop = Kappa(target_value=0.3)
    together = prop.calculate_raw_value_batch(proteins(sequences))
    for batch_size in (1, 2, 5, 49, 50, 51, 100):
        in_batches = [value for start in range(0, 120, batch_size)
                      for value in prop.calculate_raw_value_batch(proteins(sequences[start:start + batch_size]))]
        assert in_batches == together


def test_a_mutation_that_keeps_the_charges_does_not_change_batch_kappa_at_all():
    # the optimizer compares a sequence from the batch of starting candidates with mutants from smaller batches
    sequences = random_sequences(seed=12, number=100, length=100)
    neutral = {'A': 'G', 'G': 'S', 'S': 'T', 'T': 'Q', 'Q': 'N', 'N': 'P', 'P': 'A'}
    mutants = []
    for sequence in sequences[:50]:
        position = next(i for i, residue in enumerate(sequence) if residue in neutral)
        mutants.append(sequence[:position] + neutral[sequence[position]] + sequence[position + 1:])
    prop = Kappa(target_value=0.3)
    assert prop.calculate_raw_value_batch(proteins(mutants)) == prop.calculate_raw_value_batch(proteins(sequences))[:50]


@pytest.mark.parametrize('constraint_type', ['exact', 'minimum', 'maximum'])
def test_calculate_batch_gives_the_values_and_errors_of_calculate(constraint_type):
    sequences = random_sequences(seed=4, number=40, length=60)
    prop = Kappa(target_value=0.25, constraint_type=constraint_type)
    batch = prop.calculate_batch(proteins(sequences))
    for (value, error), protein in zip(batch, proteins(sequences)):
        single_value, single_error = prop.calculate(protein)
        assert type(value) is float and type(error) is float
        assert value == pytest.approx(single_value, abs=KAPPA_DIFFERENCE)
        assert error == pytest.approx(single_error, abs=KAPPA_DIFFERENCE)
    # the errors are not all 0
    assert any(error > 0 for _, error in batch)


def test_a_subclass_that_changes_the_value_of_one_sequence_is_not_calculated_in_a_batch():
    sequences = random_sequences(seed=6, number=10, length=60)
    prop = TenTimesKappa(target_value=3.0)
    assert prop.calculate_raw_value_batch(proteins(sequences)) == [10 * sparrow.Protein(sequence).kappa for sequence in sequences]
    # the optimizer gets the values of the subclass as well
    optimizer = SequenceOptimizer(target_length=60, verbose=False)
    optimizer.add_property(TenTimesKappa, target_value=3.0)
    results = optimizer._evaluate_sequence(sequences)
    assert [info['TenTimesKappa']['raw_value'] for _, info in results] == [10 * sparrow.Protein(sequence).kappa for sequence in sequences]


def test_a_linear_profile_of_a_batched_property_is_calculated_one_sequence_at_a_time():
    sequences = random_sequences(seed=9, number=8, length=50)
    optimizer = SequenceOptimizer(target_length=50, verbose=False)
    optimizer.add_property(Kappa, calculate_as_linear_profile=True, target_sequence=SEQUENCE, window_size=9)
    prop = optimizer.properties[0]
    expected = [prop.calculate(protein) for protein in proteins(sequences)]
    assert prop.calculate_batch(proteins(sequences)) == expected
    # the error of a profile is not the error of the mean value, which a batch of single values would give
    results = optimizer._evaluate_sequence(sequences)
    assert [(info['Kappa']['raw_value'], info['Kappa']['raw_error']) for _, info in results] == expected
    assert all(error > 0 for _, error in expected)


# ---------------------------------------------------------------------------------------------
# dimensions and disorder of many sequences
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize('property_class', [RadiusOfGyration, EndToEndDistance])
@pytest.mark.parametrize('length', [10, 34, 35, 100])
def test_batch_dimensions_are_the_dimensions_of_one_sequence_at_a_time(property_class, length):
    # sequences shorter than 35 residues are included, because Sparrow has a different rule for them
    sequences = random_sequences(seed=length, number=6, length=length)
    # the same sequence twice in a batch
    sequences.append(sequences[0])
    prop = property_class(target_value=30.0)
    batch = prop.calculate_raw_value_batch(proteins(sequences))
    assert len(batch) == len(sequences)
    assert batch[-1] == batch[0]
    for protein, value in zip(proteins(sequences), batch):
        assert type(value) is float
        assert value == pytest.approx(float(prop.calculate_raw_value(protein)), abs=DIMENSIONS_DIFFERENCE)


@pytest.mark.parametrize('property_class', [RadiusOfGyration, EndToEndDistance])
def test_a_subclass_of_a_dimension_property_is_not_calculated_in_a_batch(property_class):
    class PerResidue(property_class):
        def calculate_raw_value(self, protein):
            return float(super().calculate_raw_value(protein)) / len(protein.sequence)

    sequences = random_sequences(seed=2, number=3, length=40)
    prop = PerResidue(target_value=0.5)
    assert prop.calculate_raw_value_batch(proteins(sequences)) == [prop.calculate_raw_value(protein) for protein in proteins(sequences)]


@pytest.mark.parametrize('constraint_type', ['exact', 'minimum', 'maximum'])
def test_batch_disorder_matching_is_the_same_as_one_sequence_at_a_time(constraint_type):
    target = random_sequences(seed=1, number=1, length=60)[0]
    sequences = random_sequences(seed=2, number=12, length=60) + [target]
    prop = MatchSequenceDisorder(target_sequence=target, constraint_type=constraint_type)
    batch = prop.calculate_batch(proteins(sequences))
    for (value, error), protein in zip(batch, proteins(sequences)):
        single_value, single_error = prop.calculate(protein)
        assert type(value) is float and type(error) is float
        assert value == pytest.approx(float(single_value), abs=DISORDER_DIFFERENCE)
        assert error == pytest.approx(float(single_error), abs=DISORDER_DIFFERENCE)
    # the target matches itself, and the other sequences do not all match it (also for minimum and maximum)
    assert batch[-1][1] == pytest.approx(0.0, abs=DISORDER_DIFFERENCE)
    assert max(error for _, error in batch) > 0.01


def test_a_subclass_of_a_disorder_property_is_not_calculated_in_a_batch():
    class OrderedFraction(FractionDisorder):
        def calculate_raw_value(self, protein):
            return 1 - super().calculate_raw_value(protein)

    class HalfMatch(MatchSequenceDisorder):
        def calculate_raw_value(self, protein):
            return super().calculate_raw_value(protein) / 2

    sequences = random_sequences(seed=3, number=4, length=50, residues='GSKEQNPAVILFW')
    for prop in (OrderedFraction(target_value=0.2), HalfMatch(target_sequence=sequences[0])):
        batch = prop.calculate_raw_value_batch(proteins(sequences))
        assert [float(value) for value in batch] == [float(prop.calculate_raw_value(protein)) for protein in proteins(sequences)]


def test_fraction_disorder_is_still_the_same_in_a_batch():
    sequences = random_sequences(seed=7, number=10, length=60, residues='GSKEQNPAVILFW')
    prop = FractionDisorder(target_value=0.9, constraint_type='minimum')
    batch = prop.calculate_batch(proteins(sequences))
    for (value, error), protein in zip(batch, proteins(sequences)):
        single_value, single_error = prop.calculate(protein)
        assert type(error) is float
        assert value == pytest.approx(float(single_value), abs=2 / 60)
        assert error == pytest.approx(float(single_error), abs=2 / 60)


# ---------------------------------------------------------------------------------------------
# the optimizer with batched properties
# ---------------------------------------------------------------------------------------------

def test_the_optimizer_calculates_kappa_for_all_new_candidates_at_once(monkeypatch):
    batch_sizes = []
    calculate_raw_value_batch = Kappa.calculate_raw_value_batch

    def counted(self, proteins):
        batch_sizes.append(len(proteins))
        return calculate_raw_value_batch(self, proteins)

    monkeypatch.setattr(Kappa, 'calculate_raw_value_batch', counted)
    # both properties have a tolerance, so no mutants are evaluated to estimate the scale of a property.
    # The tolerance of kappa is too small to be met, so every iteration is run.
    optimizer = SequenceOptimizer(target_length=60, verbose=False, seed=1, max_iterations=10)
    optimizer.add_property(Kappa, target_value=0.3, tolerance=1e-9)
    optimizer.add_property(FCR, target_value=0.3, tolerance=0.001)
    optimizer.run()
    assert optimizer.iteration == 10
    # the starting candidates, then the new candidates of each iteration (the current sequence is kept)
    assert batch_sizes[0] == 100
    assert len(batch_sizes) > 1
    assert all(size <= optimizer.num_candidates - 1 + optimizer.num_swap_candidates for size in batch_sizes[1:])
    # every sequence that was evaluated was in one of the batches
    assert sum(batch_sizes) == optimizer._cache_misses


def test_scale_of_kappa_without_a_tolerance_is_the_same_with_and_without_batches(monkeypatch):
    # The scale is how much a mutation changes kappa. Mutations that keep the charges do not change it.
    # Their kappa used to differ from the kappa of the sequence in the last digits, because the sequence and
    # its mutants are in batches of different sizes, which made the scale about 0.0000000000000003.
    scales = []
    for calculate_in_batch in (True, False):
        monkeypatch.setattr(Kappa, 'calculate_in_batch', calculate_in_batch)
        optimizer = SequenceOptimizer(target_length=100, verbose=False, seed=0, max_iterations=0)
        optimizer.add_property(Kappa, target_value=0.3)
        optimizer.add_property(FCR, target_value=0.3, tolerance=0.005)
        optimizer.run()
        scales.append(optimizer.property_error_scales['Kappa'])
    assert scales[0] > 1e-4
    assert scales[0] == pytest.approx(scales[1], abs=KAPPA_DIFFERENCE)


def test_rounding_differences_are_not_read_as_changes_of_a_property():
    # most mutations do not change FCR, and the values of this property differ in the last digits between
    # the batch of starting candidates and the batch of mutants. The scale is the change of one residue.
    optimizer = SequenceOptimizer(target_length=50, verbose=False, seed=1, max_iterations=0)
    optimizer.add_property(RoundedDifferently, target_value=0.3)
    # scales are only calculated when there is more than one property
    optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05)
    optimizer.run()
    assert optimizer.property_error_scales['RoundedDifferently'] == pytest.approx(1 / 50, rel=1e-6)


def test_a_sequence_has_the_same_kappa_alone_and_in_a_list():
    sequences = random_sequences(seed=5, number=60, length=80)
    optimizer = SequenceOptimizer(target_length=80, verbose=False)
    optimizer.add_property(Kappa, target_value=0.3)
    in_a_list = [info['Kappa'] for _, info in optimizer._evaluate_sequence(sequences, use_cache=False)]
    for sequence, expected in zip(sequences, in_a_list):
        _, info = optimizer._evaluate_sequence(sequence, use_cache=False)
        assert info['Kappa']['raw_value'] == expected['raw_value']
        assert info['Kappa']['raw_error'] == expected['raw_error']


def test_emergency_sequences_are_evaluated_in_one_batch(monkeypatch):
    batch_sizes = []
    calculate_raw_value_batch = Kappa.calculate_raw_value_batch

    def counted(self, proteins):
        batch_sizes.append(len(proteins))
        return calculate_raw_value_batch(self, proteins)

    optimizer = SequenceOptimizer(target_length=60, verbose=False, seed=1, max_iterations=0)
    optimizer.add_property(Kappa, target_value=0.3, tolerance=0.01)
    optimizer.run()
    monkeypatch.setattr(Kappa, 'calculate_raw_value_batch', counted)
    optimizer._emergency_diversity_injection(float('inf'))
    assert batch_sizes == [10]


def test_values_of_the_optimized_sequence_are_close_to_the_values_for_one_sequence():
    optimizer = SequenceOptimizer(target_length=60, verbose=False, max_iterations=150, seed=3, num_starting_candidates=50)
    optimizer.add_property(Kappa, target_value=0.3, tolerance=0.02)
    optimizer.add_property(FCR, target_value=0.3, tolerance=0.01)
    sequence = optimizer.run()
    info = optimizer._get_best_sequence_property_info()
    kappa = sparrow.Protein(sequence).kappa
    assert info['Kappa']['raw_value'] == pytest.approx(kappa, abs=KAPPA_DIFFERENCE)
    assert info['Kappa']['raw_error'] == pytest.approx(abs(kappa - 0.3), abs=KAPPA_DIFFERENCE)
    assert info['Kappa']['within_tolerance'] and abs(kappa - 0.3) <= 0.02 + KAPPA_DIFFERENCE
    assert info['FCR']['raw_value'] == sparrow.Protein(sequence).FCR


def test_same_seed_gives_the_same_sequence_with_batched_properties():
    target = random_sequences(seed=1, number=1, length=40)[0]
    sequences = []
    for _ in range(2):
        optimizer = SequenceOptimizer(target_length=40, verbose=False, seed=11, max_iterations=15, num_starting_candidates=20)
        optimizer.add_property(Kappa, target_value=0.25, tolerance=0.01)
        optimizer.add_property(RadiusOfGyration, target_value=18.0, tolerance=0.1)
        optimizer.add_property(EndToEndDistance, target_value=45.0, tolerance=0.1)
        optimizer.add_property(MatchSequenceDisorder, target_sequence=target, tolerance=0.01)
        sequences.append(optimizer.run())
    assert sequences[0] == sequences[1]
    assert len(sequences[0]) == 40


def test_optimizer_reaches_a_radius_of_gyration_with_batched_predictions():
    optimizer = SequenceOptimizer(target_length=50, verbose=False, seed=2, max_iterations=300)
    optimizer.add_property(RadiusOfGyration, target_value=21.0, tolerance=0.5)
    sequence = optimizer.run()
    # checked with the prediction for one sequence, which the batch can differ from by rounding
    assert abs(float(sparrow.Protein(sequence).predictor.radius_of_gyration()) - 21.0) <= 0.5 + DIMENSIONS_DIFFERENCE
