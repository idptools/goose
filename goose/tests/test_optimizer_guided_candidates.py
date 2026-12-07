"""Coverage for the guided candidates of the SequenceOptimizer: the model of the properties
(goose.backend.optimizer_guidance) and how the optimizer uses it.

The model finds substitutions with numpy code or, if numba is installed, with compiled code. Every test
here is run with both. The tests that compare the two are in test_optimizer_guidance_compiled.py."""

import random

import numpy as np
import pytest

from goose.backend import fast_kappa, optimizer_guidance
from goose.backend.optimizer_guidance import CompositionModel
from goose.backend.optimizer_properties import (
    FCR, NCPR, CustomProperty, Hydrophobicity, Kappa,
)
from goose.optimize import SequenceOptimizer


AMINO_ACIDS = list('ACDEFGHIKLMNPQRSTVWY')
LENGTH = 60

# a property that is a straight line in the composition (the Kyte-Doolittle hydropathy of each residue)
HYDROPATHY = {'A': 1.8, 'C': 2.5, 'D': -3.5, 'E': -3.5, 'F': 2.8, 'G': -0.4, 'H': -3.2, 'I': 4.5, 'K': -3.9, 'L': 3.8,
              'M': 1.9, 'N': -3.5, 'P': -1.6, 'Q': -3.5, 'R': -4.5, 'S': -0.8, 'T': -0.7, 'V': 4.2, 'W': -0.9, 'Y': -1.3}


CODE_THAT_FINDS_SUBSTITUTIONS = ['numpy code'] + (['compiled code'] if fast_kappa.NUMBA_AVAILABLE else [])


@pytest.fixture(autouse=True, params=CODE_THAT_FINDS_SUBSTITUTIONS)
def code_that_finds_substitutions(request, monkeypatch):
    """runs every test with the numpy code and, if numba is installed, with the compiled code"""
    monkeypatch.setattr(fast_kappa, 'USE_NUMBA', request.param == 'compiled code')


def mean_hydropathy(sequence):
    return sum(HYDROPATHY[aa] for aa in sequence) / len(sequence)


def lysine_count(sequence):
    return float(sequence.count('K'))


def first_half_charge(sequence):
    """depends on where the residues are, not only on how many there are"""
    half = sequence[:len(sequence) // 2]
    return float(sum(half.count(aa) for aa in 'KR') - sum(half.count(aa) for aa in 'DE'))


def random_sequences(seed, number, length=LENGTH):
    rng = random.Random(seed)
    return [''.join(rng.choices(AMINO_ACIDS, k=length)) for _ in range(number)]


def counts_of(sequence):
    return [sequence.count(aa) for aa in AMINO_ACIDS]


def fitted_model(functions, constraints, targets, seed=1, number=100):
    """a model that was fitted to random sequences with these properties"""
    model = CompositionModel(AMINO_ACIDS, LENGTH, constraints, targets)
    sequences = random_sequences(seed, number)
    model.queue_sequences(sequences, [[function(sequence) for function in functions] for sequence in sequences])
    model.fit()
    return model


def apply(sequence, substitutions, rng):
    """the sequence after substitutions (replaced, replacement), each at a random position that has the replaced residue"""
    residues = list(sequence)
    positions = {aa: [i for i, residue in enumerate(sequence) if residue == aa] for aa in AMINO_ACIDS}
    for replaced, replacement in substitutions:
        where = positions[AMINO_ACIDS[replaced]]
        residues[where.pop(rng.randrange(len(where)))] = AMINO_ACIDS[replacement]
    return ''.join(residues)


# ------------------------------------------------------------------
# the model
# ------------------------------------------------------------------

def test_count_residues_is_the_number_of_each_amino_acid():
    model = CompositionModel(AMINO_ACIDS, LENGTH, ['exact'], [0.0])
    sequences = random_sequences(3, 25) + ['A' * LENGTH, 'Y' * LENGTH]
    counts = model.count_residues(sequences)
    assert counts.shape == (len(sequences), len(AMINO_ACIDS))
    for row, sequence in zip(counts, sequences):
        assert row.tolist() == counts_of(sequence)


def test_model_is_ready_after_enough_sequences():
    model = CompositionModel(AMINO_ACIDS, LENGTH, ['exact'], [0.0])
    assert not model.is_ready()
    sequences = random_sequences(4, optimizer_guidance.GUIDED_MIN_SEQUENCES - 1)
    model.queue_sequences(sequences, [[mean_hydropathy(sequence)] for sequence in sequences])
    assert not model.is_ready()
    model.queue_sequences(['A' * LENGTH], [[mean_hydropathy('A' * LENGTH)]])
    assert model.is_ready()
    # nothing is handed over by an empty list
    model.queue_sequences([], [])
    assert model.number_of_sequences == optimizer_guidance.GUIDED_MIN_SEQUENCES


def test_a_property_that_is_linear_in_the_composition_is_predicted():
    model = fitted_model([mean_hydropathy], ['exact'], [0.0])
    assert model.trust[0] == pytest.approx(1.0, abs=1e-3)
    coefficients = model._trusted_coefficients[:, 0]
    for old, old_aa in enumerate(AMINO_ACIDS):
        for new, new_aa in enumerate(AMINO_ACIDS):
            expected = (HYDROPATHY[new_aa] - HYDROPATHY[old_aa]) / LENGTH
            # the ridge term makes the fit very slightly smaller than the true change
            assert coefficients[new] - coefficients[old] == pytest.approx(expected, rel=0.02, abs=2e-4)


def test_a_property_that_does_not_follow_from_the_composition_is_not_trusted_after_predictions():
    """How well the model fits its own sequences says little. What counts is how well it predicted the
    candidates of an iteration, which only differ from their parent by where residues are."""
    model = fitted_model([lysine_count, first_half_charge], ['exact', 'exact'], [0.0, 0.0])
    rng = random.Random(8)
    parent = random_sequences(9, 1)[0]
    for _ in range(6):
        candidates = []
        for _ in range(5):
            # swaps: the composition stays the same, the charge of the first half changes
            residues = list(parent)
            i, j = rng.sample(range(LENGTH), 2)
            residues[i], residues[j] = residues[j], residues[i]
            candidates.append(''.join(residues))
        model.queue_sequences(candidates, [[lysine_count(c), first_half_charge(c)] for c in candidates],
                              parent=parent, parent_values=[lysine_count(parent), first_half_charge(parent)])
    model.fit()
    # nothing changed for the number of lysines, so there is nothing to say about it. The charge of the
    # first half changed although the composition did not, which the model can not predict.
    assert model.trust[1] == 0.0
    single, series = model.choose_substitutions(counts_of(parent), [lysine_count(parent), first_half_charge(parent)],
                                                [0.0, 1.0], [0.0, 0.0], counts_of(parent), 5, random.Random(0))
    assert single == [] and series == []


def test_trust_stays_high_when_the_predictions_were_right():
    model = fitted_model([mean_hydropathy], ['exact'], [0.0])
    rng = random.Random(10)
    parent = random_sequences(11, 1)[0]
    for _ in range(6):
        candidates = []
        for _ in range(5):
            residues = list(parent)
            residues[rng.randrange(LENGTH)] = rng.choice(AMINO_ACIDS)
            candidates.append(''.join(residues))
        model.queue_sequences(candidates, [[mean_hydropathy(c)] for c in candidates],
                              parent=parent, parent_values=[mean_hydropathy(parent)])
    model.fit()
    assert model.trust[0] > 0.99


def test_series_reaches_a_target_that_needs_several_substitutions():
    model = fitted_model([lysine_count], ['exact'], [0.0])
    sequence = random_sequences(12, 1)[0]
    target = lysine_count(sequence) + 4
    model = fitted_model([lysine_count], ['exact'], [target])
    single, series = model.choose_substitutions(counts_of(sequence), [lysine_count(sequence)], [1.0], [0.4],
                                                counts_of(sequence), 10, random.Random(1))
    # four residues have to become lysine, and nothing else is predicted to help after that
    assert len(series) == 4
    assert all(AMINO_ACIDS[replacement] == 'K' and AMINO_ACIDS[replaced] != 'K' for replaced, replacement in series)
    after = apply(sequence, series, random.Random(2))
    assert lysine_count(after) == target
    # every single substitution adds one lysine
    assert single and all(AMINO_ACIDS[replacement] == 'K' for _, replacement in single)


def test_series_is_not_longer_than_max_substitutions():
    sequence = random_sequences(13, 1)[0]
    model = fitted_model([lysine_count], ['exact'], [lysine_count(sequence) + 6])
    for max_substitutions in (1, 2, 5):
        _, series = model.choose_substitutions(counts_of(sequence), [lysine_count(sequence)], [1.0], [0.4],
                                               counts_of(sequence), max_substitutions, random.Random(3))
        assert len(series) == max_substitutions


def test_single_substitution_is_not_the_one_substitution_of_the_series():
    sequence = random_sequences(14, 1)[0]
    model = fitted_model([lysine_count], ['exact'], [lysine_count(sequence) + 1])
    single, series = model.choose_substitutions(counts_of(sequence), [lysine_count(sequence)], [1.0], [0.4],
                                                counts_of(sequence), 10, random.Random(4))
    assert len(series) == 1
    assert series[0] not in single


def test_no_substitutions_when_the_property_is_within_tolerance():
    sequence = random_sequences(15, 1)[0]
    model = fitted_model([mean_hydropathy], ['exact'], [mean_hydropathy(sequence) + 0.01])
    single, series = model.choose_substitutions(counts_of(sequence), [mean_hydropathy(sequence)], [1.0], [0.05],
                                                counts_of(sequence), 10, random.Random(5))
    assert single == [] and series == []


def test_substitutions_lower_the_error_of_a_real_valued_property():
    rng = random.Random(16)
    for sequence in random_sequences(17, 10):
        target = mean_hydropathy(sequence) + rng.choice([-0.6, 0.6])
        model = fitted_model([mean_hydropathy], ['exact'], [target])
        single, series = model.choose_substitutions(counts_of(sequence), [mean_hydropathy(sequence)], [1.0], [0.02],
                                                    counts_of(sequence), 10, random.Random(6))
        error = abs(mean_hydropathy(sequence) - target)
        assert series
        assert abs(mean_hydropathy(apply(sequence, series, rng)) - target) < error
        for substitution in single:
            assert abs(mean_hydropathy(apply(sequence, [substitution], rng)) - target) < error


@pytest.mark.parametrize('constraint, offset, expected', [
    ('minimum', 3, True),      # the value is below the minimum
    ('minimum', -3, False),    # the value is above the minimum
    ('maximum', -3, True),     # the value is above the maximum
    ('maximum', 3, False),     # the value is below the maximum
])
def test_minimum_and_maximum_constraints(constraint, offset, expected):
    sequence = random_sequences(18, 1)[0]
    # make sure that lysines can be added and taken away
    sequence = 'KKKKKK' + sequence[6:]
    target = lysine_count(sequence) + offset
    model = fitted_model([lysine_count], [constraint], [target])
    single, series = model.choose_substitutions(counts_of(sequence), [lysine_count(sequence)], [1.0], [0.0],
                                                counts_of(sequence), 10, random.Random(7))
    assert bool(series) is expected
    if expected:
        # The constraint is met after the series. The fit is very slightly smaller than the true change
        # (see GUIDED_RIDGE), so that the model can use one substitution more than is needed.
        after = lysine_count(apply(sequence, series, random.Random(8)))
        if constraint == 'minimum':
            assert target <= after <= target + 1
        else:
            assert target - 1 <= after <= target


def test_only_available_residues_are_replaced():
    sequence = random_sequences(19, 1)[0]
    model = fitted_model([lysine_count], ['exact'], [lysine_count(sequence) + 5])
    # only alanine and serine can be changed
    available = [sequence.count(aa) if aa in 'AS' else 0 for aa in AMINO_ACIDS]
    single, series = model.choose_substitutions(counts_of(sequence), [lysine_count(sequence)], [1.0], [0.4],
                                                available, 10, random.Random(9))
    assert series
    for replaced, _ in single + series:
        assert AMINO_ACIDS[replaced] in 'AS'
    # no amino acid is replaced more often than there are positions with it
    for aa in 'AS':
        assert sum(AMINO_ACIDS[replaced] == aa for replaced, _ in series) <= sequence.count(aa)


def test_substitutions_that_are_not_allowed_are_not_chosen():
    sequence = random_sequences(20, 1)[0]
    model = fitted_model([lysine_count], ['exact'], [lysine_count(sequence) + 5])
    glycine = AMINO_ACIDS.index('G')
    start = sequence.count('G')

    def is_allowed(counts, replaced, replacement):
        # glycine can not be replaced, and at most two lysines can be added
        return replaced != glycine and counts[AMINO_ACIDS.index('K')] < sequence.count('K') + 2

    single, series = model.choose_substitutions(counts_of(sequence), [lysine_count(sequence)], [1.0], [0.4],
                                                counts_of(sequence), 10, random.Random(10), is_allowed=is_allowed)
    assert len(series) == 2
    assert all(replaced != glycine for replaced, _ in single + series)
    assert apply(sequence, series, random.Random(11)).count('G') == start


def test_a_property_with_a_factor_of_zero_is_ignored():
    sequence = random_sequences(21, 1)[0]
    model = fitted_model([lysine_count, mean_hydropathy], ['exact', 'exact'],
                         [lysine_count(sequence) + 3, mean_hydropathy(sequence)])
    values = [lysine_count(sequence), mean_hydropathy(sequence)]
    single, series = model.choose_substitutions(counts_of(sequence), values, [0.0, 1.0], [0.4, 0.05],
                                                counts_of(sequence), 10, random.Random(12))
    assert single == [] and series == []


def test_the_same_substitutions_are_used_again_until_something_changes():
    sequence = random_sequences(22, 1)[0]
    model = fitted_model([mean_hydropathy], ['exact'], [mean_hydropathy(sequence) + 0.5])
    arguments = (counts_of(sequence), [mean_hydropathy(sequence)], [1.0], [0.02], counts_of(sequence), 10)
    rng = random.Random(13)
    first = model.choose_substitutions(*arguments, rng)
    state = rng.getstate()
    # nothing changed, so nothing is chosen again (no random numbers are used)
    assert model.choose_substitutions(*arguments, rng) == first
    assert rng.getstate() == state
    # the lists that are returned can be changed without changing what the model keeps
    first[1].clear()
    assert model.choose_substitutions(*arguments, rng)[1]
    # another weight for the error is a reason to choose again
    model.choose_substitutions(counts_of(sequence), [mean_hydropathy(sequence)], [2.0], [0.02], counts_of(sequence), 10, rng)
    assert rng.getstate() != state


def test_model_is_fitted_again_after_enough_new_sequences():
    sequence = random_sequences(23, 1)[0]
    model = fitted_model([mean_hydropathy], ['exact'], [mean_hydropathy(sequence) + 0.5])
    arguments = (counts_of(sequence), [mean_hydropathy(sequence)], [1.0], [0.02], counts_of(sequence), 10, random.Random(14))
    model.choose_substitutions(*arguments)
    assert model.number_of_fits == 1
    new = random_sequences(24, optimizer_guidance.GUIDED_REFIT_SEQUENCES - 1)
    model.queue_sequences(new, [[mean_hydropathy(s)] for s in new])
    model.choose_substitutions(*arguments)
    assert model.number_of_fits == 1
    model.queue_sequences(['A' * LENGTH], [[mean_hydropathy('A' * LENGTH)]])
    model.choose_substitutions(*arguments)
    assert model.number_of_fits == 2


def test_model_is_fitted_to_the_newest_sequences():
    model = CompositionModel(AMINO_ACIDS, LENGTH, ['exact'], [0.0])
    old = random_sequences(25, optimizer_guidance.GUIDED_WINDOW)
    model.queue_sequences(old, [[lysine_count(s)] for s in old])
    model.fit()
    lysine = AMINO_ACIDS.index('K')
    alanine = AMINO_ACIDS.index('A')
    assert model._trusted_coefficients[lysine, 0] - model._trusted_coefficients[alanine, 0] == pytest.approx(1.0, rel=0.02)
    # the same number of sequences where the value follows the number of alanines instead
    new = random_sequences(26, optimizer_guidance.GUIDED_WINDOW)
    model.queue_sequences(new, [[float(s.count('A'))] for s in new])
    model.fit()
    assert model._trusted_coefficients[alanine, 0] - model._trusted_coefficients[lysine, 0] == pytest.approx(1.0, rel=0.02)


def test_values_that_are_not_numbers_are_left_out_of_the_fit():
    model = CompositionModel(AMINO_ACIDS, LENGTH, ['exact'], [0.0])
    sequences = random_sequences(27, 60)
    values = [[lysine_count(s)] for s in sequences]
    values[3] = [float('nan')]
    values[10] = [float('inf')]
    model.queue_sequences(sequences, values)
    model.fit()
    assert model._stored == 58
    assert np.isfinite(model._trusted_coefficients).all()
    assert model.trust[0] == pytest.approx(1.0, abs=1e-3)


def test_model_predicts_nothing_if_the_fit_fails(monkeypatch):
    def fail(*args, **kwargs):
        raise np.linalg.LinAlgError('singular matrix')
    monkeypatch.setattr(optimizer_guidance.np.linalg, 'solve', fail)
    sequence = random_sequences(29, 1)[0]
    model = fitted_model([lysine_count], ['exact'], [lysine_count(sequence) + 3])
    assert model.trust.tolist() == [0.0]
    assert model.choose_substitutions(counts_of(sequence), [lysine_count(sequence)], [1.0], [0.4], counts_of(sequence),
                                      10, random.Random(0)) == ([], [])


def test_a_substitution_has_to_lower_the_error_by_more_than_the_smallest_improvement():
    """A substitution is good enough with half of the improvement of the best one, but not if that is
    less than SMALLEST_IMPROVEMENT."""
    model = CompositionModel(AMINO_ACIDS, LENGTH, ['exact'], [0.0])
    alanine, cysteine, aspartate = (AMINO_ACIDS.index(aa) for aa in 'ACD')
    # one more residue of any other amino acid raises the value by 1, which is far worse
    coefficients = np.ones((len(AMINO_ACIDS), 1))
    coefficients[alanine] = 0.0
    coefficients[cysteine] = -1.5e-12
    coefficients[aspartate] = -0.9e-12
    model._coefficients = coefficients
    model._trusted_coefficients = coefficients.copy()
    model._is_predicted = np.array([True])
    counts = [3] * len(AMINO_ACIDS)
    # The value is 1.5e-12 above the target. A to C lowers the error by all of that, and A to D by 0.9e-12,
    # which is more than half of it but less than SMALLEST_IMPROVEMENT.
    single, series = model.choose_substitutions(counts, [1.5e-12], [1.0], [1e-14], counts, 0, random.Random(0))
    assert optimizer_guidance.SMALLEST_IMPROVEMENT == 1e-12
    assert single == [(alanine, cysteine)] and series == []


def test_a_property_without_a_tolerance_has_to_be_very_close_to_its_target():
    """A property without a tolerance (a tolerance of 0) has no error if it is within ERROR_WITHOUT_TOLERANCE
    of its target, as in the optimizer."""
    assert optimizer_guidance.ERROR_WITHOUT_TOLERANCE == 1e-8
    model = CompositionModel(AMINO_ACIDS, LENGTH, ['exact'], [0.0])
    alanine, cysteine = AMINO_ACIDS.index('A'), AMINO_ACIDS.index('C')
    counts = [3] * len(AMINO_ACIDS)
    for distance, chosen in ((5e-9, []), (5e-8, [(alanine, cysteine)])):
        # A to C brings the value to the target, and every other amino acid takes it far away
        coefficients = np.ones((len(AMINO_ACIDS), 1))
        coefficients[alanine] = 0.0
        coefficients[cysteine] = -distance
        model._coefficients = coefficients
        model._trusted_coefficients = coefficients.copy()
        model._is_predicted = np.array([True])
        model._chosen_for = None
        single, series = model.choose_substitutions(counts, [distance], [1.0], [0.0], counts, 0, random.Random(0))
        assert single == chosen and series == []


def test_an_error_equal_to_the_tolerance_is_no_error():
    """A property is within its tolerance if its error is not above it, as in the optimizer."""
    model = CompositionModel(AMINO_ACIDS, LENGTH, ['exact'], [0.0])
    alanine, cysteine = AMINO_ACIDS.index('A'), AMINO_ACIDS.index('C')
    # A to C lowers the value by 2, and every other amino acid raises it by 10
    coefficients = np.full((len(AMINO_ACIDS), 1), 10.0)
    coefficients[alanine] = 0.0
    coefficients[cysteine] = -2.0
    model._coefficients = coefficients
    model._trusted_coefficients = coefficients.copy()
    model._is_predicted = np.array([True])
    counts = [3] * len(AMINO_ACIDS)
    for value, chosen in ((2.0, []), (2.5, [(alanine, cysteine)])):
        single, series = model.choose_substitutions(counts, [value], [1.0], [2.0], counts, 0, random.Random(0))
        assert single == chosen and series == []


def test_model_without_sequences_chooses_nothing():
    model = CompositionModel(AMINO_ACIDS, LENGTH, ['exact'], [1.0])
    sequence = random_sequences(28, 1)[0]
    assert model.choose_substitutions(counts_of(sequence), [0.0], [1.0], [0.0], counts_of(sequence), 10, random.Random(0)) == ([], [])


def test_model_checks_its_arguments():
    with pytest.raises(ValueError):
        CompositionModel(AMINO_ACIDS, LENGTH, ['exact'], [0.0, 1.0])
    with pytest.raises(ValueError):
        CompositionModel(AMINO_ACIDS, LENGTH, ['closest'], [0.0])
    model = CompositionModel(AMINO_ACIDS, LENGTH, ['exact'], [0.0])
    with pytest.raises(ValueError):
        model.queue_sequences(['A' * LENGTH], [[0.0]], parent='C' * LENGTH)


# ------------------------------------------------------------------
# the optimizer
# ------------------------------------------------------------------

def basic_optimizer(seed, length=100, **kwargs):
    optimizer = SequenceOptimizer(length, seed=seed, verbose=False, **kwargs)
    optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05)
    optimizer.add_property(FCR, target_value=0.3, tolerance=0.005)
    optimizer.add_property(NCPR, target_value=0.1, tolerance=0.005)
    return optimizer


def record_candidates(optimizer):
    """every list of candidates that the optimizer makes during a run, with the sequence it was made from"""
    made = []
    generate = optimizer._generate_candidates

    def recording(sequence, iteration, stagnation_counter=0):
        candidates = generate(sequence, iteration, stagnation_counter)
        made.append((sequence, list(candidates)))
        return candidates

    optimizer._generate_candidates = recording
    return made


def differences(first, second):
    return [(a, b) for a, b in zip(first, second) if a != b]


# the optimizer has its own order of the amino acids. A substitution is two positions in that list.
OPTIMIZER_AMINO_ACIDS = SequenceOptimizer(10, verbose=False).aa_list


def positions_of(amino_acids):
    return [OPTIMIZER_AMINO_ACIDS.index(aa) for aa in amino_acids]


def optimizer_counts_of(sequence):
    return [sequence.count(aa) for aa in OPTIMIZER_AMINO_ACIDS]


class ModelThatChooses:
    """stands in for the model: always ready, and chooses the substitutions that it was given"""

    def __init__(self, single, series):
        self.single, self.series = single, series
        self.calls = []

    def is_ready(self):
        return True

    def queue_sequences(self, *args, **kwargs):
        pass

    def choose_substitutions(self, counts, values, factors, tolerances, available, max_substitutions, rng, is_allowed=None):
        self.calls.append(dict(counts=list(counts), values=list(values), factors=list(factors), tolerances=list(tolerances),
                               available=list(available), max_substitutions=max_substitutions, is_allowed=is_allowed))
        return list(self.single), list(self.series)


def optimizer_with_model(model, sequence, **kwargs):
    """an optimizer that is set up as it is inside of a run, with the sequence evaluated and a stand-in for the model"""
    optimizer = basic_optimizer(0, length=len(sequence), **kwargs)
    optimizer._resolve_fixed_positions()
    optimizer._start_guided_model()
    optimizer._evaluate_sequence(sequence)
    optimizer._guided_model = model
    return optimizer


def test_guided_candidates_are_on_by_default_and_can_be_turned_off():
    assert SequenceOptimizer(50, verbose=False).enable_guided_candidates is True
    optimizer = basic_optimizer(0, enable_guided_candidates=False)
    optimizer.run()
    assert optimizer._guided_model is None


def test_no_model_is_made_when_guided_candidates_are_off(monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError('the model must not be made')
    monkeypatch.setattr(optimizer_guidance, 'CompositionModel', fail)
    optimizer = basic_optimizer(1, enable_guided_candidates=False)
    assert len(optimizer.run()) == 100


def test_run_makes_and_uses_the_model():
    optimizer = basic_optimizer(2)
    made = record_candidates(optimizer)
    sequence = optimizer.run()
    model = optimizer._guided_model
    assert isinstance(model, CompositionModel)
    assert model.number_of_fits >= 1
    # every sequence that was calculated was handed over to the model
    assert model.number_of_sequences == optimizer._cache_misses
    # the number of candidates of an iteration is the same as without guided candidates
    assert all(len(candidates) == optimizer.num_candidates + optimizer.num_swap_candidates for _, candidates in made)
    info = optimizer._evaluate_sequence(sequence)[1]
    assert all(entry['within_tolerance'] for entry in info.values())


def test_guided_runs_need_fewer_iterations():
    guided = sum(_iterations(basic_optimizer(seed)) for seed in range(8))
    unguided = sum(_iterations(basic_optimizer(seed, enable_guided_candidates=False)) for seed in range(8))
    # in tests this was about a third. The margin is wide, so that the test does not depend on the seeds.
    assert guided < 0.75 * unguided


def _iterations(optimizer):
    optimizer.run()
    return optimizer.iteration


def test_same_seed_gives_the_same_sequence():
    first = basic_optimizer(5).run()
    second = basic_optimizer(5).run()
    assert first == second
    assert basic_optimizer(6).run() != first


def test_every_run_starts_with_a_new_model():
    optimizer = basic_optimizer(7)
    first = optimizer.run()
    first_model = optimizer._guided_model
    evaluated = first_model.number_of_sequences
    second = optimizer.run()
    assert optimizer._guided_model is not first_model
    assert first_model.number_of_sequences == evaluated
    # the second run is the same as the first run of a new optimizer with the next state of the random
    # numbers would be: it does not use anything that the model learned in the first run
    assert len(first) == len(second) == 100


def test_adding_a_property_drops_the_model_of_the_previous_run():
    optimizer = basic_optimizer(8)
    optimizer.run()
    assert optimizer._guided_model is not None
    optimizer.add_property(Kappa, target_value=0.25, tolerance=0.03)
    assert optimizer._guided_model is None
    # candidates can be made before the next run, and the next run makes a model for all four properties
    assert len(optimizer._generate_candidates(optimizer.best_sequence, 1)) == optimizer.num_candidates + optimizer.num_swap_candidates
    optimizer.run()
    assert optimizer._guided_model.number_of_properties == 4


def test_model_is_not_made_when_the_composition_is_fixed():
    optimizer = SequenceOptimizer(40, seed=0, verbose=False, max_iterations=20,
                                  aa_fraction_ranges={aa: 2 / 40 for aa in AMINO_ACIDS})
    optimizer.add_property(Kappa, target_value=0.3, tolerance=0.02)
    optimizer.run()
    assert optimizer._guided_model is None


def test_guided_candidates_take_the_place_of_a_point_mutation_and_a_multi_mutation():
    sequence = random_sequences(30, 1, length=100)[0]
    alanine, lysine, serine, glutamate = positions_of('AKSE')
    model = ModelThatChooses(single=[(alanine, lysine)], series=[(serine, glutamate), (alanine, lysine), (serine, lysine)])
    optimizer = optimizer_with_model(model, sequence)
    candidates = optimizer._generate_candidates(sequence, 1)
    assert len(candidates) == optimizer.num_candidates + optimizer.num_swap_candidates
    assert candidates[0] == sequence
    # current sequence, random point mutation, guided substitution, guided series, random multi-mutation, swap
    assert len(differences(sequence, candidates[1])) == 1
    assert differences(sequence, candidates[2]) == [('A', 'K')]
    assert sorted(differences(sequence, candidates[3])) == sorted([('S', 'E'), ('A', 'K'), ('S', 'K')])
    assert sorted(candidates[5]) == sorted(sequence) and candidates[5] != sequence
    # the model was asked once, with the composition and the tolerances of the properties
    assert len(model.calls) == 1
    call = model.calls[0]
    assert call['counts'] == optimizer_counts_of(sequence) == call['available']
    assert call['tolerances'] == [0.05, 0.005, 0.005]
    assert call['max_substitutions'] == 10
    assert call['is_allowed'] is None
    assert len(call['values']) == len(call['factors']) == 3


def test_model_gets_the_weights_of_the_errors_and_the_numbers_of_the_sequence():
    sequence = random_sequences(36, 1, length=100)[0]
    model = ModelThatChooses(single=[], series=[])
    optimizer = optimizer_with_model(model, sequence)
    optimizer.properties[1].weight = 4.0
    optimizer.normalization_factors = {'Hydrophobicity': 2.0, 'FCR': 3.0, 'NCPR': 5.0}
    optimizer.property_scales = {'Hydrophobicity': 1.5, 'FCR': 1.0, 'NCPR': 0.5}
    optimizer.norm_boost_factors = {'NCPR': 7.0}
    optimizer._generate_candidates(sequence, 1)
    call = model.calls[0]
    # normalization factor * boost * weight * scale, as in the weighted error of the optimizer
    assert call['factors'] == pytest.approx([2.0 * 1.5, 3.0 * 4.0, 5.0 * 7.0 * 0.5])
    _, info = optimizer._evaluate_sequence(sequence)
    assert call['values'] == pytest.approx([info[name]['raw_value'] for name in ('Hydrophobicity', 'FCR', 'NCPR')])
    for name, factor in zip(('Hydrophobicity', 'FCR', 'NCPR'), call['factors']):
        assert info[name]['weighted_error'] == pytest.approx(info[name]['raw_error'] * factor)


def test_candidates_are_swaps_when_the_model_has_no_substitution():
    sequence = random_sequences(31, 1, length=100)[0]
    optimizer = optimizer_with_model(ModelThatChooses(single=[], series=[]), sequence)
    for iteration in range(1, 30):
        candidates = optimizer._generate_candidates(sequence, iteration)
        assert len(candidates) == optimizer.num_candidates + optimizer.num_swap_candidates
        # the two candidates of the model and the swap candidate keep the composition
        for candidate in candidates[2:4] + candidates[5:]:
            assert sorted(candidate) == sorted(sequence)


def test_random_mutations_when_the_model_has_no_substitution_and_swaps_are_off():
    sequence = random_sequences(32, 1, length=100)[0]
    optimizer = optimizer_with_model(ModelThatChooses(single=[], series=[]), sequence, num_swap_candidates=0)
    changed_composition = 0
    for iteration in range(1, 30):
        candidates = optimizer._generate_candidates(sequence, iteration)
        assert len(candidates) == optimizer.num_candidates
        changed_composition += sum(sorted(candidate) != sorted(sequence) for candidate in candidates[1:])
    # all four are mutations again (a few of them can keep the composition by chance)
    assert changed_composition > 3.5 * 29


@pytest.mark.parametrize('num_candidates, guided_single, guided_series', [(2, False, False), (3, False, True), (4, True, True), (9, True, True)])
def test_one_point_mutation_always_stays_random(num_candidates, guided_single, guided_series):
    sequence = random_sequences(33, 1, length=100)[0]
    alanine, lysine, serine, glutamate = positions_of('AKSE')
    model = ModelThatChooses(single=[(alanine, lysine)], series=[(serine, glutamate), (serine, lysine)])
    optimizer = optimizer_with_model(model, sequence, num_candidates=num_candidates, enable_shuffling=False)
    candidates = optimizer._generate_candidates(sequence, 1)
    assert len(candidates) == num_candidates + optimizer.num_swap_candidates
    assert (differences(sequence, candidates[1]) != [('A', 'K')] or not guided_single)
    has_single = any(differences(sequence, candidate) == [('A', 'K')] for candidate in candidates)
    has_series = any(sorted(differences(sequence, candidate)) == [('S', 'E'), ('S', 'K')] for candidate in candidates)
    assert has_single is guided_single
    assert has_series is guided_series
    assert bool(model.calls) is (guided_single or guided_series)


def test_guided_candidates_do_not_change_fixed_positions():
    sequence = 'S' * 10 + random_sequences(34, 1, length=90)[0].replace('S', 'T')
    fixed = {i: 'S' for i in range(8)}
    serine, lysine, glutamate = positions_of('SKE')
    model = ModelThatChooses(single=[(serine, lysine)], series=[(serine, glutamate), (serine, lysine)])
    optimizer = optimizer_with_model(model, sequence, fixed_positions=fixed)
    for iteration in range(1, 40):
        candidates = optimizer._generate_candidates(sequence, iteration)
        for candidate in candidates:
            assert candidate[:8] == 'S' * 8
        assert differences(sequence, candidates[2]) == [('S', 'K')]
    # only the two serines that are not fixed are available
    assert model.calls[0]['available'][serine] == 2
    assert model.calls[0]['counts'][serine] == 10


def test_every_substitution_of_a_series_is_at_another_position():
    # two serines, and a series that replaces a serine twice: both serines have to be replaced
    sequence = 'S' + random_sequences(37, 1, length=98)[0].replace('S', 'T') + 'S'
    serine, lysine, glutamate = positions_of('SKE')
    model = ModelThatChooses(single=[], series=[(serine, glutamate), (serine, lysine)])
    optimizer = optimizer_with_model(model, sequence)
    for iteration in range(1, 40):
        candidates = optimizer._generate_candidates(sequence, iteration)
        series = candidates[3]
        assert 'S' not in series
        assert sorted(differences(sequence, series)) == [('S', 'E'), ('S', 'K')]


def test_model_is_given_the_fraction_ranges():
    sequence = 'GGGGGGGGPPPPP' + 'A' * 87
    model = ModelThatChooses(single=[], series=[])
    optimizer = optimizer_with_model(model, sequence, aa_fraction_ranges={'G': (0.05, 0.10), 'P': (0.0, 0.05)})
    optimizer._generate_candidates(sequence, 1)
    is_allowed = model.calls[0]['is_allowed']
    assert is_allowed is not None
    counts = optimizer_counts_of(sequence)
    alanine, glycine, proline = positions_of('AGP')
    # there are 8 glycines (5 to 10 are allowed) and 5 prolines (at most 5 are allowed)
    assert is_allowed(counts, alanine, glycine)
    assert not is_allowed(counts, alanine, proline)
    assert is_allowed(counts, proline, alanine)


def test_guided_candidates_stay_within_narrow_fraction_ranges():
    # FCR has to go up to 0.3, and of the charged residues only glutamate can be added freely. The model
    # would also choose lysine, arginine and aspartate if it was not told about the ranges.
    ranges = {'K': (0.0, 0.02), 'R': (0.0, 0.02), 'D': (0.0, 0.02)}
    for seed in range(3):
        optimizer = SequenceOptimizer(100, seed=seed, verbose=False, aa_fraction_ranges=ranges)
        optimizer.add_property(FCR, target_value=0.3, tolerance=0.005)
        made = record_candidates(optimizer)
        sequence = optimizer.run()
        assert made
        for _, candidates in made:
            for candidate in candidates:
                assert all(candidate.count(aa) <= 2 for aa in 'KRD')
        assert sum(sequence.count(aa) for aa in 'DEKR') == 30


def test_guided_candidates_stay_within_fraction_ranges_during_a_run():
    ranges = {'G': (0.05, 0.10), 'P': (0.0, 0.05), 'KR': (0.10, 0.25), 'W': 0.01, 'C': 0.0}
    fixed = {0: 'M', 5: 'W', 99: 'K'}
    for seed in range(3):
        optimizer = basic_optimizer(seed, aa_fraction_ranges=ranges, fixed_positions=fixed)
        made = record_candidates(optimizer)
        optimizer.run()
        assert optimizer._guided_model is not None
        assert made
        for _, candidates in made:
            for candidate in candidates:
                assert all(candidate[i] == aa for i, aa in fixed.items())
                assert 5 <= candidate.count('G') <= 10
                assert candidate.count('P') <= 5
                assert 10 <= candidate.count('K') + candidate.count('R') <= 25
                assert candidate.count('W') == 1
                assert candidate.count('C') == 0


def test_substitution_is_allowed_follows_the_fraction_ranges():
    optimizer = SequenceOptimizer(20, seed=0, verbose=False, aa_fraction_ranges={'G': (0.1, 0.2), 'KR': (0.1, 0.2)})
    index = optimizer.aa_list.index
    sequence = 'GG' + 'KR' + 'A' * 16
    counts = [sequence.count(aa) for aa in optimizer.aa_list]
    # two glycines is the fewest that are allowed, and four the most
    assert not optimizer._substitution_is_allowed(counts, index('G'), index('A'))
    assert optimizer._substitution_is_allowed(counts, index('A'), index('G'))
    four_glycines = [('GGGG' + 'KR' + 'A' * 14).count(aa) for aa in optimizer.aa_list]
    assert not optimizer._substitution_is_allowed(four_glycines, index('A'), index('G'))
    # lysine and arginine have a range together: one can replace the other, but not both can go
    assert optimizer._substitution_is_allowed(counts, index('K'), index('R'))
    assert not optimizer._substitution_is_allowed(counts, index('K'), index('A'))
    four_charged = [('GG' + 'KKRR' + 'A' * 14).count(aa) for aa in optimizer.aa_list]
    assert not optimizer._substitution_is_allowed(four_charged, index('A'), index('K'))
    assert optimizer._substitution_is_allowed(four_charged, index('K'), index('A'))


def test_properties_whose_error_does_not_follow_from_their_value_are_modelled_by_their_error():
    class Aromatic(CustomProperty):
        def calculate_raw_value(self, protein):
            return sum(protein.sequence.count(aa) for aa in 'FWY') / len(protein.sequence)

    reference = random_sequences(35, 1, length=80)[0]
    optimizer = SequenceOptimizer(80, seed=0, verbose=False)
    optimizer.add_property(Aromatic, target_value=0.1, tolerance=0.01)
    optimizer.add_property(FCR, target_value=0.25, constraint_type='minimum', tolerance=0.0)
    optimizer.add_property(Hydrophobicity, calculate_as_linear_profile=True, target_sequence=reference, window_size=9, tolerance=0.3)
    optimizer._start_guided_model()
    model = optimizer._guided_model
    assert optimizer._guided_value_keys == [('Aromatic', 'raw_value'), ('FCR', 'raw_value'), ('Hydrophobicity', 'raw_error')]
    assert model._is_exact.tolist() == [True, False, False]
    assert model._signs.tolist() == [1.0, -1.0, 1.0]
    assert model._targets.tolist() == [0.1, 0.25, 0.0]
    assert optimizer._guided_tolerances == [0.01, 0.0, 0.3]


def test_custom_property_is_optimized_with_guided_candidates():
    class Aromatic(CustomProperty):
        def calculate_raw_value(self, protein):
            return sum(protein.sequence.count(aa) for aa in 'FWY') / len(protein.sequence)

    for seed in range(3):
        optimizer = SequenceOptimizer(100, seed=seed, verbose=False)
        optimizer.add_property(Aromatic, target_value=0.12, tolerance=0.005)
        optimizer.add_property(FCR, target_value=0.3, tolerance=0.005)
        sequence = optimizer.run()
        assert sum(sequence.count(aa) for aa in 'FWY') == 12
        assert sum(sequence.count(aa) for aa in 'DEKR') == 30


def test_model_is_dropped_if_a_property_does_not_return_a_number():
    optimizer = basic_optimizer(0)
    optimizer._start_guided_model()
    assert optimizer._guided_model is not None
    raw = {name: {'raw_value': None, 'raw_error': 0.0} for name in optimizer._property_names}
    optimizer._queue_for_guided_model(['A' * 100], [raw])
    assert optimizer._guided_model is None


def test_candidates_of_an_iteration_are_compared_to_what_the_model_predicted():
    # the hydropathy can not be exactly this value, so the run uses all of its iterations
    optimizer = SequenceOptimizer(100, seed=9, verbose=False, max_iterations=40)
    optimizer.add_property(Hydrophobicity, target_value=3.00123)
    optimizer.add_property(FCR, target_value=0.3)
    optimizer.add_property(NCPR, target_value=0.1)
    optimizer.run()
    assert optimizer.iteration == 40
    model = optimizer._guided_model
    assert model.number_of_fits > 3
    # hydropathy, FCR and NCPR follow from the composition, so the model predicted them well
    assert model._predictions > 0
    assert (model.trust > 0.9).all()
