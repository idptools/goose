"""Coverage for how the SequenceOptimizer compares properties with different units, recovers from
stagnation, chooses between the candidates of an iteration and mutates sequences with composition limits."""

from collections import Counter, deque
import importlib

import pytest
import sparrow

from goose.backend.optimizer_properties import FCR, NCPR, SCD, CustomProperty, Hydrophobicity, Kappa
from goose.optimize import MUTANTS_FOR_PROPERTY_STEP, NORMALIZED_ERROR_AT_SCALE, SequenceOptimizer


SEQUENCE = 'MSEDKQRTYHLNVAIGPKWFSDEEKRKSGSNQTPQGSDEERKKSGSTPQN'
OTHER_SEQUENCE = 'GSGSKEKEGSGSRDRDGSGSQNQNGSGSAPAPGSGSKEKEGSGSRDRDGS'


class Lookup(CustomProperty):
    """A property whose value for each sequence comes from a table. The target is 0, so the value is the error."""

    def __init__(self, table, **kwargs):
        super().__init__(target_value=0, **kwargs)
        self.table = table

    def calculate_raw_value(self, protein):
        return self.table[protein.sequence]


class Pair(CustomProperty):
    """One of two values that a table has for each sequence."""

    def __init__(self, index, table, **kwargs):
        super().__init__(target_value=0, **kwargs)
        self.index = index
        self.table = table

    def calculate_raw_value(self, protein):
        return self.table[protein.sequence][self.index]


class ScaledFCR(CustomProperty):
    """FCR in other units: the value, and so the target and tolerance, are all multiplied by the same number."""

    def __init__(self, units, target_value, **kwargs):
        super().__init__(target_value=target_value, **kwargs)
        self.units = units

    def calculate_raw_value(self, protein):
        return protein.FCR * self.units


class Constant(CustomProperty):
    """A property that no mutation changes."""

    def calculate_raw_value(self, protein):
        return 5.0


def use_candidates(monkeypatch, optimizer, batches):
    """Make the optimizer try the given candidates. batches is a dict of iteration to list of candidates, and
    the current sequence is the only candidate in every other iteration. Returns the current sequence at
    the start of every iteration."""
    current = []

    def candidates(sequence, iteration, stagnation_counter=0):
        current.append(optimizer.best_sequence)
        return batches.get(iteration, [optimizer.best_sequence])

    monkeypatch.setattr(optimizer, '_generate_candidates', candidates)
    return current


# ---------------------------------------------------------------------------------------------
# the scale that the error of each property is measured on
# ---------------------------------------------------------------------------------------------

def test_scale_of_a_property_is_its_tolerance():
    optimizer = SequenceOptimizer(target_length=50, verbose=False, max_iterations=0, num_starting_candidates=10, seed=1)
    optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05)
    optimizer.add_property(SCD, target_value=-2.0, tolerance=0.5)
    optimizer.run()
    assert optimizer.property_error_scales == {'Hydrophobicity': 0.05, 'SCD': 0.5}
    # a raw error that is as large as the tolerance is the same normalized error for every property
    assert optimizer.normalization_factors['Hydrophobicity'] * 0.05 == pytest.approx(NORMALIZED_ERROR_AT_SCALE)
    assert optimizer.normalization_factors['SCD'] * 0.5 == pytest.approx(NORMALIZED_ERROR_AT_SCALE)
    _, info = optimizer._evaluate_sequence(SEQUENCE)
    for name, tolerance in (('Hydrophobicity', 0.05), ('SCD', 0.5)):
        assert info[name]['normalized_error'] == pytest.approx(NORMALIZED_ERROR_AT_SCALE * info[name]['raw_error'] / tolerance)


def test_scale_of_a_property_without_a_tolerance_is_the_change_from_one_mutation():
    optimizer = SequenceOptimizer(target_length=100, verbose=False, max_iterations=0, num_starting_candidates=10, seed=1)
    optimizer.add_property(FCR, target_value=0.3)
    optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05)
    optimizer.add_property(Constant, target_value=3.0)
    optimizer.run()
    # one mutation changes the FCR of 100 residues by 0.01 (or does not change it)
    assert optimizer.property_error_scales['FCR'] == pytest.approx(0.01)
    assert optimizer.property_error_scales['Hydrophobicity'] == 0.05
    # no mutation changes this property, so its scale is how far it is from its target
    assert optimizer.property_error_scales['Constant'] == 2.0
    assert optimizer.normalization_factors['FCR'] == pytest.approx(NORMALIZED_ERROR_AT_SCALE / 0.01)


def test_mutation_steps_are_only_estimated_for_properties_without_a_tolerance():
    def evaluations(**tolerance):
        optimizer = SequenceOptimizer(target_length=50, verbose=False, max_iterations=0, seed=1)
        optimizer.add_property(FCR, target_value=0.3, **tolerance)
        optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05)
        optimizer.set_initial_sequence(SEQUENCE)
        optimizer.run()
        return optimizer._cache_misses

    # only the starting sequence is evaluated if every property has a tolerance
    assert evaluations(tolerance=0.01) == 1
    assert 1 < evaluations() <= 1 + MUTANTS_FOR_PROPERTY_STEP


def test_mutation_steps():
    optimizer = SequenceOptimizer(target_length=50, verbose=False, seed=2)
    optimizer.add_property(FCR, target_value=0.3)
    optimizer.add_property(NCPR, target_value=0.0)
    optimizer.add_property(Constant, target_value=3.0)
    steps = optimizer._estimate_mutation_steps(SEQUENCE)
    assert steps['FCR'] == pytest.approx(1 / 50)
    assert steps['NCPR'] == pytest.approx(1 / 50)
    assert steps['Constant'] == 0.0


def test_normalization_does_not_depend_on_how_far_the_starting_sequence_is_from_the_targets():
    def factors(starting_sequence):
        optimizer = SequenceOptimizer(target_length=50, verbose=False, max_iterations=0, seed=1)
        optimizer.add_property(FCR, target_value=sparrow.Protein(SEQUENCE).FCR, tolerance=0.01)
        optimizer.add_property(Hydrophobicity, target_value=4.0, tolerance=0.05)
        optimizer.add_property(Kappa, target_value=0.3, tolerance=0.02)
        optimizer.set_initial_sequence(starting_sequence)
        optimizer.run()
        return optimizer.normalization_factors

    # the first sequence already has the target FCR. Its FCR used to get a much larger factor because of that.
    assert factors(SEQUENCE) == factors(OTHER_SEQUENCE)
    assert factors(SEQUENCE)['FCR'] == pytest.approx(NORMALIZED_ERROR_AT_SCALE / 0.01)


def test_single_property_is_not_normalized():
    optimizer = SequenceOptimizer(target_length=50, verbose=False, max_iterations=0, num_starting_candidates=5, seed=1)
    optimizer.add_property(SCD, target_value=-2.0, tolerance=0.5)
    optimizer.run()
    assert optimizer.normalization_factors == {'SCD': 1.0}


def test_weighted_scaled_sum_uses_the_current_factors_and_the_weights():
    optimizer = SequenceOptimizer(target_length=2, verbose=False)
    table = {'AA': 4.0, 'CC': 0.5}
    optimizer.add_property(Lookup, table=table, tolerance=1.0, weight=3.0)
    optimizer.add_property(Lookup, table={'AA': 0.02, 'CC': 0.5}, tolerance=0.1)
    _, info = optimizer._evaluate_sequence('AA')
    # without factors, the raw errors are added (4.0 * 3 + 0.02)
    assert optimizer._weighted_scaled_sum(info, unsatisfied_only=False) == pytest.approx(12.02)
    optimizer.normalization_factors = {'Lookup': 0.5, 'Lookup_2': 10.0}
    # the info was made before the factors were set, and the sum uses the factors as they are now
    assert optimizer._weighted_scaled_sum(info, unsatisfied_only=False) == pytest.approx(4.0 * 3 * 0.5 + 0.02 * 10.0)
    # the second property is within its tolerance
    assert optimizer._weighted_scaled_sum(info, unsatisfied_only=True) == pytest.approx(4.0 * 3 * 0.5)


# 'AA' has the lower sum of raw errors (0.55 against 2.0). In units of the tolerances, 'CC' is closer
# to the targets (2.0 against 0.5 + 5.0). Neither sequence is within both tolerances.
LARGE_UNITS = {'AA': 0.5, 'CC': 2.0}
SMALL_UNITS = {'AA': 0.05, 'CC': 0.0}


def units_optimizer(**kwargs):
    optimizer = SequenceOptimizer(target_length=2, verbose=False, enable_error_tolerance=False, **kwargs)
    optimizer.add_property(Lookup, table=LARGE_UNITS, tolerance=1.0)
    optimizer.add_property(Lookup, table=SMALL_UNITS, tolerance=0.01)
    return optimizer


def test_starting_candidate_is_chosen_on_the_scale_of_each_property(monkeypatch):
    optimizer = units_optimizer(max_iterations=0)
    module = importlib.import_module('goose.optimize')
    monkeypatch.setattr(module, 'build_diverse_initial_sequences', lambda *args, **kwargs: ['AA', 'CC'])
    # the property with the larger numbers used to decide this
    assert optimizer.run() == 'CC'


def test_returned_sequence_is_chosen_on_the_scale_of_each_property(monkeypatch):
    optimizer = units_optimizer(max_iterations=3)
    optimizer.set_initial_sequence('AA')
    use_candidates(monkeypatch, optimizer, {1: ['AA', 'CC']})
    assert optimizer.run() == 'CC'


@pytest.mark.parametrize('tolerances', [True, False])
@pytest.mark.parametrize('seed', [1, 2, 3])
def test_result_does_not_depend_on_the_units_of_a_property(tolerances, seed):
    def optimize(units):
        optimizer = SequenceOptimizer(target_length=60, verbose=False, max_iterations=150, num_starting_candidates=50, seed=seed)
        optimizer.add_property(ScaledFCR, units=units, target_value=0.3 * units, tolerance=0.005 * units if tolerances else 0.0)
        optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05 if tolerances else 0.0)
        optimizer.add_property(Kappa, target_value=0.3, tolerance=0.02 if tolerances else 0.0)
        return optimizer.run(), optimizer.iteration

    # 1024 is used because multiplying by a power of 2 does not round any number
    assert optimize(1024.0) == optimize(1.0)


# ---------------------------------------------------------------------------------------------
# stagnation recovery
# ---------------------------------------------------------------------------------------------

def stagnant_optimizer(errors, tolerances=None, **kwargs):
    """An optimizer whose current sequence has the given errors, one property for each error."""
    optimizer = SequenceOptimizer(target_length=2, verbose=False, **kwargs)
    tolerances = tolerances or [1.0] * len(errors)
    for error, tolerance in zip(errors, tolerances):
        optimizer.add_property(Lookup, table={'AA': error}, tolerance=tolerance)
    optimizer.normalization_factors = {name: NORMALIZED_ERROR_AT_SCALE / tolerance
                                       for name, tolerance in zip(optimizer._property_names, tolerances)}
    optimizer._normalization_initialized = True
    optimizer.best_sequence = 'AA'
    return optimizer


def test_recovery_boosts_the_properties_that_did_not_improve():
    optimizer = stagnant_optimizer([5.0, 5.0, 5.0])
    # since the optimizer last improved, the first property improved by a fifth, the second did not
    # change and the third got worse
    optimizer._stagnation_start_errors = {'Lookup': 6.25, 'Lookup_2': 5.0, 'Lookup_3': 4.0}
    optimizer._apply_stagnation_recovery()
    assert optimizer.property_scales == {'Lookup': 1.0, 'Lookup_2': 2.0, 'Lookup_3': 2.0}


def test_recovery_does_nothing_for_properties_that_are_within_tolerance():
    optimizer = stagnant_optimizer([0.5, 5.0])
    optimizer._stagnation_start_errors = {'Lookup': 0.5, 'Lookup_2': 5.0}
    optimizer._apply_stagnation_recovery()
    assert optimizer.property_scales['Lookup'] == 1.0
    assert optimizer.property_scales['Lookup_2'] > 1.0


def test_recovery_boosts_the_largest_contributor_if_no_property_has_a_quarter_of_the_error():
    # five properties that did not improve. The first has 22% of the error and the others 19.5% each.
    errors = [0.22, 0.195, 0.195, 0.195, 0.195]
    optimizer = stagnant_optimizer(errors, tolerances=[0.1] * 5)
    optimizer._stagnation_start_errors = dict(zip(optimizer._property_names, errors))
    optimizer._apply_stagnation_recovery()
    # this boost used to be decided after the boosts were applied, so nothing was boosted
    assert optimizer.property_scales == {'Lookup': 2.0, 'Lookup_2': 1.0, 'Lookup_3': 1.0, 'Lookup_4': 1.0, 'Lookup_5': 1.0}


@pytest.mark.parametrize('errors', [[5.0, 3.0, 1.5], [9.0, 0.5, 2.0], [2.0, 2.0, 30.0]])
def test_recovery_does_not_depend_on_the_units_of_a_property(errors):
    def recover(units):
        # the first property is measured in other units: its error and its tolerance are both multiplied
        optimizer = stagnant_optimizer([errors[0] * units] + errors[1:], tolerances=[units, 1.0, 1.0])
        optimizer._stagnation_start_errors = dict(zip(optimizer._property_names, [errors[0] * units] + errors[1:]))
        optimizer._apply_stagnation_recovery()
        return optimizer.property_scales, optimizer.norm_boost_factors

    # recovery used to compare raw errors to fixed numbers, so the units changed what was boosted
    assert recover(1024.0) == recover(1.0)
    assert recover(1 / 1024.0) == recover(1.0)


# ---------------------------------------------------------------------------------------------
# the candidates of one iteration
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize('batch', [['AA', 'CC', 'DD'], ['AA', 'DD', 'CC']])
def test_sideways_move_does_not_replace_a_better_candidate_of_the_same_batch(monkeypatch, batch):
    # 'CC' is better than the current sequence ('AA') and 'DD' has the same error as 'AA'
    optimizer = SequenceOptimizer(target_length=2, max_iterations=12, verbose=False, enable_adaptive_scaling=False,
                                  stagnation_threshold=30, enable_error_tolerance=False)
    optimizer.add_property(Lookup, table={'AA': 1.0, 'CC': 0.5, 'DD': 1.0})
    optimizer.set_initial_sequence('AA')
    optimizer._normalization_initialized = True
    # nothing changes for ten iterations, so sideways moves are allowed when the batch is tried
    current = use_candidates(monkeypatch, optimizer, {11: batch})
    assert optimizer.run() == 'CC'
    # 'DD' used to become the current sequence if it came after 'CC'
    assert current[-1] == 'CC'


def test_candidate_that_is_worse_than_the_current_sequence_is_not_accepted_after_a_relaxed_move(monkeypatch):
    # 'RR' improves the property that is not within tolerance and is accepted by the relaxed rule, although its
    # total error (1.2) is higher than that of 'AA' (1.0). 'XX' (1.1) is worse than 'AA' and improves nothing.
    table = {'AA': (1.00, 0.00), 'RR': (0.50, 0.70), 'XX': (1.00, 0.10)}
    optimizer = SequenceOptimizer(target_length=2, max_iterations=17, verbose=False, enable_adaptive_scaling=False,
                                  stagnation_threshold=30, enable_error_tolerance=False)
    optimizer.add_property(Pair, index=0, table=table, tolerance=0.05)
    optimizer.add_property(Pair, index=1, table=table, tolerance=0.05)
    optimizer.set_initial_sequence('AA')
    optimizer._normalization_initialized = True
    current = use_candidates(monkeypatch, optimizer, {16: ['AA', 'RR', 'XX']})
    optimizer.run()
    # 'XX' used to be accepted because it has a lower error than 'RR'
    assert current[-1] == 'RR'


def test_error_of_the_current_sequence_follows_the_scales(monkeypatch):
    optimizer = SequenceOptimizer(target_length=60, verbose=False, max_iterations=120, num_starting_candidates=20, seed=4)
    optimizer.add_property(Hydrophobicity, target_value=3.123456, tolerance=0.001)
    optimizer.add_property(Kappa, target_value=0.3, tolerance=0.02)
    optimizer.add_property(SCD, target_value=-1.0, tolerance=0.1)
    real_generate = optimizer._generate_candidates
    differences = []

    def generate(sequence, iteration, stagnation_counter=0):
        # the candidates of this iteration are compared to best_error
        current_error, _ = optimizer._evaluate_sequence(optimizer.best_sequence)
        differences.append(abs(current_error - optimizer.best_error))
        return real_generate(sequence, iteration, stagnation_counter)

    monkeypatch.setattr(optimizer, '_generate_candidates', generate)
    optimizer.run()
    # the scales changed during the run, and best_error used to keep the value from before the change
    assert len(set(optimizer.property_scales.values())) > 1
    assert max(differences) == 0.0


def test_property_with_a_rising_error_gets_a_higher_scale_than_one_with_a_falling_error():
    optimizer = SequenceOptimizer(target_length=50, verbose=False)
    optimizer.add_property(FCR, target_value=0.3)
    optimizer.add_property(Hydrophobicity, target_value=3.0)
    # both properties have the same error now. The error of FCR went down to it and that of hydropathy went up.
    optimizer.property_improvements['FCR'] = deque([0.46 + 0.02 * i for i in range(19, 0, -1)], maxlen=20)
    optimizer.property_improvements['Hydrophobicity'] = deque([0.46 - 0.02 * i for i in range(19, 0, -1)], maxlen=20)
    info = {name: dict(normalized_error=0.46, weighted_error=0.46, effective_weighted_error=0.46) for name in ('FCR', 'Hydrophobicity')}
    optimizer._update_property_scaling(info)
    # this used to be the other way around
    assert optimizer.property_scales['Hydrophobicity'] > optimizer.property_scales['FCR']


# ---------------------------------------------------------------------------------------------
# mutations with limits on the composition
# ---------------------------------------------------------------------------------------------

def test_constrained_mutations_choose_every_position_equally_often():
    # one W, one C, a few K and E, and many S and G
    sequence = 'W' + 'C' + 'K' * 5 + 'E' * 5 + 'S' * 44 + 'G' * 44
    optimizer = SequenceOptimizer(target_length=100, verbose=False, seed=1,
                                  aa_fraction_ranges={'W': (0.0, 0.05), 'C': (0.0, 0.05), 'P': (0.0, 0.1), 'DE': (0.0, 0.3)})
    mutated = Counter()
    num_mutations = 5000
    for _ in range(num_mutations):
        mutant = optimizer._constrained_point_mutation(sequence)
        changed = [i for i in range(100) if mutant[i] != sequence[i]]
        assert len(changed) == 1
        mutated[sequence[changed[0]]] += 1
    # Every position should be mutated in 1% of the mutations. The position with the only W
    # used to be mutated in about 16% of them, and each position with an S in less than 0.4%.
    for residue in 'WCKESG':
        per_position = mutated[residue] / num_mutations / sequence.count(residue)
        assert 0.005 < per_position < 0.02, residue


def test_constrained_mutations_still_keep_the_composition_limits():
    ranges = {'W': 0.02, 'C': 0.0, 'G': (0.1, 0.2), 'DE': (0.1, 0.3)}
    optimizer = SequenceOptimizer(target_length=50, verbose=False, seed=3, aa_fraction_ranges=ranges)
    sequence = optimizer._build_constrained_random_sequence(50)
    for _ in range(300):
        sequence = optimizer._constrained_multi_mutations(sequence, 3)
        assert sequence.count('W') == 1
        assert sequence.count('C') == 0
        assert 5 <= sequence.count('G') <= 10
        assert 5 <= sequence.count('D') + sequence.count('E') <= 15
