"""Coverage for bugs that were fixed in the SequenceOptimizer and in the properties that it optimizes."""

import logging

import numpy as np
import pytest
import sparrow

from goose.backend import optimizer_properties
from goose.backend.optimizer_properties import (
    FCR, NCPR, SCD, SHD, AminoAcidFractions, ChemicalFingerprint, Complexity, ComputeIWD, CustomProperty,
    EndToEndDistance, FDMeanSurfaceEpsilon, FDSurfaceEpsilon, FDSurfacePatchInteractions, FractionDisorder,
    Hydrophobicity, Kappa, MatchArbitraryMatrix, MatchingResidues, MatchIntermap, MatchSelfIntermap,
    MatchSequenceDisorder, MeanEpsilonWithTarget, MeanSelfEpsilon, ModifyAttractiveValues,
    ModifyMatrixValues, ModifyRepulsiveValues, RadiusOfGyration,
)
from goose.backend.optimizer_tools import MatrixManipulation, VectorManipulation
from goose.optimize import SequenceOptimizer


SEQUENCE = 'MSEDKQRTYHLNVAIGPKWFSDEEKRKSGSNQTPQGSDEERKKSGSTPQN'
OTHER_SEQUENCE = 'GSGSKEKEGSGSRDRDGSGSQNQNGSGSAPAPGSGSKEKEGSGSRDRDGS'


class Mpipi_frontend:
    """Stands in for the FINCHES model. Only the IMC_object of the model is used by the folded domain properties."""
    IMC_object = object()


class StandInFoldedDomain:
    """Stands in for a FINCHES FoldedDomain. Every value only depends on the residues in the sequence."""

    def calculate_mean_surface_epsilon(self, sequence, imc_object):
        return float(sequence.count('E') - sequence.count('K'))

    def calculate_surface_epsilon(self, sequence, imc_object):
        # the third value for each surface residue is the epsilon value
        return {0: (0, 0, -1.0 * sequence.count('K')), 1: (0, 0, 2.0 * sequence.count('E')), 2: (0, 0, 0.0)}

    def calculate_idr_surface_patch_interactions(self, sequence, imc_object, idr_tile_size, patch_radius):
        return None, np.array([[-1.0 * sequence.count('K'), 2.0 * sequence.count('E'), 0.0]])


def folded_domain_kwargs():
    return {'folded_domain': StandInFoldedDomain(), 'preloaded_model': Mpipi_frontend()}


class ListHandler(logging.Handler):
    """Keeps the messages that the optimizer logs."""

    def __init__(self):
        super().__init__()
        self.messages = []

    def emit(self, record):
        self.messages.append(record.getMessage())


# ---------------------------------------------------------------------------------------------
# constraint types of properties that compare a sequence to a target
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize(('constraint_type', 'expected_error'), [('exact', 0.15), ('minimum', 0.1), ('maximum', 0.05)])
def test_match_sequence_disorder_applies_the_constraint_type_once(monkeypatch, constraint_type, expected_error):
    # compared to the target, the sequence is 0.4 too low at one position and 0.2 too high at another.
    disorder = {'AAAA': np.array([0.5, 0.5, 0.5, 0.5]), 'GGGG': np.array([0.1, 0.7, 0.5, 0.5])}
    monkeypatch.setattr(optimizer_properties.meta, 'predict_disorder', lambda sequence, device: disorder[sequence])
    prop = MatchSequenceDisorder('AAAA', constraint_type=constraint_type)
    raw_value, error = prop.calculate(sparrow.Protein('GGGG'))
    assert raw_value == pytest.approx(expected_error)
    # the constraint type was already used to get the raw value. It used to be applied
    # again, which made the error 0 for every sequence if the constraint type was minimum.
    assert error == pytest.approx(expected_error)
    # a sequence that has the disorder of the target has no error
    assert prop.calculate(sparrow.Protein('AAAA')) == (0.0, 0.0)


def test_match_sequence_disorder_minimum_has_an_error_for_a_less_disordered_sequence():
    disordered = 'GSGSEGSKGSPGSEGSKGSQGSEGSKGSPGSEGSKGSQGSEGSKGSPGSE'
    ordered = 'LIVWFLIVAFLIVWCLIVAFLIVWFLIVAFLIVWCLIVAFLIVWFLIVAF'
    prop = MatchSequenceDisorder(disordered, constraint_type='minimum')
    assert prop.calculate(sparrow.Protein(ordered))[1] > 0.1
    # more disorder than the target is not penalized by a minimum
    assert MatchSequenceDisorder(ordered, constraint_type='minimum').calculate(sparrow.Protein(disordered))[1] == 0.0


DIFFERENCE_PROPERTIES = [
    (MatchSelfIntermap, lambda **kwargs: MatchSelfIntermap(SEQUENCE, **kwargs)),
    (MatchIntermap, lambda **kwargs: MatchIntermap(SEQUENCE, OTHER_SEQUENCE, **kwargs)),
    (ModifyAttractiveValues, lambda **kwargs: ModifyAttractiveValues(SEQUENCE, OTHER_SEQUENCE, 2.0, **kwargs)),
    (ModifyRepulsiveValues, lambda **kwargs: ModifyRepulsiveValues(SEQUENCE, OTHER_SEQUENCE, 2.0, **kwargs)),
    (ModifyMatrixValues, lambda **kwargs: ModifyMatrixValues(SEQUENCE, OTHER_SEQUENCE, 2.0, 0.5, **kwargs)),
    (MatchArbitraryMatrix, lambda **kwargs: MatchArbitraryMatrix(np.zeros((3, 3)), **kwargs)),
    (ChemicalFingerprint, lambda **kwargs: ChemicalFingerprint(SEQUENCE, **kwargs)),
    (FDSurfaceEpsilon, lambda **kwargs: FDSurfaceEpsilon(SEQUENCE, **folded_domain_kwargs(), **kwargs)),
    (FDSurfacePatchInteractions, lambda **kwargs: FDSurfacePatchInteractions(SEQUENCE, **folded_domain_kwargs(), **kwargs)),
]


@pytest.mark.parametrize(('property_class', 'make_property'), DIFFERENCE_PROPERTIES)
def test_minimum_that_is_always_met_is_not_allowed(property_class, make_property):
    # these properties return a difference from their target, which is never below their target value of 0.
    with pytest.raises(ValueError, match=f"constraint_type='minimum' can not be used with {property_class.__name__}"):
        make_property(constraint_type='minimum')
    # the other constraint types can be used
    assert make_property(constraint_type='exact').target_value == 0
    assert make_property(constraint_type='maximum').target_value == 0


@pytest.mark.parametrize(('constraint_type', 'difference', 'expected_error'), [
    ('exact', 1.5, 0.5), ('exact', 3.0, 1.0),
    ('maximum', 1.5, 0.0), ('maximum', 3.0, 1.0),
    ('minimum', 1.5, 0.5), ('minimum', 3.0, 0.0),
])
def test_difference_from_a_target_uses_the_constraint_type_and_target_value(monkeypatch, constraint_type, difference, expected_error):
    # a target value above 0 with a minimum or maximum says how different the sequence has to be, or can be.
    prop = ChemicalFingerprint(SEQUENCE, target_value=2.0, constraint_type=constraint_type)
    monkeypatch.setattr(prop, 'calculate_raw_value', lambda protein: difference)
    assert prop.calculate(sparrow.Protein(SEQUENCE)) == (difference, pytest.approx(expected_error))


# ---------------------------------------------------------------------------------------------
# attractive and repulsive multipliers
# ---------------------------------------------------------------------------------------------

def test_negative_attractive_multiplier_is_not_multiplied_by_the_repulsive_multiplier():
    matrix = np.array([[-1.0, 2.0, 0.0]])
    multiplied = MatrixManipulation.multiply_attractive_and_repulsive_values(matrix, -1, 3)
    # the attractive value used to end up as 3 (-1 * -1 * 3)
    assert multiplied.tolist() == [[1.0, 6.0, 0.0]]
    # the matrix that was passed in is not changed
    assert matrix.tolist() == [[-1.0, 2.0, 0.0]]
    assert VectorManipulation.multiply_attractive_and_repulsive_force([-1.0, 2.0, 0.0], -1, 3) == [1.0, 6.0, 0.0]


@pytest.mark.parametrize(('attractive', 'repulsive'), [(1, 1), (2, 0.5), (0.5, 3), (3, 1), (1, 0.25)])
def test_multipliers_that_are_not_negative_work_as_before(attractive, repulsive):
    matrix = np.array([[-1.5, 2.0, 0.0], [0.25, -0.5, 4.0]])
    one_after_the_other = MatrixManipulation.multiply_values_of_matrix(
        MatrixManipulation.multiply_values_of_matrix(matrix, attractive, only_negative=True), repulsive, only_positive=True)
    assert np.array_equal(MatrixManipulation.multiply_attractive_and_repulsive_values(matrix, attractive, repulsive), one_after_the_other)
    vector = [-1.5, 2.0, 0.0, 0.25, -0.5, 4.0]
    one_after_the_other = VectorManipulation.multiply_repulsive_force(VectorManipulation.multiply_attractive_force(vector, attractive), repulsive)
    assert VectorManipulation.multiply_attractive_and_repulsive_force(vector, attractive, repulsive) == one_after_the_other


def test_multiply_force_functions_can_be_used_from_an_instance():
    assert VectorManipulation().multiply_attractive_force([-1.0, 2.0], 2) == [-2.0, 2.0]
    assert VectorManipulation().multiply_repulsive_force([-1.0, 2.0], 2) == [-1.0, 4.0]
    with pytest.raises(TypeError, match='Factor must be a numerical value'):
        VectorManipulation.multiply_attractive_and_repulsive_force([-1.0, 2.0], '2', 2)


def test_modify_matrix_values_with_a_negative_attractive_multiplier():
    prop = ModifyMatrixValues(SEQUENCE, OTHER_SEQUENCE, repulsive_multiplier=3, attractive_multiplier=-1)
    assert prop._manipulate_matrix(np.array([[-1.0, 2.0]])).tolist() == [[1.0, 6.0]]


def test_folded_domain_properties_with_a_negative_attractive_multiplier():
    # the stand in folded domain gives -1 for each K and 2 for each E in the sequence
    prop = FDSurfaceEpsilon('KE', attractive_multiplier=-1, repulsive_multiplier=3, **folded_domain_kwargs())
    assert prop._initialize_target_epsilon() == [1.0, 6.0, 0.0]
    prop = FDSurfacePatchInteractions('KE', attractive_multiplier=-1, repulsive_multiplier=3,
                                      idr_tile_size=1, **folded_domain_kwargs())
    prop._set_sequence_length_hint(3)
    assert prop._initialize_target_epsilon().tolist() == [[1.0, 6.0, 0.0]]


# ---------------------------------------------------------------------------------------------
# making properties
# ---------------------------------------------------------------------------------------------

def test_folded_domain_mean_surface_epsilon_target_can_come_from_a_sequence():
    # this used to raise an AttributeError, because the target was calculated before the folded domain was stored.
    prop = FDMeanSurfaceEpsilon(sequence='KKEEE', **folded_domain_kwargs())
    assert prop.target_value == 1.0
    assert prop.calculate(sparrow.Protein('KKKE')) == (-2.0, 3.0)
    # a target value can still be given
    assert FDMeanSurfaceEpsilon(target_value=0.5, **folded_domain_kwargs()).target_value == 0.5


def make_all_properties():
    """One of every property class, made in a way that does not load a model or predict anything."""
    class NumberOfAlanines(CustomProperty):
        def calculate_raw_value(self, protein):
            return float(protein.sequence.count('A'))

    return [
        Hydrophobicity(target_value=3.0),
        FCR(target_sequence=SEQUENCE),
        NCPR(calculate_as_linear_profile=True, target_sequence=SEQUENCE, window_size=7, end_mode='zeros'),
        Hydrophobicity(calculate_as_linear_profile=True, target_profile=np.array([1.0, 2.0, 3.0]), end_mode='clip'),
        Kappa(target_value=0.2, constraint_type='maximum', weight=2.0),
        SCD(target_value=1.0),
        SHD(target_value=5.0),
        Complexity(target_value=2.5),
        RadiusOfGyration(target_value=30.0),
        EndToEndDistance(target_value=60.0),
        ComputeIWD('ST', target_value=0.5),
        AminoAcidFractions({'A': 0.1, 'G': 0.2}),
        FractionDisorder(target_value=0.9, disorder_cutoff=0.4, constraint_type='minimum'),
        MatchSequenceDisorder(SEQUENCE, constraint_type='minimum'),
        MatchingResidues(SEQUENCE, 0.5, input_fraction=True),
        MeanSelfEpsilon(target_value=-0.5),
        MeanEpsilonWithTarget(SEQUENCE, target_value=-0.2, model='calvados'),
        ChemicalFingerprint(SEQUENCE, window_size=11),
        MatchSelfIntermap(SEQUENCE, inverse=True),
        MatchIntermap(SEQUENCE, OTHER_SEQUENCE, window_size=9),
        ModifyAttractiveValues(SEQUENCE, OTHER_SEQUENCE, 2.0),
        ModifyRepulsiveValues(SEQUENCE, OTHER_SEQUENCE, 0.5),
        ModifyMatrixValues(SEQUENCE, OTHER_SEQUENCE, 1.5, 0.5, allow_matrix_resizing=False),
        MatchArbitraryMatrix(np.arange(9.0).reshape(3, 3), target_sequence=OTHER_SEQUENCE),
        FDMeanSurfaceEpsilon(sequence='KKEEE', **folded_domain_kwargs()),
        FDSurfaceEpsilon('KKEEE', attractive_multiplier=2, **folded_domain_kwargs()),
        FDSurfacePatchInteractions('KKEEE', repulsive_multiplier=2, idr_tile_size=3, **folded_domain_kwargs()),
        NumberOfAlanines(target_value=4.0, constraint_type='maximum'),
    ]


def assert_same_init_args(args, other_args):
    assert args.keys() == other_args.keys()
    for name, value in args.items():
        if isinstance(value, np.ndarray):
            assert np.array_equal(value, other_args[name]), name
        else:
            assert value == other_args[name], name


@pytest.mark.parametrize('prop', make_all_properties(), ids=lambda prop: prop.__class__.__name__)
def test_property_can_be_made_again_from_its_init_args(prop):
    args = prop.get_init_args()
    remade = prop.__class__.from_init_args(args)
    assert type(remade) is type(prop)
    assert_same_init_args(remade.get_init_args(), args)
    assert remade.target_value == prop.target_value
    assert remade.weight == prop.weight
    assert remade.constraint_type == prop.constraint_type


def test_init_args_do_not_include_a_target_value_that_came_from_the_target_sequence():
    prop = FCR(target_sequence=SEQUENCE)
    args = prop.get_init_args()
    # FCR can not be given a target value and a target sequence together
    assert args['target_value'] is None
    assert args['target_sequence'] == SEQUENCE
    assert prop.target_value == sparrow.Protein(SEQUENCE).FCR
    # a target value that was given is included
    assert FCR(target_value=0.25).get_init_args()['target_value'] == 0.25


def test_matching_residues_target_can_not_be_shorter_than_the_sequence():
    prop = MatchingResidues(target_sequence='GSGSKE', target_value=3)
    with pytest.raises(ValueError, match='The target_sequence must be at least as long as the sequence being optimized'):
        prop.calculate(sparrow.Protein('GSGSKEKE'))
    # a target that is as long as the sequence is compared position by position
    prop = MatchingResidues(target_sequence='GSGAKEKA', target_value=3)
    assert prop.calculate(sparrow.Protein('GSGSKEKE')) == (6, 3.0)


# ---------------------------------------------------------------------------------------------
# linear profiles
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize(('end_mode', 'expected_length'), [('extend', 20), ('zeros', 20), ('clip', 16)])
def test_target_profile_that_was_passed_in_is_resized(end_mode, expected_length):
    # this used to fail unless the profile already had the right length
    optimizer = SequenceOptimizer(target_length=20, verbose=False)
    optimizer.add_property(Hydrophobicity, calculate_as_linear_profile=True, target_profile=[1.0, 2.0, 3.0, 4.0],
                           end_mode=end_mode, window_size=5)
    error, info = optimizer._evaluate_sequence('GSGSKEKEGSGSRDRDGSGS')
    prop = optimizer.properties[0]
    assert isinstance(prop.target_profile, np.ndarray)
    assert len(prop.target_profile) == expected_length
    # the profile goes from the first value to the last value that was passed in
    assert prop.target_profile[0] == 1.0
    assert prop.target_profile[-1] == 4.0
    assert np.all(np.diff(prop.target_profile) >= 0)
    assert np.isfinite(error) and error > 0


def test_target_profile_with_the_right_length_is_not_changed():
    profile = [0.1 * i for i in range(20)]
    optimizer = SequenceOptimizer(target_length=20, verbose=False)
    optimizer.add_property(Hydrophobicity, calculate_as_linear_profile=True, target_profile=profile)
    optimizer._evaluate_sequence('GSGSKEKEGSGSRDRDGSGS')
    assert optimizer.properties[0].target_profile.tolist() == profile


# ---------------------------------------------------------------------------------------------
# amino acid fraction ranges
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize(('length', 'fraction', 'expected'), [
    (100, 0.07, (7, 7)),         # 0.07 * 100 is 7.000000000000001, which used to give 7 to 8
    (100, 0.29, (29, 29)),       # 0.29 * 100 is 28.999999999999996, which used to give 28 to 29
    (100, 0.1, (10, 10)),
    (50, 0.05, (2, 3)),          # 2.5 residues, so the tightest window around it is used
    (50, (0.05, 0.15), (3, 7)),  # 2.5 to 7.5 residues. This used to give 2 to 8, which is outside of the range
    (100, (0.05, 0.15), (5, 15)),
    (30, (0.1, 0.2), (3, 6)),
    (10, (0.11, 0.19), (1, 2)),  # no number of residues is inside of the range
    (20, (0.0, 0.05), (0, 1)),
    (20, (0.96, 1.0), (20, 20)),
])
def test_aa_fraction_ranges_are_converted_to_counts_inside_of_the_range(length, fraction, expected):
    optimizer = SequenceOptimizer(target_length=length, verbose=False, aa_fraction_ranges={'A': fraction, 'WFY': fraction})
    assert optimizer._aa_count_bounds['A'] == expected
    assert (('W', 'F', 'Y'), expected[0], expected[1]) in optimizer._aa_group_bounds


def test_sequences_stay_inside_of_an_aa_fraction_range():
    optimizer = SequenceOptimizer(target_length=50, verbose=False, max_iterations=40, num_starting_candidates=20,
                                  seed=4, aa_fraction_ranges={'A': (0.05, 0.15), 'ST': (0.05, 0.15)})
    optimizer.add_property(Hydrophobicity, target_value=4.5)
    sequence = optimizer.run()
    assert 0.05 <= sequence.count('A') / 50 <= 0.15
    assert 0.05 <= (sequence.count('S') + sequence.count('T')) / 50 <= 0.15


# ---------------------------------------------------------------------------------------------
# optimizer settings
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize(('kwargs', 'message'), [
    ({'num_candidates': 1}, 'num_candidates must be at least 2, got 1'),
    ({'num_candidates': 0}, 'num_candidates must be at least 2, got 0'),
    ({'shuffle_frequency': 0}, 'shuffle_frequency must be at least 1, got 0'),
    ({'mutation_ratio': 0}, 'mutation_ratio must be at least 1, got 0'),
])
def test_settings_that_can_not_work_are_not_allowed(kwargs, message):
    with pytest.raises(ValueError, match=message):
        SequenceOptimizer(target_length=50, verbose=False, **kwargs)


def test_smallest_settings_that_work_are_allowed():
    optimizer = SequenceOptimizer(target_length=30, verbose=False, num_candidates=2, shuffle_frequency=1,
                                  mutation_ratio=1, max_iterations=10, num_starting_candidates=5, seed=1)
    optimizer.add_property(FCR, target_value=0.3)
    assert len(optimizer.run()) == 30


@pytest.mark.parametrize('num_candidates', [2, 3, 4, 5, 8])
def test_shuffle_iterations_have_a_shuffled_candidate(num_candidates):
    # with 2 or 3 candidates, there used to be no shuffled candidate at all
    optimizer = SequenceOptimizer(target_length=50, verbose=False, num_candidates=num_candidates, shuffle_frequency=10, seed=1)
    # the candidate that swaps two positions comes after the num_candidates candidates that are looked at here
    candidates = optimizer._generate_candidates(SEQUENCE, 10)[:num_candidates]
    assert len(candidates) == num_candidates
    assert candidates[0] == SEQUENCE
    # the shuffled candidates are added last. They have the residues of the sequence in a different order.
    assert candidates[-1] != SEQUENCE
    assert sorted(candidates[-1]) == sorted(SEQUENCE)
    # other iterations do not shuffle
    assert all(sorted(candidate) != sorted(SEQUENCE) for candidate in optimizer._generate_candidates(SEQUENCE, 11)[1:num_candidates])


def test_sequences_that_are_not_longer_than_the_shuffle_window_are_shuffled():
    # the window is 15 residues by default. A shuffle within a window used to return a sequence
    # of 15 residues or less unchanged, which was 60% of the shuffles.
    sequence = 'ACDEFGHIKLMNPQR'
    optimizer = SequenceOptimizer(target_length=len(sequence), verbose=False, shuffle_frequency=1, seed=3)
    for iteration in range(1, 31):
        # the last of the num_candidates candidates (the candidate that swaps two positions comes after it)
        shuffled = optimizer._generate_candidates(sequence, iteration)[optimizer.num_candidates - 1]
        assert shuffled != sequence
        assert sorted(shuffled) == sorted(sequence)


def test_improvement_trend_threshold_decides_which_properties_are_not_improving():
    def stagnation_recovery(improvement, **kwargs):
        optimizer = SequenceOptimizer(target_length=len(SEQUENCE), verbose=False, **kwargs)
        optimizer.add_property(FCR, target_value=sparrow.Protein(SEQUENCE).FCR + 0.1, tolerance=0.01)
        optimizer.add_property(NCPR, target_value=sparrow.Protein(SEQUENCE).NCPR + 0.1, tolerance=0.01)
        optimizer._normalization_initialized = True
        optimizer.best_sequence = SEQUENCE
        # how much larger the error of both properties was when the optimizer last improved
        errors = {name: info['raw_error'] for name, info in optimizer._get_best_sequence_property_info().items()}
        optimizer._stagnation_start_errors = {name: error * (1 + improvement) for name, error in errors.items()}
        optimizer._apply_stagnation_recovery()
        return optimizer.property_scales

    # a property whose error did not change is not improving, so it is boosted
    assert stagnation_recovery(improvement=0.0) == {'FCR': 2.0, 'NCPR': 2.0}
    # The errors went down by 1% over the 25 iterations that the optimizer was stagnant for, which is
    # 0.04% per iteration. By default, less than 0.01% per iteration counts as not improving.
    assert stagnation_recovery(improvement=0.01) == {'FCR': 1.0, 'NCPR': 1.0}
    # the properties are boosted if the threshold is changed so that they count as not improving
    assert stagnation_recovery(improvement=0.01, improvement_trend_threshold=-0.001) == {'FCR': 2.0, 'NCPR': 2.0}


# ---------------------------------------------------------------------------------------------
# adding properties
# ---------------------------------------------------------------------------------------------

class OnlyOnce(CustomProperty):
    """A property that can only be added to an optimizer once."""
    multi_target = False

    def calculate_raw_value(self, protein):
        return float(protein.sequence.count('A'))


def test_property_that_can_only_be_added_once_is_not_kept_if_it_is_added_again():
    optimizer = SequenceOptimizer(target_length=20, verbose=False, max_iterations=5, num_starting_candidates=5)
    optimizer.add_property(OnlyOnce, target_value=2.0)
    with pytest.raises(ValueError, match='Property OnlyOnce already added'):
        optimizer.add_property(OnlyOnce, target_value=5.0)
    # the second property used to stay in the list of properties, which made the optimizer fail when it ran
    assert len(optimizer.properties) == 1
    assert optimizer._property_names == ['OnlyOnce']
    assert len(optimizer.run()) == 20


def test_same_property_can_be_added_as_a_minimum_and_a_maximum():
    optimizer = SequenceOptimizer(target_length=50, verbose=False, max_iterations=300, seed=1)
    optimizer.add_property(FCR, target_value=0.2, constraint_type='minimum')
    optimizer.add_property(FCR, target_value=0.3, constraint_type='maximum')
    assert optimizer._property_names == ['FCR', 'FCR_2']
    assert 0.2 <= sparrow.Protein(optimizer.run()).FCR <= 0.3


# ---------------------------------------------------------------------------------------------
# running the optimizer
# ---------------------------------------------------------------------------------------------

def make_optimizer(**kwargs):
    """An optimizer that uses every iteration (the hydropathy target is never matched exactly)."""
    settings = {'target_length': 50, 'verbose': False, 'max_iterations': 40, 'num_starting_candidates': 20, 'seed': 5}
    settings.update(kwargs)
    optimizer = SequenceOptimizer(**settings)
    optimizer.add_property(Hydrophobicity, target_value=3.123456)
    optimizer.add_property(FCR, target_value=0.3)
    optimizer.add_property(NCPR, target_value=0.1)
    return optimizer


def test_second_run_starts_from_a_clean_state():
    optimizer = make_optimizer()
    optimizer.run()
    assert optimizer.iteration == 40
    random_state = optimizer._rng.getstate()
    second_sequence = optimizer.run()
    # the iterations of the first run used to be counted in the second run too
    assert optimizer.iteration == 40
    assert len(optimizer.best_error_history) == 41

    # The second run is the same as the first run of a new optimizer that draws the same random
    # numbers, so nothing from the first run (scales, normalization, histories) is left over.
    new_optimizer = make_optimizer()
    new_optimizer._rng.setstate(random_state)
    assert new_optimizer.run() == second_sequence
    assert new_optimizer.property_scales == optimizer.property_scales
    assert new_optimizer.normalization_factors == optimizer.normalization_factors
    assert list(new_optimizer.best_raw_error_history) == list(optimizer.best_raw_error_history)
    assert new_optimizer.best_error == optimizer.best_error


def test_second_run_keeps_normalization_factors_that_were_not_calculated_by_run():
    optimizer = make_optimizer(max_iterations=10)
    factors = {'Hydrophobicity': 0.5, 'FCR': 2.0, 'NCPR': 4.0}
    optimizer.normalization_factors = dict(factors)
    optimizer._normalization_initialized = True
    optimizer.run()
    assert optimizer.normalization_factors == factors
    optimizer.run()
    assert optimizer.normalization_factors == factors


def test_convergence_with_debugging_on_and_verbose_off():
    # this used to raise an UnboundLocalError when the optimizer converged
    optimizer = SequenceOptimizer(target_length=30, verbose=False, debugging=True, max_iterations=300, seed=2,
                                  num_starting_candidates=20, enable_early_convergence=True, convergence_window=5,
                                  convergence_patience=2, enable_error_tolerance=False)
    optimizer.add_property(FCR, target_value=0.3)
    sequence = optimizer.run()
    assert optimizer.iteration < 300
    assert sparrow.Protein(sequence).FCR == pytest.approx(0.3)


def test_number_of_iterations_that_is_reported():
    optimizer = make_optimizer(verbose=True, max_iterations=7)
    handler = ListHandler()
    optimizer.logger.addHandler(handler)
    optimizer.run()
    assert optimizer.iteration == 7
    # this used to report one iteration more than the number that were done
    assert '   Total iterations: 7' in handler.messages
