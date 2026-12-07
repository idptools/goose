"""Regression coverage for shared disorder checks, batched class variants, multiple variants,
and hydropathy targets that can not be reached."""

import random

import numpy as np
import pytest
from sparrow.protein import Protein

from goose import create
from goose.backend import parameters
from goose.backend_property_calculation.calculate_properties_batch import (
    calculate_hydropathy_batch,
    matrices_to_sequences,
    sequences_to_matrices,
)
from goose.backend_variant_generation import helper_functions, variant_sequence_generation as vsg
from goose.backend_variant_generation.variant_generator import VariantGenerator
from goose.data.defined_aa_classes import aa_classes_by_aa, aas_to_class_nums
from goose.goose_exceptions import GooseFail, GooseInputError


SEQUENCE = 'MSEDKQRTYHLNVAIGPKWFSDEEKRKSGSNQTPQGSDEERKKSGSTPQNGSEEDKRKSGS'
BALANCED = 'WVIWGGEKIVLQLVGGDERRLLFF'
CLASS_ORDER = 'constant_properties_and_class_by_order'
# G can not be changed within its class, so only changing every G to I gets the highest hydropathy (3.14).
CHARGED = 'KEKEKEKEKEGGGG'


def record_predictions(monkeypatch, score=lambda sequence: 0.9):
    calls = []

    def predict(sequences, *, version, device):
        calls.append(list(sequences))
        return [(seq, np.full(len(seq), score(seq))) for seq in sequences]

    monkeypatch.setattr(helper_functions.meta, 'predict_disorder', predict)
    return calls


def class_order(sequence):
    return [aas_to_class_nums[aa] for aa in sequence]


def test_original_disorder_is_predicted_once_with_the_first_candidate(monkeypatch):
    first, second, third = 'G' + SEQUENCE[1:], 'A' + SEQUENCE[1:], 'S' + SEQUENCE[1:]
    candidates = iter([first, second, third])
    scores = {SEQUENCE: 0.3, first: 0.2, second: 0.25, third: 0.4}
    calls = record_predictions(monkeypatch, scores.get)
    monkeypatch.setattr(vsg, 'constant_properties_and_class_sequence', lambda *a, **kw: next(candidates))
    assert create.variant(SEQUENCE, 'constant_properties_and_class', num_attempts=3) == third
    assert calls == [[SEQUENCE, first], [second], [third]]


def test_strict_disorder_does_not_predict_the_original(monkeypatch):
    calls = record_predictions(monkeypatch)
    create.variant(SEQUENCE, 'shuffle_specific_regions', shuffle_regions=[(0, 30)], strict_disorder=True)
    assert [len(call) for call in calls] == [10]


def test_disorder_check_without_sequences_makes_no_prediction(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail('Nothing should be predicted when there are no sequences to check.')

    monkeypatch.setattr(helper_functions.meta, 'predict_disorder', unexpected)
    assert helper_functions.check_variant_disorder_vectorized(SEQUENCE, []) is None


def test_vectorized_class_change_uses_every_option_in_the_class_table(monkeypatch):
    monkeypatch.setattr(np.random, 'random', np.random.RandomState(7).random)
    seq_array = sequences_to_matrices([SEQUENCE])[0]
    variants = matrices_to_sequences(helper_functions.change_all_residues_within_class_vectorized(seq_array, 200))
    for position, residue in enumerate(SEQUENCE):
        assert {variant[position] for variant in variants} == set(aa_classes_by_aa[residue])


def test_hydropathy_weight_centers_class_changes_on_the_target(monkeypatch):
    monkeypatch.setattr(np.random, 'random', np.random.RandomState(7).random)
    seq_array = sequences_to_matrices([SEQUENCE])[0]
    target = Protein(SEQUENCE).hydrophobicity
    change = helper_functions.change_all_residues_within_class_vectorized
    # Without a weight the changed sequences are less hydrophobic than the original.
    assert np.mean(calculate_hydropathy_batch(change(seq_array, 2000))) < target - 0.1
    weight = helper_functions.get_class_change_hydropathy_weight(seq_array, target)
    assert np.mean(calculate_hydropathy_batch(change(seq_array, 2000, weight))) == pytest.approx(target, abs=0.02)


@pytest.mark.parametrize('tolerance', [parameters.MAXIMUM_HYDRO_ERROR, 0.01])
def test_class_by_order_changes_every_residue_that_can_change(monkeypatch, tolerance):
    record_predictions(monkeypatch)
    variant = create.variant(SEQUENCE, CLASS_ORDER, hydropathy_tolerance=tolerance)
    assert class_order(variant) == class_order(SEQUENCE)
    assert all(new != old for new, old in zip(variant, SEQUENCE) if aa_classes_by_aa[old] != [old])
    assert abs(Protein(variant).hydrophobicity - Protein(SEQUENCE).hydrophobicity) <= tolerance


def test_class_by_order_keeps_original_residues_when_it_has_to(monkeypatch):
    record_predictions(monkeypatch)
    # K can only become R and E can only become D, which lowers the hydropathy.
    sequence = 'KEKEEKKEKEGSGS' * 3
    assert vsg.constant_properties_and_class_by_order_sequences(sequence, 4) == []
    variant = create.variant(sequence, CLASS_ORDER)
    assert class_order(variant) == class_order(sequence)
    assert abs(Protein(variant).hydrophobicity - Protein(sequence).hydrophobicity) <= parameters.MAXIMUM_HYDRO_ERROR


def test_multiple_variants_are_checked_for_disorder_together(monkeypatch):
    calls = record_predictions(monkeypatch)
    variants = create.variant(SEQUENCE, CLASS_ORDER, num_variants=20)
    assert len(variants) == len(set(variants)) == 20
    assert all(class_order(variant) == class_order(SEQUENCE) for variant in variants)
    # One call with the original sequence and 32 candidates (the most checked in one call).
    assert [len(call) for call in calls] == [33]
    assert calls[0][0] == SEQUENCE


def test_multiple_variants_work_for_one_candidate_per_attempt(monkeypatch):
    calls = record_predictions(monkeypatch)
    variants = create.variant(SEQUENCE, 'constant_properties_and_class', num_variants=5)
    assert len(variants) == len(set(variants)) == 5
    assert all(sorted(class_order(variant)) == sorted(class_order(SEQUENCE)) for variant in variants)
    assert sum(call.count(SEQUENCE) for call in calls) == 1
    assert len(calls) < 5


def test_kappa_variants_are_not_shuffled_while_waiting_for_the_disorder_check(monkeypatch):
    record_predictions(monkeypatch)
    inputs = []

    def change_kappa(input_sequence, **kwargs):
        inputs.append(input_sequence)
        return SEQUENCE[len(inputs):] + SEQUENCE[:len(inputs)]

    monkeypatch.setattr(vsg, 'change_kappa_sequence', change_kappa)
    variants = create.variant(SEQUENCE, 'change_kappa', target_kappa=0.3, num_variants=5)
    assert len(variants) == 5
    assert set(inputs) == {SEQUENCE}


def test_kappa_variant_from_a_shuffled_input_is_compared_to_the_original(monkeypatch):
    inputs = []

    def change_kappa(input_sequence, **kwargs):
        inputs.append(input_sequence)
        return input_sequence[1:] + input_sequence[:1]

    first = SEQUENCE[1:] + SEQUENCE[:1]
    calls = record_predictions(monkeypatch, lambda sequence: 0.2 if sequence == first else 0.9)
    monkeypatch.setattr(vsg, 'change_kappa_sequence', change_kappa)
    variant = create.variant(SEQUENCE, 'change_kappa', target_kappa=0.3)
    # The first sequence is not disordered, so the next one is made from a shuffled input.
    assert inputs[0] == SEQUENCE and inputs[1] != SEQUENCE and sorted(inputs[1]) == sorted(SEQUENCE)
    # It is still compared to the original sequence, which is only predicted once.
    assert calls == [[SEQUENCE, first], [variant]]


def test_kappa_variants_use_a_shuffled_input_after_a_failed_batch(monkeypatch):
    inputs = []

    def change_kappa(input_sequence, **kwargs):
        inputs.append(input_sequence)
        return input_sequence[len(inputs):] + input_sequence[:len(inputs)]

    # Only the original sequence is disordered, so every batch of sequences fails.
    calls = record_predictions(monkeypatch, lambda sequence: 0.9 if sequence == SEQUENCE else 0.2)
    monkeypatch.setattr(vsg, 'change_kappa_sequence', change_kappa)
    with pytest.raises(GooseFail, match='Only generated 0 of the 3 requested variants'):
        create.variant(SEQUENCE, 'change_kappa', target_kappa=0.3, num_variants=3, num_attempts=6)
    # The first three sequences are checked together. After they fail, the input is shuffled.
    assert inputs[:3] == [SEQUENCE] * 3
    assert all(shuffled != SEQUENCE and sorted(shuffled) == sorted(SEQUENCE) for shuffled in inputs[3:])
    assert [len(call) for call in calls] == [4, 3]
    assert sum(call.count(SEQUENCE) for call in calls) == 1


def test_multiple_variants_work_when_some_sequences_are_not_disordered(monkeypatch):
    def disordered(sequence):
        return sum(ord(aa) for aa in sequence) % 2 == 0

    calls = record_predictions(monkeypatch, lambda sequence: 0.9 if sequence == SEQUENCE or disordered(sequence) else 0.2)
    variants = create.variant(SEQUENCE, CLASS_ORDER, num_variants=8)
    assert len(variants) == len(set(variants)) == 8
    assert all(disordered(variant) for variant in variants)
    assert len(calls) < 8


def test_multiple_variants_work_with_strict_disorder(monkeypatch):
    calls = record_predictions(monkeypatch)
    variants = create.variant(SEQUENCE, CLASS_ORDER, num_variants=5, strict_disorder=True)
    assert len(variants) == len(set(variants)) == 5
    assert all(SEQUENCE not in call for call in calls)


def test_multiple_variants_work_when_original_residues_have_to_be_kept(monkeypatch):
    record_predictions(monkeypatch)
    sequence = 'KEKEEKKEKEGSGS' * 3
    variants = create.variant(sequence, CLASS_ORDER, num_variants=3)
    assert len(variants) == len(set(variants)) == 3 and sequence not in variants
    assert all(class_order(variant) == class_order(sequence) for variant in variants)
    assert all(abs(Protein(variant).hydrophobicity - Protein(sequence).hydrophobicity)
               <= parameters.MAXIMUM_HYDRO_ERROR for variant in variants)


def test_too_few_possible_variants_raises_with_the_number_generated(monkeypatch):
    record_predictions(monkeypatch)
    # The region is KE, so the only sequence that differs from the original is one shuffle.
    with pytest.raises(GooseFail, match='Only generated 1 of the 5 requested variants'):
        create.variant('GGGGKEGGGG', 'shuffle_specific_regions', shuffle_regions=[(4, 6)],
                       num_variants=5, num_attempts=5)


def test_multiple_variants_never_include_the_input(monkeypatch):
    record_predictions(monkeypatch)
    # The charge counts already match the target, so the only possible result is the input.
    assert create.variant(BALANCED, 'change_ncpr_constant_class', target_NCPR=0.0) == BALANCED
    with pytest.raises(GooseFail, match='Only generated 0 of the 3 requested variants'):
        create.variant(BALANCED, 'change_ncpr_constant_class', target_NCPR=0.0, num_variants=3)


def test_multiple_variants_stop_when_no_new_sequences_are_made(monkeypatch):
    record_predictions(monkeypatch)
    attempts = []

    def same_sequence(input_sequence, **kwargs):
        attempts.append(input_sequence)
        return SEQUENCE[1:] + SEQUENCE[:1]

    monkeypatch.setattr(vsg, 'change_kappa_sequence', same_sequence)
    with pytest.raises(GooseFail, match='Only generated 1 of the 10 requested variants'):
        create.variant(SEQUENCE, 'change_kappa', target_kappa=0.3, num_variants=10, num_attempts=20)
    # The first 20 attempts find one variant and the next 20 attempts find nothing new.
    assert len(attempts) == 40


def test_fewer_variants_are_returned_if_that_is_allowed(monkeypatch):
    record_predictions(monkeypatch)
    # The region is KE, so the only sequence that differs from the original is one shuffle.
    variants = create.variant('GGGGKEGGGG', 'shuffle_specific_regions', shuffle_regions=[(4, 6)],
                              num_variants=5, num_attempts=5, allow_fewer_variants=True)
    assert variants == ['GGGGEKGGGG']


def test_error_for_too_few_variants_says_how_to_get_them(monkeypatch):
    record_predictions(monkeypatch)
    with pytest.raises(GooseFail, match='Only generated 1 of the 5 requested variants.*set allow_fewer_variants to True'):
        create.variant('GGGGKEGGGG', 'shuffle_specific_regions', shuffle_regions=[(4, 6)],
                       num_variants=5, num_attempts=5)


def test_allowing_fewer_variants_still_fails_if_none_are_generated(monkeypatch):
    record_predictions(monkeypatch)
    # The charge counts already match the target, so the only possible result is the input.
    with pytest.raises(GooseFail, match='Only generated 0 of the 3 requested variants') as error:
        create.variant(BALANCED, 'change_ncpr_constant_class', target_NCPR=0.0, num_variants=3,
                       allow_fewer_variants=True)
    # allowing fewer variants does not help if there are none, so the error does not suggest it.
    assert 'allow_fewer_variants' not in str(error.value)

    # the same is true if sequences are made but none of them are disordered.
    record_predictions(monkeypatch, lambda sequence: 0.9 if sequence == SEQUENCE else 0.2)
    with pytest.raises(GooseFail, match='Only generated 0 of the 4 requested variants'):
        create.variant(SEQUENCE, CLASS_ORDER, num_variants=4, num_attempts=3, allow_fewer_variants=True)


def test_allowing_fewer_variants_changes_nothing_if_there_are_enough(monkeypatch):
    record_predictions(monkeypatch)
    seed_generators(2)
    expected = create.variant(SEQUENCE, CLASS_ORDER, num_variants=6)
    seed_generators(2)
    variants = create.variant(SEQUENCE, CLASS_ORDER, num_variants=6, allow_fewer_variants=True)
    assert variants == expected and len(set(variants)) == 6


def test_allowing_fewer_variants_changes_nothing_for_a_single_variant(monkeypatch):
    record_predictions(monkeypatch)
    assert isinstance(create.variant(SEQUENCE, CLASS_ORDER, allow_fewer_variants=True), str)
    # a single variant that can not be generated is still an error.
    record_predictions(monkeypatch, lambda sequence: 0.9 if sequence == SEQUENCE else 0.2)
    with pytest.raises(GooseFail, match='Failed to generate variant'):
        create.variant(SEQUENCE, CLASS_ORDER, num_attempts=3, allow_fewer_variants=True)


@pytest.mark.parametrize('value', [1, 0, 'True', None])
def test_invalid_allow_fewer_variants_raises_input_error(value):
    with pytest.raises(GooseInputError, match='allow_fewer_variants'):
        create.variant(SEQUENCE, CLASS_ORDER, num_variants=3, allow_fewer_variants=value)


@pytest.mark.parametrize('value', [0, -1, 2.0, True, '3', None])
def test_invalid_num_variants_raises_input_error(value):
    with pytest.raises(GooseInputError, match='num_variants'):
        create.variant(SEQUENCE, CLASS_ORDER, num_variants=value)


def test_one_variant_is_returned_as_a_string(monkeypatch):
    record_predictions(monkeypatch)
    assert isinstance(create.variant(SEQUENCE, CLASS_ORDER, num_variants=1), str)


def test_generate_variants_leaves_the_generator_ready_for_single_variants(monkeypatch):
    record_predictions(monkeypatch)
    generator = VariantGenerator(num_attempts=7)
    assert len(generator.generate_variants(CLASS_ORDER, 3, input_sequence=SEQUENCE)) == 3
    assert generator.num_attempts == 7
    assert isinstance(generator.constant_properties_and_class_by_order(SEQUENCE), str)
    # The same is true if the method raises an error.
    with pytest.raises(ValueError):
        generator.generate_variants('shuffle_specific_regions', 3, input_sequence=SEQUENCE, shuffle_regions=[(50, 10)])
    assert isinstance(generator.constant_properties_and_class_by_order(SEQUENCE), str)


def test_original_disorder_is_reused_until_the_disorder_cutoff_changes(monkeypatch):
    calls = record_predictions(monkeypatch)
    generator = VariantGenerator()
    for cutoff in (0.5, 0.5, 0.3):
        generator.disorder_cutoff = cutoff
        generator.constant_properties_and_class_by_order(SEQUENCE)
    assert [call.count(SEQUENCE) for call in calls] == [1, 0, 1]


def seed_generators(seed):
    np.random.seed(seed)
    random.seed(seed)


def test_kappa_variant_function_can_return_every_copy_within_tolerance():
    target = 0.33
    seed_generators(3)
    copies = vsg.change_kappa_sequence(SEQUENCE, target, 0.03, return_all_sequences=True)
    assert isinstance(copies, list) and len(set(copies)) > 1
    for copy in copies:
        assert abs(Protein(copy).kappa - target) <= 0.03 + 1e-6
        assert sorted(copy) == sorted(SEQUENCE)
    # the same optimization returns the copy closest to the target if one sequence is requested.
    seed_generators(3)
    assert vsg.change_kappa_sequence(SEQUENCE, target, 0.03) == copies[0]


def test_any_properties_variant_function_can_return_every_copy_within_tolerance():
    target = 0.33
    seed_generators(3)
    copies = vsg.change_any_properties_sequence(SEQUENCE, target_kappa=target, return_all_sequences=True)
    assert isinstance(copies, list) and len(set(copies)) > 1
    for copy in copies:
        assert abs(Protein(copy).kappa - target) <= 0.03 + 1e-6
        assert sorted(copy) == sorted(SEQUENCE)
    seed_generators(3)
    assert vsg.change_any_properties_sequence(SEQUENCE, target_kappa=target) == copies[0]
    # kappa is not optimized at the end if only the hydropathy changes, so there is only one sequence.
    seed_generators(3)
    variant = vsg.change_any_properties_sequence(SEQUENCE, target_hydropathy=2.9, return_all_sequences=True)
    assert isinstance(variant, str)
    assert abs(Protein(variant).hydrophobicity - 2.9) <= parameters.MAXIMUM_HYDRO_ERROR


def test_class_variant_function_can_return_every_sequence_it_makes():
    original = Protein(SEQUENCE)
    seed_generators(3)
    sequences = vsg.constant_properties_and_class_sequence(SEQUENCE, 0.03, 0.07, return_all_sequences=True)
    assert isinstance(sequences, list) and len(set(sequences)) > 1
    for sequence in sequences:
        assert abs(Protein(sequence).hydrophobicity - original.hydrophobicity) <= 0.07
        assert abs(Protein(sequence).kappa - original.kappa) <= 0.03 + 1e-6
        assert sorted(class_order(sequence)) == sorted(class_order(SEQUENCE))
    # the first sequence is the one that is returned if one sequence is requested.
    seed_generators(3)
    assert vsg.constant_properties_and_class_sequence(SEQUENCE, 0.03, 0.07) == sequences[0]


@pytest.mark.parametrize(('variant_type', 'function_name', 'kwargs'), [
    ('change_kappa', 'change_kappa_sequence', {'target_kappa': 0.33}),
    ('constant_properties_and_class', 'constant_properties_and_class_sequence', {}),
    ('change_any_properties', 'change_any_properties_sequence', {'target_kappa': 0.33}),
])
def test_every_sequence_is_only_requested_for_more_than_one_variant(monkeypatch, variant_type, function_name, kwargs):
    record_predictions(monkeypatch)
    requested = []

    def make_sequences(input_sequence, *args, return_all_sequences=False, **other_kwargs):
        requested.append(return_all_sequences)
        start = 3 * len(requested)
        sequences = [SEQUENCE[start + n:] + SEQUENCE[:start + n] for n in range(3)]
        return sequences if return_all_sequences else sequences[0]

    monkeypatch.setattr(vsg, function_name, make_sequences)
    assert create.variant(SEQUENCE, variant_type, **kwargs) == SEQUENCE[3:] + SEQUENCE[:3]
    assert requested == [False]
    variants = create.variant(SEQUENCE, variant_type, num_variants=6, **kwargs)
    # every sequence that is returned is used, so two more calls are enough for six variants.
    assert requested == [False, True, True]
    assert variants == [SEQUENCE[n:] + SEQUENCE[:n] for n in range(6, 12)]


def test_multiple_kappa_variants_reach_the_target(monkeypatch):
    calls = record_predictions(monkeypatch)
    seed_generators(3)
    variants = create.variant(SEQUENCE, 'change_kappa', target_kappa=0.33, num_variants=8)
    assert len(variants) == len(set(variants)) == 8 and SEQUENCE not in variants
    for variant in variants:
        assert abs(Protein(variant).kappa - 0.33) <= parameters.MAXIMUM_KAPPA_ERROR + 1e-6
        assert sorted(variant) == sorted(SEQUENCE)
    # the original sequence is only predicted once.
    assert sum(call.count(SEQUENCE) for call in calls) == 1


def test_hydropathy_target_is_unreachable_only_outside_of_the_possible_range():
    unreachable = helper_functions.hydropathy_target_is_unreachable
    # The hydropathy of the charged residues adds up to 4.4. Each G can be changed to anything
    # from N or Q (1.0) to I (9.0), so the sequence can have a hydropathy from 0.84 to 4.04.
    sequence = 'KKKKGGGGEE'
    assert not unreachable(sequence, 4.04, 0.07) and not unreachable(sequence, 0.84, 0.07)
    # targets that are within the tolerance of the range can be reached.
    assert not unreachable(sequence, 4.1, 0.07) and not unreachable(sequence, 0.78, 0.07)
    assert unreachable(sequence, 4.12, 0.07) and unreachable(sequence, 0.76, 0.07)
    assert not unreachable(sequence, 4.12, 0.1)
    # if every residue is charged, the hydropathy can not change at all.
    assert unreachable('KKEE', 1.0, 0.07) and not unreachable('KKEE', 0.8, 0.07)
    assert unreachable(sequence, 4.12, 0.07) is True and unreachable(sequence, 4.04, 0.07) is False


def test_unreachable_hydropathy_agrees_with_the_optimizer():
    # every target the optimizer reaches has to be one that is not called unreachable.
    rng = np.random.RandomState(4)
    num_reached = 0
    num_unreachable = 0
    for _ in range(60):
        sequence = ''.join(rng.choice(list('DEKR')) if rng.rand() < 0.6 else rng.choice(list('AGILNPQSTVY'))
                           for _ in range(20))
        charged_hydropathy = sum(helper_functions.HYDROPATHY_SCALE[helper_functions.AA_TO_INT[aa]]
                                 for aa in sequence if aa in 'DEKR')
        highest = (charged_hydropathy + 9.0 * sum(aa not in 'DEKR' for aa in sequence)) / len(sequence)
        # targets on both sides of the highest hydropathy that is within tolerance
        target = highest + 0.07 + rng.uniform(-0.05, 0.05)
        optimized = vsg.optimize_hydropathy([sequence], target_hydropathy=target, max_iterations=300,
                                            hydropathy_tolerance=0.07, preserve_charged=True, return_when_num_hit=1,
                                            convert_back_to_sequences=True, need_to_convert_seqs=True)
        if helper_functions.hydropathy_target_is_unreachable(sequence, target, 0.07):
            num_unreachable += 1
            assert optimized is None
        num_reached += optimized is not None
    # make sure both outcomes were tested
    assert num_reached > 5 and num_unreachable > 5


def test_any_properties_variant_skips_hydropathy_optimization_that_can_not_work(monkeypatch):
    optimize_hydropathy = vsg.optimize_hydropathy
    targets = []

    def record(sequences, **kwargs):
        targets.append(kwargs['target_hydropathy'])
        return optimize_hydropathy(sequences, **kwargs)

    monkeypatch.setattr(vsg, 'optimize_hydropathy', record)
    # The charged residues are kept, so a hydropathy of 3.5 can not be reached.
    assert vsg.change_any_properties_sequence(CHARGED, target_hydropathy=3.5) is None
    assert targets == []
    # A hydropathy of 2.5 can be reached, so the optimization is still used.
    seed_generators(1)
    variant = vsg.change_any_properties_sequence(CHARGED, target_hydropathy=2.5)
    assert targets == [2.5]
    assert abs(Protein(variant).hydrophobicity - 2.5) <= parameters.MAXIMUM_HYDRO_ERROR
    assert variant[:10] == CHARGED[:10]


def test_minimal_differences_variant_skips_hydropathy_optimization_that_can_not_work(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail('The target hydropathy can not be reached, so it should not be optimized.')

    monkeypatch.setattr(vsg, 'optimize_hydropathy', unexpected)
    assert vsg.change_properties_minimize_differences_sequence(CHARGED, target_hydropathy=3.5) is None
