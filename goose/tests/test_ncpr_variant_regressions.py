"""Regression coverage for charge edits, retry limits, and disorder filtering."""

import numpy as np
import pytest
from sparrow.protein import Protein

from goose import create
from goose.backend_property_optimization.optimize_hydropathy import optimize_hydropathy_within_class
from goose.backend_variant_generation import helper_functions, variant_sequence_generation as vsg
from goose.goose_exceptions import GooseFail, GooseInputError


VARIANT_TYPE = 'change_ncpr_constant_class'
BALANCED = 'WVIWGGEKIVLQLVGGDERRLLFF'
MIXED_CHARGE = 'GNGGNRAENRTERKGEQTHKSNHNDGARHTDRRRSHDKNAASRE'


@pytest.mark.parametrize('target', [0.0, 0.001])
def test_unchanged_charge_counts_skip_relaxed_disorder_retry(monkeypatch, target):
    def unexpected(*args, **kwargs):
        pytest.fail('Unchanged charge counts should skip generation and disorder prediction.')

    monkeypatch.setattr(vsg, 'change_ncpr_constant_class_sequence', unexpected)
    monkeypatch.setattr(helper_functions.meta, 'predict_disorder', unexpected)
    assert create.variant(BALANCED, VARIANT_TYPE, target_NCPR=target) == BALANCED


def test_unchanged_charge_counts_are_checked_once_in_strict_mode(monkeypatch):
    predictions = []

    def predict(sequences, *, version, device):
        predictions.extend(sequences)
        return [(seq, np.full(len(seq), 0.4)) for seq in sequences]

    monkeypatch.setattr(helper_functions.meta, 'predict_disorder', predict)
    with pytest.raises(GooseFail):
        create.variant(BALANCED, VARIANT_TYPE, target_NCPR=0.0, strict_disorder=True)
    assert predictions == [BALANCED]


@pytest.mark.parametrize('target', [-0.5, 0.5, float('nan'), float('inf'), '0.2'])
def test_invalid_ncpr_fails_before_generation(monkeypatch, target):
    def unexpected(*args, **kwargs):
        pytest.fail('Invalid charge target reached candidate generation.')

    monkeypatch.setattr(vsg, 'change_ncpr_constant_class_sequence', unexpected)
    with pytest.raises(GooseInputError, match='target_NCPR'):
        create.variant(BALANCED, VARIANT_TYPE, target_NCPR=target)


def test_unreachable_kappa_fails_before_retrying(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail('Unreachable kappa target reached the optimizer.')

    monkeypatch.setattr(vsg, 'optimize_kappa', unexpected)
    with pytest.raises(GooseFail, match='cannot preserve the original kappa'):
        create.variant('KEKEKE', VARIANT_TYPE, target_NCPR=2 / 3)


def test_preserve_kappa_false_skips_both_checks_and_still_filters_disorder(monkeypatch):
    def unexpected(*args, **kwargs):
        pytest.fail('Kappa preservation was explicitly disabled.')

    score = 0.3
    predictions = []
    hydropathy_calls = []
    optimize_hydropathy = vsg.optimize_hydropathy_within_class

    def predict(sequences, **kwargs):
        predictions.extend(sequences)
        return [(sequence, np.full(len(sequence), score)) for sequence in sequences]

    def hydropathy(sequences, **kwargs):
        hydropathy_calls.extend(sequences)
        return optimize_hydropathy(sequences, **kwargs)

    monkeypatch.setattr(vsg, 'ncpr_variant_kappa_is_possible', unexpected)
    monkeypatch.setattr(vsg, 'optimize_kappa', unexpected)
    monkeypatch.setattr(vsg, 'optimize_hydropathy_within_class', hydropathy)
    monkeypatch.setattr(helper_functions.meta, 'predict_disorder', predict)
    kwargs = dict(target_NCPR=2 / 3, preserve_kappa=False, strict_disorder=True, num_attempts=1)
    with pytest.raises(GooseFail, match='Failed to generate an NCPR variant'):
        create.variant('KEKEKE', VARIANT_TYPE, **kwargs)

    score = 0.9
    result = create.variant('KEKEKE', VARIANT_TYPE, **kwargs)
    assert Protein(result).NCPR == pytest.approx(2 / 3)
    assert Protein(result).FCR == 1.0
    assert len(predictions) == 2
    assert len(hydropathy_calls) == 2


def test_preserve_kappa_requires_a_boolean():
    with pytest.raises(GooseInputError, match='preserve_kappa must be a boolean'):
        create.variant('KEKEKE', VARIANT_TYPE, target_NCPR=2 / 3, preserve_kappa=0)


@pytest.mark.parametrize(('positive', 'negative', 'target', 'thresholds'), [
    (20, 0, 0.0, {'min_kappa_fcr': 0, 'min_kappa_charge_balance': 0}),
    (0, 20, 0.0, {'min_kappa_fcr': 0, 'min_kappa_charge_balance': 0}),
    (10, 10, 0.2, {'min_kappa_fcr': 0, 'min_kappa_charge_balance': 0}),
    (10, 10, -0.2, {'min_kappa_fcr': 0, 'min_kappa_charge_balance': 0}),
    (3, 5, 0.0, {}),
    (19, 1, 0.0, {}),
    (10, 10, 0.16, {}),
    (10, 10, -0.16, {}),
    (5, 5, 0.05, {}),  # The rounded candidate has nine charged residues.
])
def test_kappa_is_skipped_if_either_charge_composition_is_ineligible(
    monkeypatch, positive, negative, target, thresholds,
):
    def unexpected(*args, **kwargs):
        pytest.fail('Ineligible charge composition reached a kappa check.')

    sequence = 'K' * positive + 'E' * negative + 'G' * (100 - positive - negative)
    predictions = []

    def predict(sequences, *, version, device):
        predictions.extend(sequences)
        return [(seq, np.ones(len(seq))) for seq in sequences]

    monkeypatch.setattr(vsg, 'ncpr_variant_kappa_is_possible', unexpected)
    monkeypatch.setattr(vsg, 'optimize_kappa', unexpected)
    monkeypatch.setattr(helper_functions.meta, 'predict_disorder', predict)
    result = create.variant(sequence, VARIANT_TYPE, target_NCPR=target,
                            num_attempts=1, strict_disorder=True, **thresholds)
    assert Protein(result).NCPR == pytest.approx(target)
    assert Protein(result).FCR == pytest.approx(0.09 if target == 0.05 else (positive + negative) / 100)
    assert predictions == [result]


@pytest.mark.parametrize(('length', 'positive', 'negative', 'target', 'thresholds'), [
    (40, 1, 3, 0.05, {}),  # Exact FCR and charge balance boundaries.
    (100, 3, 5, 0.0, {'min_kappa_fcr': 0.08}),
    (100, 19, 1, 0.0, {'min_kappa_charge_balance': 0.02}),
])
def test_kappa_is_checked_at_thresholds_including_custom_values(
    monkeypatch, length, positive, negative, target, thresholds,
):
    def check(*args):
        checks.append('feasibility')
        return True

    def optimize(sequences, *, num_iterations, **kwargs):
        checks.append(num_iterations)
        return sequences

    checks = []
    sequence = 'K' * positive + 'E' * negative + 'G' * (length - positive - negative)
    monkeypatch.setattr(vsg, 'ncpr_variant_kappa_is_possible', check)
    monkeypatch.setattr(vsg, 'optimize_kappa', optimize)
    monkeypatch.setattr(helper_functions.meta, 'predict_disorder',
                        lambda sequences, **kw: [(seq, np.ones(len(seq))) for seq in sequences])
    result = create.variant(sequence, VARIANT_TYPE, target_NCPR=target, num_attempts=1, **thresholds)
    assert Protein(result).NCPR == pytest.approx(target)
    assert checks == ['feasibility', 100]


@pytest.mark.parametrize('option', ['min_kappa_fcr', 'min_kappa_charge_balance'])
@pytest.mark.parametrize('value', [-0.01, 1.01, float('nan'), float('inf'), True, '0.1'])
def test_invalid_kappa_thresholds_raise_input_error(option, value):
    with pytest.raises(GooseInputError, match=option):
        create.variant(BALANCED, VARIANT_TYPE, target_NCPR=0.0, **{option: value})


@pytest.mark.parametrize(('limit', 'expected'), [({}, 100), ({'max_kappa_iterations': 7}, 7)])
def test_kappa_iteration_limit_applies_to_each_attempt(monkeypatch, limit, expected):
    iterations = []

    def fail_to_optimize(sequences, *, num_iterations, **kwargs):
        iterations.append(num_iterations)
        return None

    monkeypatch.setattr(vsg, 'optimize_kappa', fail_to_optimize)
    with pytest.raises(GooseFail, match='after 2 attempts'):
        create.variant(MIXED_CHARGE, VARIANT_TYPE, target_NCPR=0.0, num_attempts=2, **limit)
    assert iterations == [expected, expected]


def test_retries_predict_reference_and_duplicate_candidates_once(monkeypatch):
    first, second = 'D' + MIXED_CHARGE[1:], 'E' + MIXED_CHARGE[1:]
    candidates = iter([first, first, second])
    scores = {MIXED_CHARGE: 0.3, first: 0.2, second: 0.4}
    predictions = []

    def predict(sequences, *, version, device):
        predictions.extend(sequences)
        return [(seq, np.full(len(seq), scores[seq])) for seq in sequences]

    monkeypatch.setattr(vsg, 'change_ncpr_constant_class_sequence', lambda *a, **kw: next(candidates))
    monkeypatch.setattr(helper_functions.meta, 'predict_disorder', predict)
    assert create.variant(MIXED_CHARGE, VARIANT_TYPE, target_NCPR=0.0, num_attempts=3) == second
    assert predictions == [MIXED_CHARGE, first, second]


def test_charge_edits_do_not_convert_more_opposite_signs_than_needed():
    result = vsg.change_fcr_minimize_class_changes_sequence(
        'KEEEEEGGGG', target_FCR=0.3, target_NCPR=0.1,
        hydropathy_tolerance=1, kappa_tolerance=1,
    )
    assert Protein(result).FCR == pytest.approx(0.3)
    assert Protein(result).NCPR == pytest.approx(0.1)
    assert result.startswith('K') and result.endswith('GGGG')


def test_hydropathy_stalled_candidate_does_not_count_as_success():
    assert optimize_hydropathy_within_class(
        ['DD', 'RR'], 0.6, return_when_num_hit=1,
    ) == ['KK']


def test_change_any_properties_retries_when_charge_stage_fails(monkeypatch):
    results = iter([None, BALANCED])
    monkeypatch.setattr(vsg, 'change_fcr_minimize_class_changes_sequence', lambda *a, **kw: next(results))
    monkeypatch.setattr(helper_functions.meta, 'predict_disorder',
                        lambda sequences, **kw: [(seq, np.ones(len(seq))) for seq in sequences])
    assert create.variant(BALANCED, 'change_any_properties', num_attempts=2) == BALANCED
