"""Coverage for giving up on a variant when the kappa that it needs can not be reached."""

import numpy as np
import pytest

from goose import create
from goose.backend_variant_generation import helper_functions, variant_generator, variant_sequence_generation as vsg
from goose.backend_variant_generation.variant_generator import VariantGenerator
from goose.goose_exceptions import GooseFail, GooseKappaFail


SEQUENCE = 'MSEDKQRTYHLNVAIGPKWFSDEEKRKSGSNQTPQGSDEERKKSGSTPQNGSEEDKRKSGS'
MIXED_CHARGE = 'GNGGNRAENRTERKGEQTHKSNHNDGARHTDRRRSHDKNAASRE'
# G can not be changed within its class, so only changing every G to I gets the highest hydropathy (3.14).
CHARGED = 'KEKEKEKEKEGGGG'
LIMIT = variant_generator.MAX_FAILED_KAPPA_OPTIMIZATIONS
KAPPA_MESSAGE = 'Kappa optimization could not reach the kappa that the variant needs to have'

# The variants that stop if kappa optimization keeps failing, with arguments that make each of
# them optimize kappa (to reach a target kappa or to get back to the kappa of the input sequence).
KAPPA_VARIANTS = [
    ('change_kappa', {'target_kappa': 0.5}),
    ('change_fcr_minimize_class_changes', {'target_FCR': 0.5}),
    ('change_properties_minimize_differences', {'target_kappa': 0.5}),
    ('change_any_properties', {'target_kappa': 0.5}),
    ('change_any_properties', {'target_FCR': 0.5}),
]


def fail_kappa_optimization(monkeypatch, num_that_work=0):
    """Make kappa optimization fail, after it works num_that_work times. Returns the list of calls."""
    calls = []

    def optimize_kappa(sequences, **kwargs):
        calls.append(sequences[0])
        if len(calls) > num_that_work:
            return None
        # a different arrangement of the sequence each time that it works
        return [sequences[0][len(calls):] + sequences[0][:len(calls)]]

    monkeypatch.setattr(vsg, 'optimize_kappa', optimize_kappa)
    return calls


def set_disorder(monkeypatch, score=lambda sequence: 0.9):
    def predict(sequences, *, version, device):
        return [(seq, np.full(len(seq), score(seq))) for seq in sequences]

    monkeypatch.setattr(helper_functions.meta, 'predict_disorder', predict)


@pytest.mark.parametrize(('variant_type', 'kwargs'), KAPPA_VARIANTS)
def test_variant_stops_if_the_first_kappa_optimizations_all_fail(monkeypatch, variant_type, kwargs):
    calls = fail_kappa_optimization(monkeypatch)
    with pytest.raises(GooseFail, match=f'Failed to generate variant of type {variant_type}. {KAPPA_MESSAGE}'):
        create.variant(SEQUENCE, variant_type, **kwargs)
    # there are 100 attempts by default, but only a few of them are used.
    assert len(calls) == LIMIT


@pytest.mark.parametrize(('variant_type', 'kwargs'), KAPPA_VARIANTS)
def test_all_attempts_are_used_if_there_are_fewer_than_the_limit(monkeypatch, variant_type, kwargs):
    calls = fail_kappa_optimization(monkeypatch)
    with pytest.raises(GooseFail, match='increasing num_attempts'):
        create.variant(SEQUENCE, variant_type, num_attempts=LIMIT - 1, **kwargs)
    assert len(calls) == LIMIT - 1


def test_variant_keeps_trying_once_kappa_optimization_has_worked(monkeypatch):
    # The first kappa optimization works, but that sequence is not disordered.
    # Every kappa optimization after that fails.
    calls = fail_kappa_optimization(monkeypatch, num_that_work=1)
    set_disorder(monkeypatch, lambda sequence: 0.9 if sequence == SEQUENCE else 0.2)
    with pytest.raises(GooseFail, match='increasing num_attempts'):
        create.variant(SEQUENCE, 'change_kappa', target_kappa=0.5, num_attempts=12)
    # the kappa can be reached, so all of the attempts are used.
    assert len(calls) == 12


def test_failures_that_are_not_from_kappa_do_not_stop_a_variant(monkeypatch):
    attempts = []
    change_fcr = vsg.change_fcr_minimize_class_changes_sequence

    def count_attempts(*args, **kwargs):
        attempts.append(True)
        return change_fcr(*args, **kwargs)

    monkeypatch.setattr(vsg, 'change_fcr_minimize_class_changes_sequence', count_attempts)
    # The target hydropathy can not be reached, so every attempt fails before kappa is optimized.
    with pytest.raises(GooseFail, match='increasing num_attempts'):
        create.variant(CHARGED, 'change_any_properties', target_hydropathy=3.5, num_attempts=LIMIT + 4)
    assert len(attempts) == LIMIT + 4


def test_ncpr_variant_uses_all_of_its_attempts(monkeypatch):
    # This variant limits the iterations of each kappa optimization instead of the number of attempts.
    calls = fail_kappa_optimization(monkeypatch)
    with pytest.raises(GooseFail, match=f'after {LIMIT + 3} attempts'):
        create.variant(MIXED_CHARGE, 'change_ncpr_constant_class', target_NCPR=0.0, num_attempts=LIMIT + 3)
    assert len(calls) == LIMIT + 3


def test_multiple_variants_stop_if_the_first_kappa_optimizations_all_fail(monkeypatch):
    calls = fail_kappa_optimization(monkeypatch)
    with pytest.raises(GooseFail, match=f'Only generated 0 of the 3 requested variants of type change_kappa. {KAPPA_MESSAGE}'):
        create.variant(SEQUENCE, 'change_kappa', target_kappa=0.5, num_variants=3)
    assert len(calls) == LIMIT


def test_multiple_variants_keep_trying_once_kappa_optimization_has_worked(monkeypatch):
    calls = fail_kappa_optimization(monkeypatch, num_that_work=2)
    set_disorder(monkeypatch)
    # Two variants are made with the first six attempts. The next six attempts all fail,
    # but they are all used because the kappa can be reached.
    with pytest.raises(GooseFail, match='Only generated 2 of the 4 requested variants.*increasing num_attempts'):
        create.variant(SEQUENCE, 'change_kappa', target_kappa=0.5, num_variants=4, num_attempts=6)
    assert len(calls) == 12


def test_allowing_fewer_variants_still_fails_if_kappa_can_not_be_reached(monkeypatch):
    calls = fail_kappa_optimization(monkeypatch)
    with pytest.raises(GooseFail, match=f'Only generated 0 of the 3 requested variants of type change_kappa. {KAPPA_MESSAGE}'):
        create.variant(SEQUENCE, 'change_kappa', target_kappa=0.5, num_variants=3, allow_fewer_variants=True)
    assert len(calls) == LIMIT


def test_fewer_variants_are_returned_if_kappa_optimization_stops_working(monkeypatch):
    calls = fail_kappa_optimization(monkeypatch, num_that_work=2)
    set_disorder(monkeypatch)
    # Two variants are made with the first six attempts and the next six attempts all fail.
    variants = create.variant(SEQUENCE, 'change_kappa', target_kappa=0.5, num_variants=4, num_attempts=6,
                              allow_fewer_variants=True)
    assert variants == [SEQUENCE[1:] + SEQUENCE[:1], SEQUENCE[2:] + SEQUENCE[:2]]
    assert len(calls) == 12


def test_generator_starts_counting_again_for_each_variant(monkeypatch):
    set_disorder(monkeypatch)
    generator = VariantGenerator(num_attempts=20)
    calls = fail_kappa_optimization(monkeypatch)
    assert generator.change_kappa(SEQUENCE, target_kappa=0.5) is None
    assert generator.kappa_optimization_failed and len(calls) == LIMIT

    # kappa optimization works for the next variant after it fails a few times.
    num_calls = []

    def fail_then_work(sequences, **kwargs):
        num_calls.append(True)
        if len(num_calls) < LIMIT:
            return None
        return [sequences[0][1:] + sequences[0][:1]]

    monkeypatch.setattr(vsg, 'optimize_kappa', fail_then_work)
    assert generator.change_kappa(SEQUENCE, target_kappa=0.5) == SEQUENCE[1:] + SEQUENCE[:1]
    assert not generator.kappa_optimization_failed and len(num_calls) == LIMIT


@pytest.mark.parametrize(('function', 'kwargs'), [
    (vsg.change_kappa_sequence, {'target_kappa': 0.5}),
    (vsg.change_fcr_minimize_class_changes_sequence, {'target_FCR': 0.5}),
    (vsg.change_properties_minimize_differences_sequence, {'target_kappa': 0.5}),
    (vsg.change_any_properties_sequence, {'target_kappa': 0.5}),
    (vsg.change_any_properties_sequence, {'target_FCR': 0.5}),
])
def test_variant_functions_only_raise_for_kappa_if_asked_to(monkeypatch, function, kwargs):
    fail_kappa_optimization(monkeypatch)
    assert function(SEQUENCE, **kwargs) is None
    with pytest.raises(GooseKappaFail):
        function(SEQUENCE, raise_if_kappa_fails=True, **kwargs)
    # any code that already handles GooseFail also handles this error.
    assert issubclass(GooseKappaFail, GooseFail)


def test_variant_functions_do_not_raise_for_hydropathy(monkeypatch):
    # only kappa optimization that fails raises the error. Other failures still return None.
    for function in (vsg.change_any_properties_sequence, vsg.change_properties_minimize_differences_sequence):
        assert function(CHARGED, target_hydropathy=3.5, raise_if_kappa_fails=True) is None
