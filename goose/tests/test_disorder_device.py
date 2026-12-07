"""The device that disorder is predicted on: the cpu unless a device is specified, and the
device that is specified reaches every prediction that GOOSE asks metapredict for."""

import pickle
import re

import metapredict as meta
import numpy as np
import pytest
import sparrow
import torch

import goose
from goose import create, property_library
from goose.backend import goose_tools, parameters
from goose.backend.optimizer_properties import FractionDisorder, MatchSequenceDisorder
from goose.backend_property_optimization import optimize_disorder
from goose.backend_sequence_generation import sequence_generation
from goose.backend_variant_generation import helper_functions
from goose.backend_variant_generation.variant_generator import VariantGenerator
from goose.class_library import generate_class_library
from goose.dimensions_library import generate_dimensions_library
from goose.fractions_library import generate_fractions_library
from goose.goose_exceptions import GooseInputError


SEQUENCE = 'MSEDKQRTYHLNVAIGPKWFSDEEKRKSGSNQTPQGSDEERKKSGSTPQNGSEEDKRKSGS'
OTHER_SEQUENCE = 'GSEEDKRKSGSMSEDKQRTYHLNVAIGPKWFSDEEKRKSGSNQTPQGSDEERKKSGSTPQN'
NOT_PASSED = 'no device was passed'

# every way of making a sequence or a variant that predicts disorder, with the arguments it is called with
MAKERS = {
    'sequence': lambda **kwargs: create.sequence(50, **kwargs),
    'sequence with properties': lambda **kwargs: create.sequence(50, FCR=0.3, NCPR=0.1, hydropathy=2.5, **kwargs),
    'seq_by_fractions': lambda **kwargs: create.seq_by_fractions(50, Q=0.3, S=0.2, **kwargs),
    'seq_fractions': lambda **kwargs: create.seq_fractions(50, Q=0.3, **kwargs),
    'seq_by_classes': lambda **kwargs: create.seq_by_classes(50, polar=0.4, **kwargs),
    'seq_by_rg': lambda **kwargs: create.seq_by_rg(50, 19, **kwargs),
    'seq_by_re': lambda **kwargs: create.seq_by_re(50, 48, **kwargs),
    'variant': lambda **kwargs: create.variant(SEQUENCE, 'constant_properties', **kwargs),
    'shuffle variant': lambda **kwargs: create.variant(SEQUENCE, 'shuffle_specific_residues', target_residues=['S', 'E'], **kwargs),
    'several variants': lambda **kwargs: create.variant(SEQUENCE, 'constant_properties_and_class', num_variants=3, **kwargs),
    'ncpr variant': lambda **kwargs: create.variant(SEQUENCE, 'change_ncpr_constant_class', target_NCPR=0.1, **kwargs),
}


class Predictions(list):
    """The device of every disorder prediction, in order. The sequences of every prediction are in ``inputs``."""

    def __init__(self):
        super().__init__()
        self.inputs = []


@pytest.fixture
def devices(monkeypatch):
    """
    The device of every disorder prediction that is made during a test, in order. The
    predictions themselves are made on the cpu, so that the tests do not need a GPU.
    """
    seen = Predictions()
    predict_disorder = meta.predict_disorder

    def predict(inputs, *args, **kwargs):
        seen.append(kwargs.get('device', NOT_PASSED))
        seen.inputs.append(inputs if isinstance(inputs, str) else list(inputs))
        kwargs['device'] = 'cpu'
        return predict_disorder(inputs, *args, **kwargs)

    monkeypatch.setattr(meta, 'predict_disorder', predict)
    return seen


@pytest.fixture
def low_disorder(monkeypatch):
    """
    Every sequence is predicted to be ordered, so that the code that tries to make a sequence
    more disordered is used. Returns the device of every prediction, in order.
    """
    seen = []

    def predict(inputs, *args, **kwargs):
        seen.append(kwargs.get('device', NOT_PASSED))
        if isinstance(inputs, str):
            return np.full(len(inputs), 0.1)
        return [[sequence, np.full(len(sequence), 0.1)] for sequence in inputs]

    monkeypatch.setattr(meta, 'predict_disorder', predict)
    return seen


@pytest.fixture
def mps_is_there(monkeypatch):
    """The device 'mps' counts as available, also on a computer that does not have it."""
    monkeypatch.setattr(torch.backends.mps, 'is_available', lambda: True)


def all_predictions_used(devices, device):
    """Whether at least one prediction was made, and every one of them was made on the device."""
    return len(devices) > 0 and set(devices) == {device}


# ---------------------------------------------------------------------------------------------
# checking a device
# ---------------------------------------------------------------------------------------------

def test_the_default_device_is_the_cpu():
    assert parameters.METAPREDICT_DEFAULT_DEVICE == 'cpu'
    assert goose_tools.check_device(None) == 'cpu'


@pytest.mark.parametrize('device', ['cpu', 'CPU', ' cpu '])
def test_cpu_is_always_a_valid_device(device):
    assert goose_tools.check_device(device) == 'cpu'


@pytest.mark.parametrize('device', ['gpu', 'cuda0', 'cuda:', 'cuda:a', 'mps:0', '', 1.5, True, False, -1, ['cpu'], torch.device('cpu')])
def test_a_device_that_is_not_a_device_name_is_an_error(device):
    # the message names the options and what was passed
    with pytest.raises(GooseInputError, match=re.escape(f"Device must be 'cpu', 'mps', 'cuda', or 'cuda:N' (where N is the "
                                                        f"index of a CUDA GPU), got {device!r}.")):
        goose_tools.check_device(device)


def test_mps_is_valid_if_it_is_available(mps_is_there):
    assert goose_tools.check_device('mps') == 'mps'
    assert goose_tools.check_device('MPS') == 'mps'


def test_mps_is_an_error_if_it_is_not_available(monkeypatch):
    monkeypatch.setattr(torch.backends.mps, 'is_available', lambda: False)
    with pytest.raises(GooseInputError, match='MPS is not available'):
        goose_tools.check_device('mps')


@pytest.mark.parametrize(('device', 'expected'), [('cuda', 'cuda'), ('CUDA', 'cuda'), ('cuda:0', 'cuda:0'), ('cuda:1', 'cuda:1'),
                                                  (0, 'cuda:0'), (1, 'cuda:1'), ('1', 'cuda:1'), (np.int64(1), 'cuda:1')])
def test_cuda_devices_are_valid_if_they_are_available(monkeypatch, device, expected):
    monkeypatch.setattr(torch.cuda, 'is_available', lambda: True)
    monkeypatch.setattr(torch.cuda, 'device_count', lambda: 2)
    assert goose_tools.check_device(device) == expected


@pytest.mark.parametrize('device', ['cuda', 'cuda:0', 0])
def test_cuda_is_an_error_if_it_is_not_available(monkeypatch, device):
    monkeypatch.setattr(torch.cuda, 'is_available', lambda: False)
    with pytest.raises(GooseInputError, match='CUDA is not available'):
        goose_tools.check_device(device)


@pytest.mark.parametrize('device', ['cuda:2', 2, '7'])
def test_a_cuda_gpu_that_is_not_there_is_an_error(monkeypatch, device):
    monkeypatch.setattr(torch.cuda, 'is_available', lambda: True)
    monkeypatch.setattr(torch.cuda, 'device_count', lambda: 2)
    with pytest.raises(GooseInputError, match='this computer has 2 CUDA'):
        goose_tools.check_device(device)


# ---------------------------------------------------------------------------------------------
# making sequences and variants
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize('name', MAKERS)
def test_disorder_is_predicted_on_the_cpu_by_default(devices, name):
    assert MAKERS[name]()
    assert all_predictions_used(devices, 'cpu')


@pytest.mark.parametrize('name', MAKERS)
def test_the_device_that_is_specified_is_used_for_every_prediction(devices, mps_is_there, name):
    assert MAKERS[name](device='mps')
    assert all_predictions_used(devices, 'mps')


@pytest.mark.parametrize('name', MAKERS)
def test_no_device_means_the_default_device(devices, name):
    assert MAKERS[name](device=None)
    assert all_predictions_used(devices, 'cpu')


@pytest.mark.parametrize('name', MAKERS)
def test_a_device_name_is_passed_on_in_the_form_that_metapredict_uses(devices, mps_is_there, name):
    assert MAKERS[name](device=' MPS')
    assert all_predictions_used(devices, 'mps')


@pytest.mark.parametrize('name', MAKERS)
def test_an_invalid_device_is_an_error_before_anything_is_predicted(devices, name):
    with pytest.raises(GooseInputError, match='Device must be'):
        MAKERS[name](device='gpu')
    assert devices == []


@pytest.mark.parametrize('name', MAKERS)
def test_a_device_that_is_not_available_is_an_error_before_anything_is_predicted(monkeypatch, devices, name):
    monkeypatch.setattr(torch.backends.mps, 'is_available', lambda: False)
    with pytest.raises(GooseInputError, match='MPS is not available'):
        MAKERS[name](device='mps')
    assert devices == []


# ---------------------------------------------------------------------------------------------
# the functions that the sequences and variants are made with
# ---------------------------------------------------------------------------------------------

def test_disorder_check_of_sequences_uses_the_device(devices):
    assert sequence_generation.check_disorder([SEQUENCE, OTHER_SEQUENCE]) is not None
    assert sequence_generation.check_disorder([SEQUENCE, OTHER_SEQUENCE], device='mps') is not None
    assert devices == ['cpu', 'mps']


def test_sequence_that_is_not_disordered_is_optimized_on_the_device(low_disorder):
    # with 100 sequences in a batch, the best of them is optimized if none of them is disordered
    assert sequence_generation.by_properties(40, num_attempts=1, batch_size=100, device='mps') is None
    # the check of the batch, the predictions of the optimization, and the check of what it gave
    assert len(low_disorder) >= 3
    assert set(low_disorder) == {'mps'}


def test_sequence_by_fractions_that_is_not_disordered_is_optimized_on_the_device(low_disorder):
    # with more than 128 sequences in a batch, shuffles of the best one are checked and it is then optimized
    assert sequence_generation.by_fractions(40, {'Q': 0.5}, num_attempts=1, batch_size=129, device='mps') is None
    assert len(low_disorder) >= 4
    assert set(low_disorder) == {'mps'}


@pytest.mark.parametrize('device', ['cpu', 'mps'])
def test_generators_predict_on_their_device(devices, device):
    assert sequence_generation.by_properties(40, device=device) is not None
    assert sequence_generation.by_fractions(40, {'Q': 0.3}, device=device) is not None
    assert sequence_generation.by_class(40, polar_fraction=0.4, device=device) is not None
    assert sequence_generation.by_dimensions(50, 19, device=device) is not None
    assert all_predictions_used(devices, device)


def test_disorder_optimizers_use_the_device(low_disorder):
    optimize_disorder.optimize_disorder(SEQUENCE, max_iterations=3)
    optimize_disorder.optimize_disorder_within_class(SEQUENCE, max_iterations=3)
    assert all_predictions_used(low_disorder, 'cpu')
    del low_disorder[:]
    optimize_disorder.optimize_disorder(SEQUENCE, max_iterations=3, device='mps')
    optimize_disorder.optimize_disorder_within_class(SEQUENCE, max_iterations=3, device='mps')
    # each of them predicts the sequence that it starts from, and then the sequences that it tries
    assert len(low_disorder) >= 4
    assert set(low_disorder) == {'mps'}


def test_variant_disorder_checks_use_the_device(devices):
    helper_functions.check_variant_disorder_vectorized(SEQUENCE, [OTHER_SEQUENCE])
    helper_functions.predict_variant_disorder_threshold(SEQUENCE, 0.5, 3)
    # with strict_disorder the original sequence is not predicted, which is the other call in the function
    helper_functions.check_variant_disorder_vectorized(SEQUENCE, [OTHER_SEQUENCE], strict_disorder=True)
    assert devices == ['cpu', 'cpu', 'cpu']
    del devices[:]
    helper_functions.check_variant_disorder_vectorized(SEQUENCE, [OTHER_SEQUENCE], device='mps')
    helper_functions.predict_variant_disorder_threshold(SEQUENCE, 0.5, 3, device='mps')
    helper_functions.check_variant_disorder_vectorized(SEQUENCE, [OTHER_SEQUENCE], strict_disorder=True, device='mps')
    assert devices == ['mps', 'mps', 'mps']


def test_variant_generator_uses_its_device(devices):
    assert VariantGenerator().device == 'cpu'
    generator = VariantGenerator(device='mps')
    assert generator.constant_properties(SEQUENCE) is not None
    assert all_predictions_used(devices, 'mps')


def test_disorder_of_the_original_sequence_is_predicted_again_on_another_device(devices):
    generator = VariantGenerator()
    generator._get_disordered_sequences(SEQUENCE, [OTHER_SEQUENCE])
    generator._get_disordered_sequences(SEQUENCE, [OTHER_SEQUENCE])
    # the original sequence is predicted with the first sequences that are checked, and not again
    assert devices == ['cpu', 'cpu']
    assert devices.inputs == [[SEQUENCE, OTHER_SEQUENCE], [OTHER_SEQUENCE]]
    assert len(generator._original_disorder_scores) == 1
    # Scores of two devices can differ in the last digit, so what was predicted on one is not used on another.
    generator.device = 'mps'
    generator._get_disordered_sequences(SEQUENCE, [OTHER_SEQUENCE])
    generator._get_disordered_sequences(SEQUENCE, [OTHER_SEQUENCE])
    assert devices == ['cpu', 'cpu', 'mps', 'mps']
    assert devices.inputs[2:] == [[SEQUENCE, OTHER_SEQUENCE], [OTHER_SEQUENCE]]
    assert len(generator._original_disorder_scores) == 2


# ---------------------------------------------------------------------------------------------
# libraries
# ---------------------------------------------------------------------------------------------

def record_calls(monkeypatch, function_name, sequence):
    """Replace a function of create with one that records its keyword arguments and returns the sequence."""
    calls = []

    def generate(*args, **kwargs):
        calls.append(kwargs)
        return sequence

    monkeypatch.setattr(create, function_name, generate)
    return calls


LIBRARIES = {
    'sequence': lambda **kwargs: property_library.generate_property_library(25, FCR_range=0.2, verbose=False, **kwargs),
    'seq_by_fractions': lambda **kwargs: generate_fractions_library(25, fraction_ranges={'E': 0.2}, verbose=False, **kwargs),
    'seq_by_classes': lambda **kwargs: generate_class_library(25, class_ranges={'polar': 0.2}, verbose=False, **kwargs),
    'seq_by_rg': lambda **kwargs: generate_dimensions_library(100, min_rg=25, max_rg=25, verbose=False, **kwargs),
}


@pytest.mark.parametrize('function_name', LIBRARIES)
def test_libraries_pass_the_device_on(monkeypatch, mps_is_there, function_name):
    calls = record_calls(monkeypatch, function_name, 'GS' * 20)
    LIBRARIES[function_name](device='mps')
    assert len(calls) > 0
    assert all(call['device'] == 'mps' for call in calls)


@pytest.mark.parametrize('function_name', LIBRARIES)
def test_libraries_leave_the_device_to_the_default_if_none_is_specified(monkeypatch, function_name):
    calls = record_calls(monkeypatch, function_name, 'GS' * 20)
    LIBRARIES[function_name]()
    assert len(calls) > 0
    assert all('device' not in call for call in calls)


@pytest.mark.parametrize('function_name', LIBRARIES)
def test_libraries_check_the_device_before_making_sequences(monkeypatch, function_name):
    calls = record_calls(monkeypatch, function_name, 'GS' * 20)
    with pytest.raises(GooseInputError, match='Device must be'):
        LIBRARIES[function_name](device='gpu')
    assert calls == []


def test_library_predicts_on_the_device(devices, mps_is_there):
    library = generate_fractions_library(25, fraction_ranges={'E': 0.2}, verbose=False, device='mps')
    assert len(library) == 1
    assert all_predictions_used(devices, 'mps')


# ---------------------------------------------------------------------------------------------
# properties of the SequenceOptimizer
# ---------------------------------------------------------------------------------------------

def make_properties(**kwargs):
    return [FractionDisorder(target_value=0.9, **kwargs), FractionDisorder(target_sequence=SEQUENCE, **kwargs),
            MatchSequenceDisorder(SEQUENCE, **kwargs)]


@pytest.mark.parametrize(('kwargs', 'device'), [({}, 'cpu'), ({'device': None}, 'cpu'), ({'device': 'mps'}, 'mps'), ({'device': 'MPS'}, 'mps')])
def test_disorder_properties_predict_on_their_device(devices, mps_is_there, kwargs, device):
    proteins = [sparrow.Protein(SEQUENCE), sparrow.Protein(OTHER_SEQUENCE)]
    for prop in make_properties(**kwargs):
        assert prop.device == device
        prop.calculate(proteins[0])
        prop.calculate_batch(proteins)
    # The disorder of a target sequence is predicted on the device as well (for FractionDisorder when the
    # property is made, for MatchSequenceDisorder with the first calculation). That is 2 predictions for
    # the property with a target value and 3 for each property with a target sequence.
    assert devices == [device] * 8


@pytest.mark.parametrize('make', [lambda device: FractionDisorder(target_value=0.9, device=device),
                                  lambda device: MatchSequenceDisorder(SEQUENCE, device=device)])
def test_disorder_properties_check_their_device(monkeypatch, make):
    with pytest.raises(GooseInputError, match='Device must be'):
        make('gpu')
    monkeypatch.setattr(torch.backends.mps, 'is_available', lambda: False)
    with pytest.raises(GooseInputError, match='MPS is not available'):
        make('mps')


def test_device_of_a_property_is_kept_when_it_is_copied_or_saved(mps_is_there):
    for prop in make_properties(device='mps'):
        assert prop.get_init_args()['device'] == 'mps'
        assert type(prop).from_init_args(prop.get_init_args()).device == 'mps'
        assert pickle.loads(pickle.dumps(prop)).device == 'mps'
    for prop in make_properties():
        assert type(prop).from_init_args(prop.get_init_args()).device == 'cpu'


def test_arguments_that_were_saved_without_a_device_use_the_default_device():
    for prop in make_properties():
        saved = prop.get_init_args()
        del saved['device']
        assert type(prop).from_init_args(saved).device == 'cpu'


def test_subclass_that_does_not_set_a_device_predicts_on_the_default_device(devices):
    # the __init__ of the disorder property is skipped in both classes, so no device is set
    class MyFractionDisorder(FractionDisorder):
        def __init__(self, target_value):
            self.disorder_cutoff = 0.4
            super(FractionDisorder, self).__init__(target_value=target_value)

    class MyMatchSequenceDisorder(MatchSequenceDisorder):
        def __init__(self, target_sequence):
            self.target_disorder = None
            super(MatchSequenceDisorder, self).__init__(target_value=0.0, target_sequence=target_sequence)

    proteins = [sparrow.Protein(SEQUENCE), sparrow.Protein(OTHER_SEQUENCE)]
    for prop in (MyFractionDisorder(0.8), MyMatchSequenceDisorder(SEQUENCE)):
        prop.calculate(proteins[0])
        prop.calculate_batch(proteins)
    # two predictions for the first property, and the target sequence as well for the second
    assert devices == ['cpu'] * 5


@pytest.mark.parametrize(('kwargs', 'device'), [({}, 'cpu'), ({'device': 'mps'}, 'mps')])
def test_optimizer_predicts_disorder_on_the_device_of_its_properties(devices, mps_is_there, kwargs, device):
    optimizer = goose.SequenceOptimizer(target_length=40, max_iterations=5, seed=3)
    optimizer.add_property(goose.FractionDisorder, target_value=1.0, tolerance=0.01, **kwargs)
    optimizer.add_property(goose.MatchSequenceDisorder, target_sequence=SEQUENCE[:40], tolerance=0.01, **kwargs)
    assert len(optimizer.run()) == 40
    assert all_predictions_used(devices, device)
    del devices[:]
    assert len(optimizer.run(num_sequences=2)) == 2
    assert all_predictions_used(devices, device)


def test_properties_of_one_optimizer_can_use_different_devices(devices, mps_is_there):
    optimizer = goose.SequenceOptimizer(target_length=40, max_iterations=3, seed=3)
    optimizer.add_property(goose.FractionDisorder, target_value=1.0, tolerance=0.01, device='mps')
    optimizer.add_property(goose.MatchSequenceDisorder, target_sequence=SEQUENCE[:40], tolerance=0.01)
    optimizer.run()
    assert set(devices) == {'cpu', 'mps'}


# ---------------------------------------------------------------------------------------------
# a GPU that is really there
# ---------------------------------------------------------------------------------------------

@pytest.mark.skipif(not torch.backends.mps.is_available(), reason='needs MPS')
def test_predictions_on_mps_give_the_scores_of_the_cpu():
    proteins = [sparrow.Protein(SEQUENCE), sparrow.Protein(OTHER_SEQUENCE)]
    on_cpu = MatchSequenceDisorder(SEQUENCE[::-1]).calculate_batch(proteins)
    on_mps = MatchSequenceDisorder(SEQUENCE[::-1], device='mps').calculate_batch(proteins)
    # the scores of metapredict are rounded to 4 digits, and can differ by one step between devices
    assert np.allclose(on_cpu, on_mps, atol=2e-4)
    assert isinstance(create.sequence(40, device='mps'), str)
    assert isinstance(create.variant(SEQUENCE, 'constant_properties', device='mps'), str)
