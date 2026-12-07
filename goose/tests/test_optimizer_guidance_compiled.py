"""Coverage for the compiled (numba) code that finds the substitutions of the guided candidates
(goose.backend.optimizer_guidance.good_substitutions).

The compiled code has to find exactly the substitutions that the numpy code finds, so that a run of the
SequenceOptimizer gives the same sequence with and without numba. The tests here run the same call with
and without the compiled code and compare the two."""

import random
import sys
import types

import numpy as np
import pytest

from goose.backend import fast_kappa, optimizer_guidance
from goose.backend.optimizer_guidance import CompositionModel
from goose.backend.optimizer_properties import FCR, NCPR, SCD, Complexity, Hydrophobicity, Kappa
from goose.optimize import SequenceOptimizer


needs_numba = pytest.mark.skipif(not fast_kappa.NUMBA_AVAILABLE, reason='numba is not installed')

AMINO_ACIDS = list('LMAVIQNSTDEKRFWYPHGC')
# numpy adds up 8 or more values of a 1D array in another order than one after the other, and it does so
# in blocks of 128 values, so numbers of properties on both sides of 8 and of 128 are tried
NUMBERS_OF_PROPERTIES = [1, 2, 3, 4, 5, 7, 8, 9, 12, 17, 40, 130]


def random_case(seed, number_of_properties):
    """A model with random predictions, and a sequence that is some way off the targets of the model.
    Returns the model and the arguments of choose_substitutions without the random number generator."""
    rng = np.random.default_rng(seed)
    pick = random.Random(seed)
    length = pick.choice([20, 60, 100, 300])
    shape = (len(AMINO_ACIDS), number_of_properties)
    kind = pick.choice(['any number', 'steps', 'both'])
    # values in steps (as FCR and NCPR have) give many substitutions that are exactly as good as each other
    steps = rng.integers(-2, 3, size=shape) / length
    any_number = rng.normal(size=shape) * rng.uniform(0.001, 2.0, size=number_of_properties)
    coefficients = {'any number': any_number, 'steps': steps, 'both': np.where(rng.random(shape) < 0.5, steps, any_number)}[kind]
    # the model is not trusted for some of the properties
    trust = np.where(rng.random(number_of_properties) < 0.2, 0.0, rng.uniform(0.25, 1.0, size=number_of_properties))
    # one property is always predicted and always counts towards the error, so that there is something to find
    kept = pick.randrange(number_of_properties)
    trust[kept] = trust[kept] or 0.7
    constraints = [pick.choice(['exact', 'exact', 'minimum', 'maximum']) for _ in range(number_of_properties)]
    targets = rng.normal(size=number_of_properties)
    model = CompositionModel(AMINO_ACIDS, length, constraints, targets.tolist())
    model._coefficients = coefficients
    model._trusted_coefficients = np.ascontiguousarray(coefficients * trust)
    model._is_predicted = np.abs(model._trusted_coefficients).sum(axis=0) > 0

    if pick.random() < 0.7:
        # a few substitutions of one amino acid by another away from the targets, so that there is something to find
        first, second = pick.sample(range(len(AMINO_ACIDS)), 2)
        away = (model._trusted_coefficients[first] - model._trusted_coefficients[second]) * pick.randrange(1, 5)
        values = targets + away + rng.normal(size=number_of_properties) * pick.choice([0.0, 0.0, 1e-4, 0.01])
    else:
        values = targets + rng.normal(size=number_of_properties) * rng.choice([0.0, 0.01, 0.3, 3.0], size=number_of_properties)
    factors = rng.uniform(0.2, 5.0, size=number_of_properties)
    ignored = pick.randrange(number_of_properties)
    if pick.random() < 0.2 and ignored != kept:
        factors[ignored] = 0.0
    tolerances = rng.choice([0.0, 0.0, 1e-3, 0.05, 0.5], size=number_of_properties)
    counts = rng.multinomial(length, rng.dirichlet(np.ones(len(AMINO_ACIDS)) * pick.choice([0.2, 1.0, 5.0]))).tolist()
    # some positions can not be changed
    available = list(counts)
    if pick.random() < 0.4:
        for _ in range(pick.randrange(1, 12)):
            amino_acid = pick.randrange(len(AMINO_ACIDS))
            available[amino_acid] = max(0, available[amino_acid] - pick.randrange(1, 4))
    max_substitutions = pick.choice([0, 1, 2, 5, 10, 10, 25])
    is_allowed = None
    if pick.random() < 0.3:
        most = [count + 2 for count in counts]
        least = [max(0, count - 2) for count in counts]

        def is_allowed(counts, replaced, replacement):
            return counts[replaced] - 1 >= least[replaced] and counts[replacement] + 1 <= most[replacement]

    return model, (counts, values.tolist(), factors.tolist(), tolerances.tolist(), available, max_substitutions), is_allowed


def chosen(use_numba, model, arguments, is_allowed, seed):
    """The substitutions that are chosen with the compiled code switched on or off, and the state of the
    random number generator after they were chosen."""
    previous = fast_kappa.USE_NUMBA
    fast_kappa.USE_NUMBA = use_numba
    rng = random.Random(seed)
    # nothing is kept from an earlier call with these arguments
    model._chosen_for = None
    try:
        with np.errstate(all='ignore'):
            result = model.choose_substitutions(*arguments, rng, is_allowed=is_allowed)
    finally:
        fast_kappa.USE_NUMBA = previous
    return result, rng.getstate()


def variable_of(function, name):
    """the value of a variable of the function that `function` was made in"""
    return function.__closure__[function.__code__.co_freevars.index(name)].cell_contents


def same_numbers(first, second):
    """every number is the same down to the last bit (and what is not a number in one array is not one in the other)"""
    return first.shape == second.shape and np.array_equal(first, second, equal_nan=True)


def finders_of(model, arguments):
    """the numpy function and the compiled function that find the substitutions for a sequence, and which properties they use"""
    counts, values, factors, tolerances, available, _ = arguments
    values, factors = np.array(values, dtype=float), np.array(factors, dtype=float)
    tolerances = np.array(tolerances, dtype=float)
    tolerances = np.where(tolerances > 0, tolerances, optimizer_guidance.ERROR_WITHOUT_TOLERANCE)
    is_used = model._is_predicted & (factors != 0)
    with_numpy = model._good_substitutions_with_numpy(values, factors, tolerances, available, is_used)
    with_numba = model._good_substitutions_with_numba(values, factors, tolerances, available, is_used)
    return with_numpy, with_numba, is_used


# ----------------------------------------------------------------------------------------
# the same substitutions
# ----------------------------------------------------------------------------------------

@needs_numba
@pytest.mark.parametrize('number_of_properties', NUMBERS_OF_PROPERTIES)
def test_compiled_code_chooses_the_same_substitutions(number_of_properties):
    series_found = 0
    for seed in range(60):
        model, arguments, is_allowed = random_case(seed, number_of_properties)
        with_numpy = chosen(False, model, arguments, is_allowed, seed)
        with_numba = chosen(True, model, arguments, is_allowed, seed)
        # the same substitutions, and the same random numbers were used to choose them
        assert with_numba == with_numpy, seed
        series_found += bool(with_numpy[0][1])
    # the cases are of use: substitutions are chosen in a good part of them
    assert series_found >= 20


@needs_numba
@pytest.mark.parametrize('number_of_properties', NUMBERS_OF_PROPERTIES)
def test_compiled_code_predicts_the_same_errors(number_of_properties):
    """The lists of substitutions can be the same while the errors behind them differ in the last digits.
    Such a difference would change a list sooner or later, so the errors themselves are compared too."""
    steps = 0
    for seed in range(40):
        model, arguments, _ = random_case(1000 + seed, number_of_properties)
        with_numpy, with_numba, is_used = finders_of(model, arguments)
        pick = random.Random(seed)
        chosen_substitution = None
        for _ in range(6):
            with np.errstate(all='ignore'):
                candidates = with_numpy(chosen_substitution)
            assert with_numba(chosen_substitution) == candidates, seed
            if not candidates:
                break
            # the predicted error of the sequence after every substitution, and the values of the properties
            assert same_numbers(variable_of(with_numba, 'errors_after'), variable_of(with_numpy, 'errors_after')), seed
            assert same_numbers(variable_of(with_numba, 'values')[is_used], variable_of(with_numpy, 'values')), seed
            chosen_substitution = divmod(pick.choice(candidates), len(AMINO_ACIDS))
            steps += 1
    # the cases are of use: the errors of many steps were compared
    assert steps >= 50


def arguments_of_the_compiled_functions(model, arguments):
    """the arrays that the compiled functions are called with for a model and the arguments of choose_substitutions"""
    counts, values, factors, tolerances, available, _ = arguments
    factors = np.array(factors, dtype=float)
    tolerances = np.array(tolerances, dtype=float)
    tolerances = np.where(tolerances > 0, tolerances, optimizer_guidance.ERROR_WITHOUT_TOLERANCE)
    is_used = model._is_predicted & (factors != 0)
    of_properties = (is_used, model._is_exact, model._signs, model._targets, factors, tolerances)
    return np.array(values, dtype=float), np.array(available, dtype=np.int64), of_properties


@needs_numba
def test_compiled_functions_give_the_same_as_plain_python():
    """Without numba, the compiled functions are ordinary Python functions. They are not used then, but they
    are the same calculation, so they have to give what the compiled functions give."""
    compiled = (optimizer_guidance.weighted_errors, fast_kappa.pairwise_sum, optimizer_guidance.good_substitutions)
    plain = tuple(function.py_func for function in compiled)
    found = 0
    for seed in range(40):
        model, arguments, _ = random_case(2000 + seed, random.Random(seed).choice([1, 3, 6, 9, 20]))
        results = []
        for weighted_errors, pairwise_sum, good_substitutions in (compiled, plain):
            values, available, of_properties = arguments_of_the_compiled_functions(model, arguments)
            terms, errors_after, good = np.zeros(len(values)), np.zeros((20, 20)), np.zeros(400, dtype=np.int64)
            number_of_terms = weighted_errors(values, *of_properties, terms)
            current_error = pairwise_sum(terms, 0, number_of_terms)
            numbers = [int(number_of_terms)]
            chosen_substitution = (-1, -1)
            for _ in range(3):
                number = good_substitutions(model._trusted_coefficients, *of_properties, values, available, current_error,
                                            *chosen_substitution, 0.5, 1e-12, errors_after, good)
                numbers.append(int(number))
                if number == 0:
                    break
                chosen_substitution = divmod(int(good[number // 2]), 20)
            results.append((numbers, np.array([current_error]), terms[:number_of_terms], values, available, errors_after,
                            good[:numbers[-1]].copy()))
        assert results[0][0] == results[1][0]
        for from_compiled, from_plain in zip(results[0][1:], results[1][1:]):
            assert same_numbers(from_compiled, from_plain), seed
        found += len(results[0][0]) > 2
    assert found >= 10


@needs_numba
@pytest.mark.parametrize('what', ['value that is not a number', 'infinite value', 'prediction that is not a number',
                                  'infinite prediction', 'negative factor'])
def test_unusual_numbers_give_the_same_result(what):
    for seed in range(30):
        model, arguments, is_allowed = random_case(3000 + seed, random.Random(seed).choice([1, 4, 9]))
        counts, values, factors, tolerances, available, max_substitutions = arguments
        used = [i for i in range(len(values)) if model._is_predicted[i]] or [0]
        where = used[seed % len(used)]
        if what == 'value that is not a number':
            values[where] = float('nan')
        elif what == 'infinite value':
            values[where] = float('inf') if seed % 2 else float('-inf')
        elif what == 'prediction that is not a number':
            model._trusted_coefficients[seed % 20, where] = float('nan')
        elif what == 'infinite prediction':
            model._trusted_coefficients[seed % 20, where] = float('inf')
        else:
            factors[where] = -factors[where] if factors[where] else -1.0
        assert chosen(True, model, arguments, is_allowed, seed) == chosen(False, model, arguments, is_allowed, seed), seed


@needs_numba
def test_error_of_the_sequence_is_added_up_in_the_same_order(monkeypatch):
    """The numpy code adds up the error of the sequence as a 1D array, which numpy does not do one value after
    the other, and the errors after the substitutions one property after the other. With eight or more
    properties, the two sums of the same numbers can differ in the last digit. A substitution that changes
    nothing then looks like a very small improvement, or like a very small step back. Both are far below
    SMALLEST_IMPROVEMENT, so nothing is chosen for it, but without that limit it shows whether the compiled
    code adds up in the same order as the numpy code."""
    monkeypatch.setattr(optimizer_guidance, 'SMALLEST_IMPROVEMENT', 0.0)
    number_of_properties = 12
    numbers_chosen = set()
    for seed in range(60):
        rng = np.random.default_rng(seed)
        model = CompositionModel(AMINO_ACIDS, 100, ['exact'] * number_of_properties, [0.0] * number_of_properties)
        # one more residue of any amino acid changes the properties in the same way, so no substitution changes anything
        coefficients = np.tile(rng.normal(size=number_of_properties), (len(AMINO_ACIDS), 1))
        model._coefficients = coefficients
        model._trusted_coefficients = coefficients.copy()
        model._is_predicted = np.ones(number_of_properties, dtype=bool)
        counts = [5] * len(AMINO_ACIDS)
        arguments = (counts, rng.normal(size=number_of_properties).tolist(), rng.uniform(0.5, 2.0, size=number_of_properties).tolist(),
                     [0.0] * number_of_properties, counts, 0)
        with_numpy = chosen(False, model, arguments, None, seed)
        assert chosen(True, model, arguments, None, seed) == with_numpy, seed
        numbers_chosen.add(len(with_numpy[0][0]))
    # every substitution looks like an improvement in some of the cases, and none does in the others
    assert numbers_chosen == {0, 380}


@needs_numba
def test_neither_code_changes_its_arguments():
    for use_numba in (False, True):
        for seed in range(20):
            model, arguments, is_allowed = random_case(4000 + seed, 5)
            counts, values, factors, tolerances, available, max_substitutions = arguments
            arrays = [np.array(values), np.array(factors), np.array(tolerances)]
            before = [array.copy() for array in arrays], list(counts), list(available), model._trusted_coefficients.copy()
            previous = fast_kappa.USE_NUMBA
            fast_kappa.USE_NUMBA = use_numba
            try:
                model._choose(counts, *arrays, available, max_substitutions, random.Random(seed), is_allowed, model._is_predicted)
            finally:
                fast_kappa.USE_NUMBA = previous
            assert all(same_numbers(array, copy) for array, copy in zip(arrays, before[0]))
            assert (counts, available) == before[1:3]
            assert same_numbers(model._trusted_coefficients, before[3])


# ----------------------------------------------------------------------------------------
# whole runs
# ----------------------------------------------------------------------------------------

def run_of(setup, seed, use_numba):
    """the result of one run of the optimizer with the compiled code switched on or off"""
    previous = fast_kappa.USE_NUMBA
    fast_kappa.USE_NUMBA = use_numba
    try:
        kwargs = dict(seed=seed, verbose=False, max_iterations=150)
        if setup == 'fraction ranges':
            kwargs['aa_fraction_ranges'] = {'K': (0.05, 0.2), 'E': (0.05, 0.15), 'G': (0.0, 0.1)}
        if setup == 'fixed positions':
            kwargs['fixed_positions'] = {0: 'M', 7: 'W', 8: 'W', 40: 'K'}
        optimizer = SequenceOptimizer(80, **kwargs)
        if setup == 'many steps':
            # targets that are not reached, so that long series of substitutions are made in every iteration
            optimizer.add_property(Hydrophobicity, target_value=3.0, weight=2.0)
            optimizer.add_property(FCR, target_value=0.3)
            optimizer.add_property(SCD, target_value=2.0)
            optimizer.add_property(Complexity, target_value=0.8)
        else:
            optimizer.add_property(Hydrophobicity, target_value=3.1, tolerance=0.02)
            optimizer.add_property(FCR, target_value=0.3, tolerance=0.005)
            optimizer.add_property(NCPR, target_value=0.1, tolerance=0.005)
            optimizer.add_property(Kappa, target_value=0.25, tolerance=0.02)
        sequence = optimizer.run()
        model = optimizer._guided_model
        return sequence, optimizer.iteration, optimizer.best_error, model.number_of_fits, model.trust.tolist()
    finally:
        fast_kappa.USE_NUMBA = previous


@needs_numba
@pytest.mark.parametrize('setup', ['tolerances', 'many steps', 'fraction ranges', 'fixed positions'])
def test_runs_are_the_same_with_compiled_code(setup):
    for seed in (1, 2, 3):
        assert run_of(setup, seed, True) == run_of(setup, seed, False)


# ----------------------------------------------------------------------------------------
# when the compiled code is used
# ----------------------------------------------------------------------------------------

def test_numpy_code_is_used_when_compiled_code_is_switched_off(monkeypatch):
    monkeypatch.setattr(fast_kappa, 'USE_NUMBA', False)

    def fail(*args, **kwargs):
        raise AssertionError('compiled code was called')

    monkeypatch.setattr(optimizer_guidance, 'good_substitutions', fail)
    found = 0
    for seed in range(10):
        model, arguments, is_allowed = random_case(seed, 4)
        found += bool(model.choose_substitutions(*arguments, random.Random(seed), is_allowed=is_allowed)[1])
    assert found


@needs_numba
def test_compiled_code_is_used_when_it_is_switched_on(monkeypatch):
    monkeypatch.setattr(fast_kappa, 'USE_NUMBA', True)
    calls = []
    compiled = optimizer_guidance.good_substitutions

    def counting(*args):
        # the substitution that was chosen before the call
        calls.append(args[10:12])
        return compiled(*args)

    def fail(*args, **kwargs):
        raise AssertionError('numpy code was called')

    monkeypatch.setattr(optimizer_guidance, 'good_substitutions', counting)
    monkeypatch.setattr(CompositionModel, '_good_substitutions_with_numpy', fail)
    for seed in range(10):
        model, arguments, is_allowed = random_case(seed, 4)
        calls.clear()
        _, series = model.choose_substitutions(*arguments, random.Random(seed), is_allowed=is_allowed)
        if series:
            # the first call is for the sequence as it is, and every call after it gets the substitution before it
            assert calls[0] == (-1, -1)
            assert calls[1:] == series[:len(calls) - 1]
            assert len(series) - 1 <= len(calls) - 1 <= len(series)


@needs_numba
def test_compiled_functions_are_compiled_for_one_kind_of_arguments():
    """numba compiles a function again for every new combination of the types of its arguments, which takes
    about half a second each time. For an array, the type includes how it is laid out in memory. The model
    always calls the compiled functions with the same kinds of arrays."""
    for setup in ('tolerances', 'many steps', 'fraction ranges', 'fixed positions'):
        run_of(setup, 1, True)
    for seed in range(20):
        model, arguments, is_allowed = random_case(seed, 1 + seed % 9)
        chosen(True, model, arguments, is_allowed, seed)
    for function in (optimizer_guidance.weighted_errors, optimizer_guidance.good_substitutions):
        assert len(function.signatures) == 1, function.signatures
    # the predictions of a fitted model are stored row after row
    assert optimizer_guidance.good_substitutions.signatures[0][0].layout == 'C'
    model = CompositionModel(AMINO_ACIDS, 30, ['exact', 'maximum'], [1.0, 2.0])
    sequences = [''.join(random.Random(seed).choices(AMINO_ACIDS, k=30)) for seed in range(40)]
    model.queue_sequences(sequences, [[float(sequence.count('K')), float(sequence.count('E'))] for sequence in sequences])
    model.fit()
    assert model._trusted_coefficients.flags.c_contiguous and model._trusted_coefficients.dtype == np.float64


@needs_numba
def test_compiled_functions_only_call_compiled_functions_of_their_own_file():
    """numba keeps compiled code on disk, and compiles a function again when the file that it is in changes.
    It does not notice a change to a compiled function in another file that the function calls, and would go
    on using the old version of that function. So the compiled functions here only call each other
    (pairwise_sum of fast_kappa is called from Python)."""
    compiled = {name: value for name, value in vars(optimizer_guidance).items() if hasattr(value, 'py_func')}
    assert set(compiled) == {'_weighted_error', 'weighted_errors', 'good_substitutions'}
    for name, function in compiled.items():
        python_function = function.py_func
        for used in python_function.__code__.co_names:
            value = python_function.__globals__.get(used)
            # the only module that is used is numpy
            assert not isinstance(value, types.ModuleType) or value is np, (name, used)
            if hasattr(value, 'py_func'):
                assert value.py_func.__module__ == optimizer_guidance.__name__, (name, used)


@needs_numba
def test_no_python_code_runs_inside_the_compiled_functions():
    """An interrupt (Ctrl-C) is handled the next time that Python code runs, and a compiled function that hands
    arrays back to Python can end it with a SystemError (see goose.backend.fast_kappa). The compiled functions
    here write to arrays that are passed in and return a number."""
    for seed in range(50):
        model, arguments, _ = random_case(seed, 4)
        values, available, of_properties = arguments_of_the_compiled_functions(model, arguments)
        terms, errors_after, good = np.zeros(len(values)), np.zeros((20, 20)), np.zeros(400, dtype=np.int64)
        current_error = fast_kappa.pairwise_sum(terms, 0, optimizer_guidance.weighted_errors(values, *of_properties, terms))
        function_arguments = {
            'weighted_errors': (values, *of_properties, terms),
            'good_substitutions': (model._trusted_coefficients, *of_properties, values, available, current_error, -1, -1,
                                   0.5, 1e-12, errors_after, good),
        }
        # A case where substitutions are found, so that all of good_substitutions runs. These calls also
        # compile (or load) the functions before the calls that are watched.
        if optimizer_guidance.good_substitutions(*function_arguments['good_substitutions']) > 0:
            break
    # every compiled function that is called from Python is checked
    assert set(function_arguments) == {name for name, value in vars(optimizer_guidance).items()
                                       if hasattr(value, 'py_func') and not name.startswith('_')}
    for name, arguments_of_function in function_arguments.items():
        function = getattr(optimizer_guidance, name)
        python_calls = []

        def watch(frame, event, argument):
            if event == 'call':
                python_calls.append(frame.f_code.co_name)

        previous = sys.getprofile()
        sys.setprofile(watch)
        try:
            result = function(*arguments_of_function)
        finally:
            sys.setprofile(previous)
        # numba reports the call of the compiled function itself, but nothing else is called
        assert set(python_calls) <= {name}, (name, python_calls)
        assert isinstance(result, int) and result > 0, name
