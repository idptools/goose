"""Coverage for the compiled (numba) versions of the kappa calculations in goose.backend.fast_kappa.

The compiled code has to return exactly what the numpy code returns that it stands in for: the same
values down to the last bit, the same types, and the same use of the random number generators. Every
test here runs the same call with and without the compiled code and compares the two."""

import pickle
import random
import signal
import subprocess
import sys
import time

import numpy as np
import pytest

from goose.backend import fast_kappa
from goose.backend_property_calculation import calculate_kappa
from goose.backend_property_calculation.calculate_properties_batch import sequences_to_matrices
from goose.backend_property_optimization import minimize_kappa, modify_kappa
from goose.backend_property_optimization.optimize_kappa import optimize_kappa


needs_numba = pytest.mark.skipif(not fast_kappa.NUMBA_AVAILABLE, reason='numba is not installed')


def call(use_numba, function, *args, seed=None, **kwargs):
    """Call a function with the compiled code switched on or off. Returns the result and the state
    of both random number generators after the call."""
    previous = fast_kappa.USE_NUMBA
    fast_kappa.USE_NUMBA = use_numba
    if seed is not None:
        random.seed(seed)
        np.random.seed(seed)
    try:
        result = function(*args, **kwargs)
    finally:
        fast_kappa.USE_NUMBA = previous
    return result, pickle.dumps((random.getstate(), np.random.get_state()))


def identical(first, second):
    """Same values (compared as bytes, so also the last bit of a float), same types and same shapes."""
    if isinstance(first, np.ndarray) or isinstance(second, np.ndarray):
        return (isinstance(first, np.ndarray) and isinstance(second, np.ndarray) and first.shape == second.shape
                and first.dtype == second.dtype and first.tobytes() == second.tobytes())
    if isinstance(first, (list, tuple)):
        return (type(first) is type(second) and len(first) == len(second)
                and all(identical(a, b) for a, b in zip(first, second)))
    return type(first) is type(second) and first == second


def random_ternary(rng, rows, length, dtype=np.int8):
    """Sequences of 1, -1 and 0 with a random fraction of charged residues and a random share of each sign."""
    charged = rng.uniform(0.0, 1.0)
    share = rng.uniform(0.0, 1.0)
    probabilities = [charged * share, 1 - charged, charged * (1 - share)]
    return rng.choice(np.array([-1, 0, 1]), size=(rows, length), p=probabilities).astype(dtype)


# ----------------------------------------------------------------------------------------
# adding up in the order of numpy
# ----------------------------------------------------------------------------------------

@needs_numba
@pytest.mark.parametrize('number', list(range(0, 20)) + [63, 64, 65, 127, 128, 129, 130, 255, 256, 257, 1000, 4097])
def test_pairwise_sum_is_the_sum_of_numpy(number):
    rng = np.random.default_rng(number)
    for scale in (1.0, 1e-9, 1e9):
        # values of very different sizes, so that the order of the additions shows in the last bits
        values = rng.random(number) * scale * rng.choice([1e-4, 1.0, 1e4], size=number)
        assert float(fast_kappa.pairwise_sum(values, 0, number)).hex() == float(np.sum(values)).hex()
        # a part of an array
        padded = np.concatenate([rng.random(3), values, rng.random(2)])
        assert float(fast_kappa.pairwise_sum(padded, 3, number)).hex() == float(np.sum(values)).hex()


@needs_numba
def test_pairwise_sum_is_the_sum_of_each_row():
    rng = np.random.default_rng(0)
    for columns in (5, 8, 107, 129, 300):
        matrix = rng.random((4, columns))
        row_sums = np.sum(matrix, axis=1)
        for row in range(4):
            assert float(fast_kappa.pairwise_sum(matrix[row], 0, columns)).hex() == float(row_sums[row]).hex()


# ----------------------------------------------------------------------------------------
# kappa
# ----------------------------------------------------------------------------------------

@needs_numba
@pytest.mark.parametrize('length', [6, 7, 12, 50, 100, 121, 122, 123, 201, 400])
def test_kappa_is_the_same_with_compiled_code(length):
    rng = np.random.default_rng(length)
    for rows in (1, 2, 10, 50, 51, 120):
        ternary = random_ternary(rng, rows, length)
        inputs = [(ternary, {'is_ternarized': True}),
                  (ternary.astype(np.int64), {'is_ternarized': True}),
                  (np.asfortranarray(ternary), {'is_ternarized': True}),
                  (ternary[:, ::-1], {'is_ternarized': True}),                   # not contiguous
                  (rng.integers(0, 20, size=(rows, length)), {})]                 # amino acids as numbers
        for matrix, keywords in inputs:
            for flatten in (False, True):
                for flatten_each_window in (False, True):
                    expected, _ = call(False, calculate_kappa.kappa, matrix, flatten=flatten,
                                       flatten_each_window=flatten_each_window, **keywords)
                    compiled, _ = call(True, calculate_kappa.kappa, matrix, flatten=flatten,
                                       flatten_each_window=flatten_each_window, **keywords)
                    assert identical(expected, compiled)


@needs_numba
def test_kappa_of_sequences_without_both_charges_is_the_same_with_compiled_code():
    matrices = [np.zeros((3, 30), dtype=np.int8),                                 # no charges
                np.ones((2, 30), dtype=np.int8),                                  # only positive
                np.array([[1, -1] * 15, [0] * 30, [1] * 30, [-1] * 29 + [1]], dtype=np.int8),
                np.array([[1, -1, 0, 1, -1]], dtype=np.int8)]                     # too short
    for matrix in matrices:
        expected, _ = call(False, calculate_kappa.kappa, matrix, is_ternarized=True)
        compiled, _ = call(True, calculate_kappa.kappa, matrix, is_ternarized=True)
        assert identical(expected, compiled)


def test_normalizations_of_one_composition_are_the_same_as_for_mixed_compositions():
    """The values of sequences that all have the same composition are filled in directly."""
    same_positive, same_negative = np.array([12, 12, 12, 12]), np.array([5, 5, 5, 5])
    mixed_positive, mixed_negative = np.array([12, 7, 12, 12]), np.array([5, 9, 5, 5])
    for ordered_sum in (True, False):
        same = calculate_kappa._composition_normalizations(80, same_positive, same_negative, ordered_sum=ordered_sum)
        mixed = calculate_kappa._composition_normalizations(80, mixed_positive, mixed_negative, ordered_sum=ordered_sum)
        assert same.shape == mixed.shape == (4, 4)
        for column in (0, 2, 3):
            assert same[:, column].tobytes() == mixed[:, column].tobytes()
        assert same[:, 1].tobytes() == same[:, 0].tobytes()


# ----------------------------------------------------------------------------------------
# kappa minimization
# ----------------------------------------------------------------------------------------

@needs_numba
def test_affected_windows_sum_is_the_same_with_compiled_code():
    rng = np.random.default_rng(1)
    for _ in range(3000):
        length = int(rng.choice([6, 7, 8, 10, 11, 12, 15, 30, 100]))
        sequence = rng.choice(np.array([-1, 0, 1], dtype=np.int8), size=length, p=[0.3, 0.4, 0.3])
        window_size = int(rng.choice([5, 6]))
        from_pos, to_pos = int(rng.integers(0, length)), int(rng.integers(0, length))
        overall_asymmetry = float(rng.random())
        expected, _ = call(False, minimize_kappa.calc_affected_windows_fast, sequence, from_pos, to_pos,
                           window_size, overall_asymmetry)
        compiled, _ = call(True, minimize_kappa.calc_affected_windows_fast, sequence, from_pos, to_pos,
                           window_size, overall_asymmetry)
        assert float(expected).hex() == float(compiled).hex()


@needs_numba
def test_best_swap_target_leaves_the_sequence_as_it_was():
    sequence = np.array([1, 1, 1, 0, 0, 0, 0, -1, -1, -1, 0, 0], dtype=np.int8)
    before = sequence.copy()
    candidates = np.array([3, 4, 5, 6, 7, 8, 9, 10, 11])
    improvement, target = fast_kappa.best_swap_target(sequence, 0, candidates, 5, 0.1, 0.0)
    np.testing.assert_array_equal(sequence, before)
    assert target in candidates
    assert improvement > 0.0
    # nothing is better than an improvement that cannot be reached
    assert fast_kappa.best_swap_target(sequence, 0, candidates, 5, 0.1, 1e9) == (1e9, -1)


@needs_numba
@pytest.mark.parametrize('seed', range(12))
def test_kappa_minimization_is_the_same_with_compiled_code(seed):
    rng = np.random.default_rng(seed)
    length = int(rng.choice([10, 20, 50, 100]))
    ternary = random_ternary(rng, int(rng.choice([1, 2, 5])), length)
    fixed_indices = None if seed % 3 else sorted(rng.choice(length, size=length // 10, replace=False).tolist())
    expected = call(False, minimize_kappa.efficient_kappa_minimization, ternary.copy(), 1 + seed % 6,
                    fixed_indices=fixed_indices, seed=seed)
    compiled = call(True, minimize_kappa.efficient_kappa_minimization, ternary.copy(), 1 + seed % 6,
                    fixed_indices=fixed_indices, seed=seed)
    assert identical(expected[0], compiled[0])
    assert expected[1] == compiled[1]


# ----------------------------------------------------------------------------------------
# steps that change kappa, and the kappa optimizer
# ----------------------------------------------------------------------------------------

STEP_FUNCTIONS = {
    'calculate_linear_ncpr (5)': lambda matrix, fixed: modify_kappa.calculate_linear_ncpr(matrix, 5),
    'calculate_linear_ncpr (6)': lambda matrix, fixed: modify_kappa.calculate_linear_ncpr(matrix, 6),
    'decrease_kappa': lambda matrix, fixed: modify_kappa.decrease_kappa(matrix, fixed_indices=fixed),
    'increase_kappa': lambda matrix, fixed: modify_kappa.increase_kappa(matrix, fixed_indices=fixed),
    'increase_kappa_aggressive': lambda matrix, fixed: modify_kappa.increase_kappa_aggressive(matrix, fixed_indices=fixed),
    'increase_kappa_aggressive_single_sequence':
        lambda matrix, fixed: modify_kappa.increase_kappa_aggressive_single_sequence(np.array(matrix)[0], fixed_indices=fixed),
}


@needs_numba
@pytest.mark.parametrize('name', list(STEP_FUNCTIONS))
def test_kappa_steps_are_the_same_with_compiled_code(name):
    function = STEP_FUNCTIONS[name]
    rng = np.random.default_rng(3)
    for trial in range(400):
        length = int(rng.choice([2, 3, 5, 6, 10, 11, 37, 100]))
        rows = int(rng.choice([1, 1, 2, 5]))
        ternary = random_ternary(rng, rows, length)
        kind = trial % 5
        if kind == 1:
            matrix = ternary.astype(np.int64)
        elif kind == 2:
            matrix = np.asfortranarray(ternary)
        elif kind == 3:
            matrix = [row for row in ternary]              # a list of sequences, as the steps return
        elif kind == 4:
            matrix = ternary[:, ::-1]                      # not contiguous
        else:
            matrix = ternary
        fixed = None
        if trial % 4 == 0 and length > 1:
            fixed = sorted(rng.choice(length, size=max(1, length // 5), replace=False).tolist())
        expected = call(False, function, matrix, fixed, seed=trial)
        compiled = call(True, function, matrix, fixed, seed=trial)
        assert identical(expected[0], compiled[0])
        # the random number generators were used in the same way
        assert expected[1] == compiled[1]
        if isinstance(expected[0], np.ndarray):
            assert expected[0].flags.f_contiguous == compiled[0].flags.f_contiguous


@needs_numba
def test_single_random_numbers_are_drawn_like_an_array_of_one():
    """decrease_kappa draws its two random numbers one at a time for a single sequence."""
    for seed in range(50):
        for high in (1, 2, 7, 10, 1000, 70000):
            np.random.seed(seed)
            together = np.random.randint(0, high, size=3).tolist()
            state = np.random.get_state()[1].tobytes()
            np.random.seed(seed)
            assert [np.random.randint(0, high) for _ in range(3)] == together
            assert np.random.get_state()[1].tobytes() == state


@needs_numba
@pytest.mark.parametrize('target', [0.05, 0.12, 0.3, 0.6, 0.95])
def test_kappa_optimizer_is_the_same_with_compiled_code(target):
    rng = np.random.default_rng(int(target * 100))
    for trial in range(6):
        length = int(rng.choice([20, 50, 100]))
        ternary = random_ternary(rng, 5, length)
        letters = np.array(list('GKE'))[np.where(ternary == 1, 1, np.where(ternary == -1, 2, 0))]
        sequences = [''.join(row) for row in letters]
        fixed_indices = None if trial % 3 else [0, 3, length - 1]
        results = []
        for use_numba in (False, True):
            try:
                results.append(call(use_numba, optimize_kappa, sequences_to_matrices(sequences), target,
                                    num_iterations=40, fixed_indices=fixed_indices, seed=trial))
            except ValueError as error:
                # every sequence can be without one of the charges
                results.append((str(error), None))
        assert identical(results[0][0], results[1][0])
        assert results[0][1] == results[1][1]


# ----------------------------------------------------------------------------------------
# interrupting compiled code
# ----------------------------------------------------------------------------------------

def arguments_of_the_compiled_functions():
    """Arguments for one call of every compiled function of fast_kappa that is called from Python."""
    ternary = np.array([[1, 0, -1, 0, 0, 1, 0, -1, 0, 0] * 6] * 4, dtype=np.int8)
    n_sequences, seq_length = ternary.shape
    sequence = ternary[0].copy()
    is_fixed = np.zeros(seq_length, dtype=bool)
    counts = [np.zeros(n_sequences, dtype=np.int64), np.zeros(n_sequences, dtype=np.int64)]
    fast_kappa.charge_counts(ternary, *counts)
    normalizations = calculate_kappa._composition_normalizations(seq_length, *counts, ordered_sum=True)
    lookups = [calculate_kappa._window_asymmetry_lookup(window_size) for window_size in (5, 6)]
    positions = [np.zeros(seq_length, dtype=np.int64), np.zeros(seq_length, dtype=np.int64)]
    return {
        'pairwise_sum': (np.linspace(0.0, 1.0, 300), 0, 300),
        'charge_counts': (ternary, *counts),
        'kappa_of_valid_sequences': (ternary, *normalizations, *lookups, False, True, np.zeros(n_sequences)),
        'affected_windows_sum': (sequence, 3, 20, 5, 0.01),
        'best_swap_target': (sequence, 0, np.array([10, 22, 31]), 5, 0.01, 0.0),
        'swap_candidates': (sequence, 0, 0, 6, is_fixed, *positions),
        'linear_ncpr': (ternary.astype(float), 5, np.zeros((n_sequences, seq_length))),
        'charged_positions': (sequence, 0, 5, is_fixed, False, positions[0]),
        'positions_without_value': (sequence, 0, 30, 1, is_fixed, False, positions[0]),
        'positions_not_fixed': (0, 5, is_fixed, positions[0]),
        'charges_to_move': (sequence, is_fixed, False),
    }


@needs_numba
def test_no_python_code_runs_inside_the_compiled_functions():
    """An interrupt (Ctrl-C) is handled the next time that Python code runs. numba runs Python code when a
    compiled function returns an array, and if the function returns more than one array, an interrupt that
    is handled there ends with a SystemError. The compiled functions write arrays to arrays that are passed
    in, so no Python code runs inside of them and the interrupt is handled after they return."""
    arguments = arguments_of_the_compiled_functions()
    # every compiled function that is called from Python is checked
    assert set(arguments) == {name for name, value in vars(fast_kappa).items()
                              if hasattr(value, 'py_func') and not name.startswith('_')}
    for name, function_arguments in arguments.items():
        function = getattr(fast_kappa, name)
        # compiled (or loaded) before the call that is watched
        function(*function_arguments)
        python_calls = []

        def watch(frame, event, argument):
            if event == 'call':
                python_calls.append(frame.f_code.co_name)

        previous = sys.getprofile()
        sys.setprofile(watch)
        try:
            result = function(*function_arguments)
        finally:
            sys.setprofile(previous)
        # numba reports the call of the compiled function itself, but nothing else is called
        assert set(python_calls) <= {name}, (name, python_calls)
        # the functions return numbers (or nothing), never arrays
        results = result if isinstance(result, tuple) else (result,)
        assert not any(isinstance(value, np.ndarray) for value in results), name


@needs_numba
@pytest.mark.skipif(not hasattr(signal, 'setitimer'), reason='needs a timer signal')
def test_signal_during_compiled_code_is_raised_as_it_is():
    """A signal handler that raises while compiled code runs (as the handler of Ctrl-C does) ends the call
    with the exception that it raises. When charge_counts returned its two arrays, the call ended with a
    SystemError instead."""
    class Interrupted(Exception):
        pass

    def interrupt(signum, frame):
        raise Interrupted()

    # counting the charges of these sequences takes several times longer than the timer below
    ternary = np.zeros((600, 20000), dtype=np.int8)
    ternary[:, ::3] = 1
    ternary[:, 1::7] = -1
    positive, negative = np.zeros(600, dtype=np.int64), np.zeros(600, dtype=np.int64)
    # compiled (or loaded) before the timer is started
    fast_kappa.charge_counts(ternary[:1], positive[:1], negative[:1])
    previous = signal.signal(signal.SIGALRM, interrupt)
    try:
        with pytest.raises(Interrupted):
            signal.setitimer(signal.ITIMER_REAL, 0.001)
            fast_kappa.charge_counts(ternary, positive, negative)
            # only reached if the timer has not run out yet
            time.sleep(2)
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)


# ----------------------------------------------------------------------------------------
# without numba
# ----------------------------------------------------------------------------------------

def test_numpy_code_is_used_when_compiled_code_is_switched_off(monkeypatch):
    monkeypatch.setattr(fast_kappa, 'USE_NUMBA', False)

    def fail(*args, **kwargs):
        raise AssertionError('compiled code was called')

    for name in ('charge_counts', 'kappa_of_valid_sequences', 'affected_windows_sum', 'best_swap_target',
                 'swap_candidates', 'linear_ncpr', 'charged_positions', 'positions_without_value',
                 'positions_not_fixed', 'charges_to_move'):
        monkeypatch.setattr(fast_kappa, name, fail)
    ternary = np.array([[1, 0, -1, 0, 0, 1, 0, -1, 0, 0] * 4], dtype=np.int8)
    assert 0 < calculate_kappa.kappa(ternary, is_ternarized=True)[0] < 1
    np.random.seed(0)
    random.seed(0)
    assert len(modify_kappa.decrease_kappa(ternary)) == 1
    assert len(modify_kappa.increase_kappa_aggressive(ternary)) == 1
    assert minimize_kappa.efficient_kappa_minimization(ternary.copy(), 2).shape == ternary.shape


def test_compiled_code_is_only_used_for_arrays_of_numbers(monkeypatch):
    monkeypatch.setattr(fast_kappa, 'USE_NUMBA', True)
    for dtype in (np.int8, np.int64, np.float64, bool):
        assert fast_kappa.can_be_used_for(np.zeros(4, dtype=dtype))
    assert not fast_kappa.can_be_used_for(np.array([1, 0, -1], dtype=object))
    assert not fast_kappa.can_be_used_for(np.array(['1', '0']))
    assert not fast_kappa.can_be_used_for([1, 0, -1])
    monkeypatch.setattr(fast_kappa, 'USE_NUMBA', False)
    assert not fast_kappa.can_be_used_for(np.zeros(4, dtype=np.int8))


@needs_numba
def test_arrays_that_cannot_be_compiled_for_use_the_numpy_code():
    """An array of Python objects cannot be passed to compiled code, but the numpy code accepts it."""
    ternary = np.array([[1, 0, -1, 0, 0, 1, 0, -1, 0, 0] * 3], dtype=np.int8)
    objects = ternary.astype(object)
    for function in (modify_kappa.decrease_kappa, modify_kappa.increase_kappa_aggressive):
        np.random.seed(4)
        expected = function(ternary)
        np.random.seed(4)
        result = function(objects)
        assert [row.tolist() for row in result] == [row.tolist() for row in expected]
    assert float(minimize_kappa.calc_affected_windows_fast(objects[0], 0, 2, 5, 0.1)) == \
        float(minimize_kappa.calc_affected_windows_fast(ternary[0], 0, 2, 5, 0.1))


def test_goose_works_without_numba():
    """numba is optional. If it cannot be imported, the numpy code is used."""
    code = '\n'.join([
        'import sys',
        "sys.modules['numba'] = None            # makes 'import numba' fail",
        'import warnings',
        "warnings.filterwarnings('ignore')",
        'import random',
        'import numpy as np',
        'from goose.backend import fast_kappa',
        'from goose.backend_property_calculation.calculate_kappa import kappa',
        'from goose.backend_property_optimization.optimize_kappa import optimize_kappa',
        'from goose.backend_property_calculation.calculate_properties_batch import sequences_to_matrices',
        'assert not fast_kappa.NUMBA_AVAILABLE and not fast_kappa.USE_NUMBA',
        'ternary = np.array([[1, 0, -1, 0, 0, 1, 0, -1, 0, 0] * 4], dtype=np.int8)',
        'value = kappa(ternary, is_ternarized=True)[0]',
        '# the functions of fast_kappa can still be called as plain Python',
        'positive, negative = np.zeros(1, dtype=np.int64), np.zeros(1, dtype=np.int64)',
        'fast_kappa.charge_counts(ternary, positive, negative)',
        'assert positive[0] == 8 and negative[0] == 8',
        'random.seed(1); np.random.seed(1)',
        "optimized = optimize_kappa(sequences_to_matrices(['GKGEGGKGEG' * 4] * 3), 0.5, num_iterations=200)",
        'print(repr(float(value)), optimized)',
    ])
    without_numba = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, timeout=300)
    assert without_numba.returncode == 0, without_numba.stderr[-2000:]

    # the same calls in this process (with numba if it is installed) give the same results
    ternary = np.array([[1, 0, -1, 0, 0, 1, 0, -1, 0, 0] * 4], dtype=np.int8)
    value = calculate_kappa.kappa(ternary, is_ternarized=True)[0]
    random.seed(1)
    np.random.seed(1)
    optimized = optimize_kappa(sequences_to_matrices(['GKGEGGKGEG' * 4] * 3), 0.5, num_iterations=200)
    assert without_numba.stdout.strip().splitlines()[-1] == f'{float(value)!r} {optimized}'
