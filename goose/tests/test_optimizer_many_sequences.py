"""Coverage for making several sequences at the same time with SequenceOptimizer.run (num_sequences and
num_processes): the runs go forward together in one process, and they can be divided over worker processes
(goose.backend.optimizer_many_runs).

The tests at the end start worker processes. Each of them takes a few seconds, because every worker process
imports GOOSE."""

import logging
import multiprocessing
import os
import pickle
import random
import sys
import types

import pytest
import sparrow
import torch
from finches.frontend.mpipi_frontend import Mpipi_frontend

from goose.backend import optimizer_many_runs
from goose.backend.optimizer_properties import (
    FCR, NCPR, CustomProperty, Hydrophobicity, Kappa, MeanSelfEpsilon, RadiusOfGyration,
)
from goose.optimize import ATTEMPTS_FOR_DIFFERENT_SEQUENCES, SequenceOptimizer


LENGTH = 60
STARTING_SEQUENCE = 'MSEDKQRTYHLNVAIGPKWFSDEEKRKSGSNQTPQGSDEERKKSGSTPQNAEDKRSGTPQ'


class CountAlanine(CustomProperty):
    """A property that is defined in a file that worker processes can import."""

    def calculate_raw_value(self, protein):
        return float(protein.sequence.count('A'))


class RecordingKappa(Kappa):
    """Kappa that keeps how many sequences each of its batches had."""
    batch_sizes = []

    def calculate_raw_value_batch(self, proteins):
        RecordingKappa.batch_sizes.append(len(proteins))
        return Kappa.calculate_raw_value_batch(self, proteins)


class TorchThreads(CustomProperty):
    """The value does not matter. It keeps the number of threads that PyTorch had when it was calculated."""
    threads_seen = set()

    def calculate_raw_value(self, protein):
        TorchThreads.threads_seen.add(torch.get_num_threads())
        return float(protein.sequence.count('G'))


class FailsInWorkerProcess(CustomProperty):
    """Raises an error when it is calculated in a worker process."""

    def calculate_raw_value(self, protein):
        if multiprocessing.parent_process() is not None:
            raise ValueError('this property can not be calculated in a worker process')
        return float(protein.sequence.count('A'))


class StopsWorkerProcess(CustomProperty):
    """Ends the worker process that calculates it, as a crash would."""

    def calculate_raw_value(self, protein):
        if multiprocessing.parent_process() is not None:
            os._exit(3)
        return float(protein.sequence.count('A'))


def simple_properties(optimizer):
    optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05)
    optimizer.add_property(FCR, target_value=0.3, tolerance=0.01)
    optimizer.add_property(NCPR, target_value=0.1, tolerance=0.01)
    optimizer.add_property(Kappa, target_value=0.3, tolerance=0.03)


def kappa_without_tolerance(optimizer):
    # without a tolerance the run uses every iteration
    optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05)
    optimizer.add_property(Kappa, target_value=0.25)


def profile_properties(optimizer):
    optimizer.add_property(Hydrophobicity, calculate_as_linear_profile=True, target_sequence=STARTING_SEQUENCE, window_size=9,
                           tolerance=0.3)
    optimizer.add_property(FCR, target_value=0.3, tolerance=0.01)


def dimension_properties(optimizer):
    optimizer.add_property(RadiusOfGyration, target_value=20.0, tolerance=0.3)
    optimizer.add_property(FCR, target_value=0.3, tolerance=0.01)


def alanine_properties(optimizer):
    optimizer.add_property(CountAlanine, target_value=5, tolerance=0.5)
    optimizer.add_property(FCR, target_value=0.3, tolerance=0.01)


# name -> (function that adds the properties, settings of the optimizer, starting sequence)
PROBLEMS = {
    'simple': (simple_properties, {}, None),
    'kappa without tolerance': (kappa_without_tolerance, {'max_iterations': 40}, None),
    'linear profile': (profile_properties, {'max_iterations': 150}, None),
    'network': (dimension_properties, {}, None),
    'custom property': (alanine_properties, {}, None),
    'composition limits': (simple_properties, {'aa_fraction_ranges': {'W': 0.0, 'C': 0.0, 'G': (0.05, 0.15), 'P': (0.05, 0.1)}}, None),
    'fixed positions': (simple_properties, {'fixed_positions': {0: 'M', 10: 'W', 30: 'C', 59: 'E'}}, None),
    'starting sequence': (simple_properties, {}, STARTING_SEQUENCE),
}


def make_optimizer(problem='simple', seed=1, **settings):
    add_properties, problem_settings, starting_sequence = PROBLEMS[problem]
    settings = {**problem_settings, **settings}
    settings.setdefault('verbose', False)
    optimizer = SequenceOptimizer(LENGTH, seed=seed, **settings)
    add_properties(optimizer)
    if starting_sequence is not None:
        optimizer.set_initial_sequence(starting_sequence)
    return optimizer


def seeds_of_runs(seed, number):
    """the seeds that the runs of run(num_sequences=number) get from an optimizer with this seed"""
    rng = random.Random(seed)
    return [rng.getrandbits(64) for _ in range(number)]


def messages_of(optimizer):
    """keeps what the optimizer prints from here on (its logger does not pass messages on to other loggers)"""
    messages = []

    class Keep(logging.Handler):
        def emit(self, record):
            messages.append(record.getMessage())
    optimizer.logger.addHandler(Keep())
    return messages


def test_run_returns_one_sequence_as_before():
    sequence = make_optimizer().run()
    assert isinstance(sequence, str) and len(sequence) == LENGTH
    assert make_optimizer().run(num_sequences=1) == sequence
    # one run makes the same sequence with num_processes (see test_optimizer_run_with_processes.py)
    assert make_optimizer().run(num_sequences=1, num_processes=4) == sequence


def test_num_sequences_gives_that_many_different_sequences():
    optimizer = make_optimizer()
    sequences = optimizer.run(num_sequences=8)
    assert isinstance(sequences, list) and len(sequences) == 8
    assert len(set(sequences)) == 8
    for sequence in sequences:
        assert len(sequence) == LENGTH
        protein = sparrow.Protein(sequence)
        for prop in optimizer.properties:
            assert prop.calculate(protein)[1] <= prop._tolerance + 1e-9


@pytest.mark.parametrize('problem', list(PROBLEMS))
def test_each_sequence_is_the_one_that_its_run_makes_on_its_own(problem):
    # every run is an optimizer with its own seed. It makes the same sequence when the candidates of the
    # other runs are calculated in the same calls. (With a network, a value can differ in the last digits with
    # the number of sequences that are predicted at once, which is rare enough for the runs of this test.)
    together = make_optimizer(problem, seed=3).run(num_sequences=5)
    separate = [make_optimizer(problem, seed=seed).run() for seed in seeds_of_runs(3, 5)]
    assert together == separate


def test_the_same_seed_gives_the_same_sequences():
    first = make_optimizer(seed=4).run(num_sequences=5)
    assert make_optimizer(seed=4).run(num_sequences=5) == first
    assert not set(make_optimizer(seed=5).run(num_sequences=5)) & set(first)


def test_another_call_gives_other_sequences():
    optimizer = make_optimizer(seed=4)
    first = optimizer.run(num_sequences=4)
    second = optimizer.run(num_sequences=4)
    assert len(set(first + second)) == 8


def test_sequences_without_a_seed_are_different():
    sequences = make_optimizer(seed=None).run(num_sequences=4)
    assert len(set(sequences)) == 4


def test_fixed_positions_and_composition_limits_hold_for_every_sequence():
    for sequence in make_optimizer('fixed positions').run(num_sequences=5):
        assert (sequence[0], sequence[10], sequence[30], sequence[59]) == ('M', 'W', 'C', 'E')
    for sequence in make_optimizer('composition limits').run(num_sequences=5):
        assert 'W' not in sequence and 'C' not in sequence
        assert 0.05 - 1e-9 <= sequence.count('G') / LENGTH <= 0.15 + 1e-9
        assert 0.05 - 1e-9 <= sequence.count('P') / LENGTH <= 0.1 + 1e-9


def test_fixed_positions_that_are_given_as_indices_are_taken_from_the_starting_sequence():
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False, fixed_positions=[0, 1, 2])
    simple_properties(optimizer)
    optimizer.set_initial_sequence(STARTING_SEQUENCE)
    for sequence in optimizer.run(num_sequences=3):
        assert sequence[:3] == STARTING_SEQUENCE[:3]


def test_fixed_positions_that_can_not_be_copied():
    # a generator can only be read once, and it can not be copied or pickled
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False, fixed_positions=(index for index in (0, 1, 2)))
    simple_properties(optimizer)
    optimizer.set_initial_sequence(STARTING_SEQUENCE)
    run_copy = optimizer._copy_for_run(3)
    assert run_copy.fixed_positions == [0, 1, 2] and run_copy.get_fixed_positions() == optimizer.get_fixed_positions()
    payloads, reason = optimizer_many_runs.pickle_for_workers(run_copy, [[1], [2]])
    assert reason is None and len(payloads) == 2
    for sequence in optimizer.run(num_sequences=3):
        assert sequence[:3] == STARTING_SEQUENCE[:3]
    # positions that were given with their residues are kept as a dict
    run_copy = make_optimizer('fixed positions')._copy_for_run(3)
    assert run_copy.fixed_positions == {0: 'M', 10: 'W', 30: 'C', 59: 'E'}


def test_a_starting_sequence_that_already_meets_every_target_is_an_error():
    optimizer = make_optimizer()
    optimizer.set_initial_sequence(optimizer.run())
    # one run returns the starting sequence, so several runs can not return different sequences
    with pytest.raises(RuntimeError, match='Only 1 of the 3 different sequences'):
        optimizer.run(num_sequences=3)


def test_a_run_that_ends_with_the_sequence_of_another_run_is_made_again(monkeypatch):
    optimizer = make_optimizer()
    calls = []
    new_sequences = iter('CDEFGHIK')

    def results_with_repeats(seeds, num_processes, show_progress):
        calls.append((len(seeds), num_processes, show_progress))
        if len(calls) == 1:
            return [('A', 5, True), ('B', 5, True), ('A', 5, True), ('B', 5, True)]
        if len(calls) == 2:
            # one of the two runs that were made again ends with a sequence that is already there
            return [('B', 5, True), (next(new_sequences), 5, True)]
        return [(next(new_sequences), 5, True) for _ in seeds]
    monkeypatch.setattr(optimizer, '_run_copies', results_with_repeats)
    assert optimizer.run(num_sequences=4, num_processes=2) == ['A', 'B', 'D', 'C']
    # the first call makes all runs, the calls after it only the runs that ended with a sequence that was already made
    assert calls == [(4, 2, True), (2, 1, False), (1, 1, False)]


def test_it_is_an_error_if_the_sequences_stay_the_same(monkeypatch):
    optimizer = make_optimizer()
    calls = []

    def always_the_same(seeds, num_processes, show_progress):
        calls.append(len(seeds))
        return [('A', 5, True) for _ in seeds]
    monkeypatch.setattr(optimizer, '_run_copies', always_the_same)
    with pytest.raises(RuntimeError, match='Only 1 of the 3 different sequences'):
        optimizer.run(num_sequences=3)
    assert calls == [3] + [2] * ATTEMPTS_FOR_DIFFERENT_SEQUENCES


@pytest.mark.parametrize('arguments', [
    {'num_sequences': 0}, {'num_sequences': -2}, {'num_sequences': 2.0}, {'num_sequences': True}, {'num_sequences': '3'},
    {'num_processes': 0}, {'num_processes': 1.5}, {'num_processes': False}, {'num_processes': None},
])
def test_numbers_that_are_not_integers_of_at_least_1_are_errors(arguments):
    with pytest.raises(ValueError, match='must be an integer that is at least 1'):
        make_optimizer().run(**arguments)


def test_an_optimizer_without_properties_is_an_error():
    with pytest.raises(ValueError, match='No properties'):
        SequenceOptimizer(LENGTH, verbose=False).run(num_sequences=3)


def test_the_optimizer_itself_does_not_run():
    optimizer = make_optimizer()
    optimizer.run(num_sequences=3)
    # the runs are made by copies. What describes a run of the optimizer itself is not changed.
    assert optimizer.best_sequence == '' and optimizer.iteration == 0
    assert optimizer.get_cache_statistics()['cache_misses'] == 0
    # one run afterwards is an ordinary run
    assert len(optimizer.run()) == LENGTH and optimizer.iteration > 0


def test_a_copy_for_a_run_shares_the_properties_and_nothing_that_changes():
    optimizer = make_optimizer('fixed positions')
    optimizer.run()
    run_copy = optimizer._copy_for_run(7)
    assert all(mine is theirs for mine, theirs in zip(optimizer.properties, run_copy.properties))
    assert run_copy.properties is not optimizer.properties
    assert run_copy.logger is optimizer.logger
    # the copy starts without the sequences that the optimizer evaluated, and does not print
    assert run_copy._raw_property_cache == {} and run_copy._sequence_id_map == {}
    assert optimizer._raw_property_cache and run_copy.verbose is False
    for name in ('property_scales', 'normalization_factors', 'best_error_history', '_elite_pool', '_sideways_tabu', '_fixed_map'):
        assert getattr(run_copy, name) is not getattr(optimizer, name)
    assert run_copy._fixed_map == optimizer._fixed_map
    before = (optimizer.best_sequence, optimizer.iteration, dict(optimizer.property_scales), optimizer._rng.getstate())
    run_copy.run()
    assert before == (optimizer.best_sequence, optimizer.iteration, dict(optimizer.property_scales), optimizer._rng.getstate())


@pytest.mark.parametrize('problem', ['simple', 'kappa without tolerance'])
def test_a_copy_does_not_depend_on_what_the_optimizer_did_before(problem):
    new = make_optimizer(problem)
    used = make_optimizer(problem)
    used.run()
    used.run(num_sequences=2)
    assert used._copy_for_run(7).run() == new._copy_for_run(7).run() == make_optimizer(problem, seed=7).run()


def test_the_candidates_of_all_runs_are_calculated_in_one_call():
    RecordingKappa.batch_sizes = []
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False, max_iterations=10)
    optimizer.add_property(RecordingKappa, target_value=0.2)
    optimizer.run(num_sequences=6)
    # the starting candidates of all runs, then (after the first candidates) the new candidates of 6 runs in every call
    assert RecordingKappa.batch_sizes[0] == 6 * optimizer.num_starting_candidates
    assert len(RecordingKappa.batch_sizes) == 1 + 10
    assert all(6 * 3 <= size <= 6 * optimizer.num_candidates for size in RecordingKappa.batch_sizes[1:])


def test_more_runs_than_fit_in_one_group_are_made_in_groups(monkeypatch):
    in_one_group = make_optimizer('kappa without tolerance').run(num_sequences=7)
    monkeypatch.setattr(optimizer_many_runs, 'RUNS_TOGETHER', 3)
    RecordingKappa.batch_sizes = []
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False, max_iterations=40)
    optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05)
    optimizer.add_property(RecordingKappa, target_value=0.25)
    assert optimizer.run(num_sequences=7) == in_one_group
    # three groups with 2, 2 and 3 runs: the first call of a group has the starting candidates of its runs
    assert sorted(RecordingKappa.batch_sizes, reverse=True)[:3] == [300, 200, 200]


@pytest.fixture
def two_pytorch_threads():
    """PyTorch has 2 threads during the test, so that it shows if the number is changed or not put back."""
    threads = torch.get_num_threads()
    torch.set_num_threads(2)
    yield
    torch.set_num_threads(threads)


def test_pytorch_uses_one_thread_while_several_sequences_are_made(two_pytorch_threads):
    TorchThreads.threads_seen = set()
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False, max_iterations=5)
    optimizer.add_property(TorchThreads, target_value=10)
    optimizer.run(num_sequences=3)
    assert TorchThreads.threads_seen == {1}
    assert torch.get_num_threads() == 2
    # one run is not changed
    TorchThreads.threads_seen = set()
    optimizer.run()
    assert TorchThreads.threads_seen == {2}


def test_the_number_of_threads_is_put_back_after_an_error(two_pytorch_threads):
    class Fails(CustomProperty):
        def calculate_raw_value(self, protein):
            raise ValueError('can not be calculated')
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False)
    optimizer.add_property(Fails, target_value=1)
    with pytest.raises(ValueError, match='can not be calculated'):
        optimizer.run(num_sequences=3)
    assert torch.get_num_threads() == 2


def test_what_is_printed_for_several_sequences():
    optimizer = make_optimizer(verbose=True)
    messages = messages_of(optimizer)
    optimizer.run(num_sequences=4)
    text = '\n'.join(messages)
    assert 'Making 4 sequences at the same time' in text
    assert 'Sequences made: 4' in text
    assert 'Sequences with all properties satisfied: 4/4' in text
    assert 'Iterations of each run' in text
    # the runs themselves do not print
    assert 'Optimized sequence' not in text


def test_progress_counts_the_iterations_of_all_runs():
    optimizer = make_optimizer('kappa without tolerance')
    reports = []
    results = optimizer_many_runs.run_in_groups(optimizer, [0, 1, 2], lambda iterations, finished: reports.append((iterations, finished)))
    # every run used all of its iterations, because kappa has no tolerance and is not met exactly
    assert [result[1:] for result in results] == [(40, False)] * 3
    # one report for the starting candidates and one for each iteration. A run that is finished counts as all of its iterations.
    assert reports[0] == (0, 0) and reports[1] == (3, 0)
    assert reports[-1] == (3 * 40, 3)
    assert reports == sorted(reports)


def test_a_run_that_stops_early_counts_as_all_of_its_iterations():
    optimizer = make_optimizer()
    reports = []
    results = optimizer_many_runs.run_in_groups(optimizer, [0, 1, 2, 3], lambda iterations, finished: reports.append((iterations, finished)))
    assert all(result[1] < optimizer.max_iterations and result[2] for result in results)
    assert reports[-1] == (4 * optimizer.max_iterations, 4)


def test_a_model_that_a_property_loaded_itself_is_not_pickled():
    prop = MeanSelfEpsilon(target_value=-0.2)
    protein = sparrow.Protein(STARTING_SEQUENCE)
    value = prop.calculate(protein)
    assert prop._loaded_model is not None
    copy_of_property = pickle.loads(pickle.dumps(prop))
    # the copy loads the model again when it needs it, and the property keeps its model
    assert copy_of_property._loaded_model is None and prop._loaded_model is not None
    assert copy_of_property.calculate(protein) == value
    assert copy_of_property._loaded_model is not None


def test_a_property_with_a_model_that_was_passed_in_can_not_be_used_in_worker_processes(monkeypatch):
    def not_called(payloads, report=None):
        raise AssertionError('worker processes were started')
    monkeypatch.setattr(optimizer_many_runs, 'run_in_processes', not_called)

    def interaction_optimizer(**kwargs):
        optimizer = SequenceOptimizer(LENGTH, seed=2, verbose=True, max_iterations=3, num_starting_candidates=5)
        optimizer.add_property(MeanSelfEpsilon, target_value=-0.2, tolerance=0.01, **kwargs)
        return optimizer
    optimizer = interaction_optimizer(preloaded_model=Mpipi_frontend())
    # the copy of the property would have to use the same model, and a model can not be pickled
    payloads, reason = optimizer_many_runs.pickle_for_workers(optimizer._copy_for_run(0), [[1], [2]])
    assert payloads is None and 'can not be pickled' in reason
    # the sequences are made in this process, and that is said
    messages = messages_of(optimizer)
    sequences = optimizer.run(num_sequences=2, num_processes=2)
    assert any('made in one process' in message for message in messages)
    monkeypatch.undo()
    assert sequences == interaction_optimizer().run(num_sequences=2)


def test_a_property_that_worker_processes_can_not_find_is_made_in_this_process(monkeypatch):
    def not_called(payloads, report=None):
        raise AssertionError('worker processes were started')
    monkeypatch.setattr(optimizer_many_runs, 'run_in_processes', not_called)

    class DefinedInAFunction(CustomProperty):
        def calculate_raw_value(self, protein):
            return float(protein.sequence.count('A'))

    def local_optimizer():
        optimizer = SequenceOptimizer(LENGTH, seed=2, verbose=False)
        optimizer.add_property(DefinedInAFunction, target_value=5, tolerance=0.5)
        return optimizer
    assert local_optimizer().run(num_sequences=3, num_processes=3) == local_optimizer().run(num_sequences=3)


def test_what_is_found_by_its_name_in_the_main_module(monkeypatch):
    in_main = type('DefinedInMain', (), {})
    in_main.__module__ = '__main__'
    monkeypatch.setattr(sys.modules['__main__'], 'DefinedInMain', in_main, raising=False)
    for protocol in range(0, pickle.HIGHEST_PROTOCOL + 1):
        assert optimizer_many_runs._uses_main_module(pickle.dumps(in_main(), protocol=protocol))
        assert optimizer_many_runs._uses_main_module(pickle.dumps([1, {'a': in_main}], protocol=protocol))
        assert not optimizer_many_runs._uses_main_module(pickle.dumps(make_optimizer()._copy_for_run(0), protocol=protocol))
        assert not optimizer_many_runs._uses_main_module(pickle.dumps(['__main__ and more', '__main__.py'], protocol=protocol))


def test_a_property_of_a_notebook_can_not_be_used_in_worker_processes(monkeypatch):
    # in a notebook the main module is not a file, so a worker process can not import it
    notebook = types.ModuleType('__main__')
    monkeypatch.setitem(sys.modules, '__main__', notebook)
    in_notebook = type('CountGlycine', (CustomProperty,), {'calculate_raw_value': lambda self, protein: float(protein.sequence.count('G'))})
    in_notebook.__module__ = '__main__'
    notebook.CountGlycine = in_notebook

    def notebook_optimizer(**settings):
        optimizer = SequenceOptimizer(LENGTH, seed=2, **settings)
        optimizer.add_property(in_notebook, target_value=5, tolerance=0.5)
        return optimizer
    optimizer = notebook_optimizer(verbose=True)
    payloads, reason = optimizer_many_runs.pickle_for_workers(optimizer._copy_for_run(0), [[1], [2]])
    assert payloads is None and 'notebook' in reason
    messages = messages_of(optimizer)
    sequences = optimizer.run(num_sequences=3, num_processes=3)
    assert any('made in one process' in message and 'notebook' in message for message in messages)
    assert sequences == notebook_optimizer(verbose=False).run(num_sequences=3)
    # the properties of GOOSE are found by worker processes in a notebook too
    payloads, reason = optimizer_many_runs.pickle_for_workers(make_optimizer()._copy_for_run(0), [[1], [2]])
    assert reason is None and len(payloads) == 2
    # a script is a file that worker processes import, so they find what it defines
    notebook.__file__ = 'a_script.py'
    payloads, reason = optimizer_many_runs.pickle_for_workers(optimizer._copy_for_run(0), [[1], [2]])
    assert reason is None and len(payloads) == 2


def test_every_worker_process_gets_every_nth_run(monkeypatch):
    seen = {}

    def results_of_seeds(payloads, report=None):
        seed_groups = [pickle.loads(payload)[1] for payload in payloads]
        seen['groups'] = seed_groups
        return [[(f'sequence of {seed}', 1, True) for seed in seeds] for seeds in seed_groups]
    monkeypatch.setattr(optimizer_many_runs, 'run_in_processes', results_of_seeds)
    sequences = make_optimizer(seed=6).run(num_sequences=7, num_processes=3)
    seeds = seeds_of_runs(6, 7)
    assert seen['groups'] == [seeds[0::3], seeds[1::3], seeds[2::3]]
    # the sequences are in the order of the runs, whichever process made them
    assert sequences == [f'sequence of {seed}' for seed in seeds]
    # never more processes than sequences
    make_optimizer(seed=6).run(num_sequences=2, num_processes=5)
    assert len(seen['groups']) == 2


def test_run_can_not_start_worker_processes_while_a_worker_process_imports_the_script(monkeypatch):
    # what multiprocessing sets while a new process imports the script that started it
    monkeypatch.setattr(multiprocessing.current_process(), '_inheriting', True, raising=False)
    with pytest.raises(RuntimeError, match='while a worker process was importing this script'):
        make_optimizer().run(num_sequences=2, num_processes=2)


# ---- tests that start worker processes ----

def test_worker_processes_make_the_same_sequences_as_one_process():
    # 'custom property' has a property of this file, which the worker processes import
    optimizer = make_optimizer('custom property', seed=3, verbose=True)
    messages = messages_of(optimizer)
    in_processes = optimizer.run(num_sequences=5, num_processes=2)
    assert in_processes == make_optimizer('custom property', seed=3).run(num_sequences=5)
    assert len(set(in_processes)) == 5
    assert 'Sequences with all properties satisfied: 5/5' in '\n'.join(messages)
    assert not multiprocessing.active_children()


def test_an_error_in_a_worker_process_is_raised_here():
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False)
    optimizer.add_property(FailsInWorkerProcess, target_value=5, tolerance=0.5)
    with pytest.raises(ValueError, match='can not be calculated in a worker process') as raised:
        optimizer.run(num_sequences=2, num_processes=2)
    # where it happened in the worker process is kept
    assert 'calculate_raw_value' in str(raised.value.__cause__)
    assert not multiprocessing.active_children()


def test_a_worker_process_that_stops_is_an_error():
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False)
    optimizer.add_property(StopsWorkerProcess, target_value=5, tolerance=0.5)
    with pytest.raises(RuntimeError, match=r'stopped before it returned its sequences \(exit code 3\)'):
        optimizer.run(num_sequences=2, num_processes=2)
    assert not multiprocessing.active_children()
