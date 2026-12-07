"""Coverage for one run of SequenceOptimizer.run with worker processes (one sequence and num_processes above 1):
the run stays in this process, and worker processes calculate the properties that are calculated one sequence
at a time (goose.backend.optimizer_many_runs.PropertyWorkers).

Most tests use threads of this process in the place of worker processes, so that they do not wait for processes
to start, and a clock that only goes forward when a test says so. The tests at the end start worker processes.
Each of them takes a few seconds, because every worker process imports GOOSE."""

import logging
import multiprocessing
import os
import random
import re
import sys
import threading
import types

import pytest
import sparrow
from finches.frontend.mpipi_frontend import Mpipi_frontend

from goose.backend import optimizer_many_runs
from goose.backend.optimizer_many_runs import PropertyWorkers
from goose.backend.optimizer_properties import (
    FCR, NCPR, SCD, SHD, Complexity, CustomProperty, Hydrophobicity, Kappa, MatchSelfIntermap, MeanSelfEpsilon,
    RadiusOfGyration,
)
from goose.optimize import SequenceOptimizer


LENGTH = 60
STARTING_SEQUENCE = 'MSEDKQRTYHLNVAIGPKWFSDEEKRKSGSNQTPQGSDEERKKSGSTPQNAEDKRSGTPQ'


class Clock:
    """The time that the code under test sees. It only changes when a test (or TakesTime) changes it."""

    def __init__(self):
        self.now = 100.0

    def perf_counter(self):
        return self.now


CLOCK = Clock()


class CountAlanine(CustomProperty):
    """A property that is defined in a file that worker processes can import."""

    def calculate_raw_value(self, protein):
        return float(protein.sequence.count('A'))


class TakesTime(CustomProperty):
    """Counts alanine. Each calculation moves the clock of the tests forward by the time it is said to take."""
    # the time of each of the next calculations (the last one is also the time of every calculation after it)
    seconds = [0.0]

    def calculate_raw_value(self, protein):
        seconds = TakesTime.seconds.pop(0) if len(TakesTime.seconds) > 1 else TakesTime.seconds[0]
        CLOCK.now += seconds
        return float(protein.sequence.count('A'))


class RecordingKappa(Kappa):
    """Kappa that keeps how many sequences each of its batches had, and which thread calculated them."""
    batch_sizes = []
    threads = set()

    def calculate_raw_value_batch(self, proteins):
        RecordingKappa.batch_sizes.append(len(proteins))
        RecordingKappa.threads.add(threading.current_thread())
        return Kappa.calculate_raw_value_batch(self, proteins)


class FailsOutsideMainThread(CustomProperty):
    """Raises an error when a thread that stands in for a worker process calculates it."""

    def calculate_raw_value(self, protein):
        if threading.current_thread() is not threading.main_thread():
            raise ValueError('this property can not be calculated by a worker')
        return float(protein.sequence.count('A'))


class FailsAtTenthCalculation(CustomProperty):
    """Raises the error of the class at its tenth calculation in this process."""
    error = ValueError
    calculations = 0

    def calculate_raw_value(self, protein):
        if threading.current_thread() is threading.main_thread():
            FailsAtTenthCalculation.calculations += 1
            if FailsAtTenthCalculation.calculations == 10:
                raise FailsAtTenthCalculation.error('the tenth calculation')
        return float(protein.sequence.count('A'))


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


class WorkerThread:
    """Stands in for a worker process: a thread of this process that answers as a worker process does."""

    def __init__(self, payload, answer=optimizer_many_runs._answer_requests, wait_for=None):
        self.requests, self.sender = multiprocessing.Pipe(duplex=False)
        self.receiver, self.answers = multiprocessing.Pipe(duplex=False)
        self.exitcode = 3
        self.terminated = False
        self._answer = answer
        # the thread does not answer anything before this is set (a process that is still starting)
        self._wait_for = wait_for
        self._thread = threading.Thread(target=self._work, args=(payload,), daemon=True)
        self._thread.start()

    def _work(self, payload):
        if self._wait_for is not None:
            self._wait_for.wait()
        self._answer(payload, self.requests, self.answers)
        # what the end of a process does
        self.answers.close()

    def is_alive(self):
        return self._thread.is_alive()

    def terminate(self):
        self.terminated = True
        # a thread can not be stopped from outside: it stops when it is told that there are no more sequences
        if self._wait_for is not None:
            self._wait_for.set()
        try:
            self.sender.send(None)
        except OSError:
            pass

    def join(self, timeout=None):
        self._thread.join(timeout)


@pytest.fixture
def clock(monkeypatch):
    CLOCK.now = 100.0
    TakesTime.seconds = [0.0]
    monkeypatch.setattr(optimizer_many_runs, 'time', types.SimpleNamespace(perf_counter=CLOCK.perf_counter))
    return CLOCK


@pytest.fixture
def worker_threads(monkeypatch):
    """threads take the place of worker processes. Gives the list of the ones that were started."""
    started = []

    def start(payload):
        worker = WorkerThread(payload)
        started.append(worker)
        return worker, worker.sender, worker.receiver
    monkeypatch.setattr(optimizer_many_runs, '_start_property_worker', start)
    return started


@pytest.fixture
def workers_always_used(monkeypatch):
    """
    worker processes are started whatever the properties take, the run waits until they are ready, and they
    calculate every step that has at least two sequences. Gives the list of the PropertyWorkers that started them.
    """
    monkeypatch.setattr(optimizer_many_runs, 'SECONDS_SAVED_TO_USE_WORKERS', -1.0)
    monkeypatch.setattr(optimizer_many_runs, 'SECONDS_OF_RUN_TO_START_WORKERS', -1.0)
    started = []
    start = PropertyWorkers._start

    def start_and_wait(self, sequence):
        started.append(self)
        start(self, sequence)
        self.wait_until_ready()
    monkeypatch.setattr(PropertyWorkers, '_start', start_and_wait)
    return started


@pytest.fixture
def workers_of_runs(monkeypatch):
    """the PropertyWorkers that each run made (None for a run that can not use worker processes)"""
    made = []
    make = SequenceOptimizer._make_property_workers

    def make_and_keep(self, num_processes):
        workers = make(self, num_processes)
        made.append(workers)
        return workers
    monkeypatch.setattr(SequenceOptimizer, '_make_property_workers', make_and_keep)
    return made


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


def alanine_properties(optimizer):
    optimizer.add_property(CountAlanine, target_value=5, tolerance=0.5)
    optimizer.add_property(FCR, target_value=0.3, tolerance=0.01)


def kappa_first_properties(optimizer):
    # a property that this process calculates, before and between the ones that worker processes calculate
    optimizer.add_property(Kappa, target_value=0.3, tolerance=0.03)
    optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05)
    optimizer.add_property(RadiusOfGyration, target_value=20.0, tolerance=0.5)
    optimizer.add_property(FCR, target_value=0.3, tolerance=0.01)


def interaction_properties(optimizer):
    # the properties of FINCHES load a model at their first calculation, here and in every worker
    optimizer.add_property(MeanSelfEpsilon, target_value=-0.2)
    optimizer.add_property(SCD, target_value=1.0, tolerance=0.5)
    optimizer.add_property(Kappa, target_value=0.3, tolerance=0.05)


# name -> (function that adds the properties, settings of the optimizer, starting sequence)
PROBLEMS = {
    'simple': (simple_properties, {}, None),
    'kappa without tolerance': (kappa_without_tolerance, {'max_iterations': 40}, None),
    'kappa first': (kappa_first_properties, {}, None),
    'linear profile': (profile_properties, {'max_iterations': 150}, None),
    'custom property': (alanine_properties, {}, None),
    'interactions': (interaction_properties, {'max_iterations': 25}, None),
    'composition limits': (simple_properties, {'aa_fraction_ranges': {'W': 0.0, 'C': 0.0, 'G': (0.05, 0.15), 'P': (0.05, 0.1)}}, None),
    'fixed positions': (simple_properties, {'fixed_positions': {0: 'M', 10: 'W', 30: 'C', 59: 'E'}}, None),
    'starting sequence': (simple_properties, {}, STARTING_SEQUENCE),
    'more candidates': (simple_properties, {'num_candidates': 9, 'num_swap_candidates': 3}, None),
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


def messages_of(optimizer):
    """keeps what the optimizer prints from here on (its logger does not pass messages on to other loggers)"""
    messages = []

    class Keep(logging.Handler):
        def emit(self, record):
            messages.append(record.getMessage())
    optimizer.logger.addHandler(Keep())
    return messages


def random_sequences(number, seed=0):
    rng = random.Random(seed)
    return [''.join(rng.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(LENGTH)) for _ in range(number)]


def proteins_of(sequences):
    return [sparrow.Protein(sequence) for sequence in sequences]


def new_workers(properties, num_processes=3, sequences_in_iteration=5, iterations=1000):
    payload, reason = optimizer_many_runs.pickle_properties_for_workers(properties)
    assert reason is None
    return PropertyWorkers(payload, num_processes, sequences_in_iteration, iterations)


def started_workers(properties, seconds_for_sequence=1.0, **settings):
    """worker processes that were started because the properties take this long, and that are ready"""
    workers = new_workers(properties, **settings)
    workers._seconds_for_sequence = seconds_for_sequence
    workers._decide(STARTING_SEQUENCE)
    workers.wait_until_ready()
    return workers


def two_properties():
    return [CountAlanine(target_value=5), Hydrophobicity(target_value=3.0)]


# ---- whether worker processes are started ----

def test_worker_processes_are_started_if_the_properties_take_long(clock, worker_threads):
    properties = [TakesTime(target_value=5)]
    TakesTime.seconds = [0.004]
    workers = new_workers(properties, num_processes=3)
    sequences = random_sequences(4)
    # nothing is decided before enough sequences were timed
    values = workers.calculate_here(properties, proteins_of(sequences[:2]))
    assert not worker_threads and workers.description().startswith('not used (too few sequences')
    values_of_more = workers.calculate_here(properties, proteins_of(sequences[2:]))
    assert len(worker_threads) == 3
    assert workers._seconds_for_sequence == pytest.approx(0.004)
    # the values are the ones of the properties, whether the calculations are timed or not
    assert [values[0] + values_of_more[0]] == optimizer_many_runs.calculate_one_at_a_time(properties, proteins_of(sequences))
    assert workers.calculate_here(properties, proteins_of(sequences)) == [values[0] + values_of_more[0]]
    workers.close()
    assert all(worker.terminated and not worker.is_alive() for worker in worker_threads)


def test_no_more_worker_processes_than_sequences_in_an_iteration(clock, worker_threads):
    properties = [TakesTime(target_value=5)]
    TakesTime.seconds = [0.004]
    workers = new_workers(properties, num_processes=8, sequences_in_iteration=5)
    workers.calculate_here(properties, proteins_of(random_sequences(3)))
    assert len(worker_threads) == 5
    workers.close()


def test_the_fastest_calculation_decides(clock, worker_threads):
    # the first calculation of a property can take much longer than the ones after it (it loads a model)
    properties = [TakesTime(target_value=5)]
    TakesTime.seconds = [0.5, 0.00002, 0.00001]
    workers = new_workers(properties)
    workers.calculate_here(properties, proteins_of(random_sequences(3)))
    assert workers._seconds_for_sequence == pytest.approx(0.00001)
    assert not worker_threads
    assert workers.description().startswith('not started (the properties that they can calculate take 10 microseconds')


@pytest.mark.parametrize('seconds, num_processes, started', [
    # 5 sequences in 5 worker processes save the time of 4 sequences, in 2 worker processes the time of 2
    (0.0004, 5, True), (0.0002, 5, False), (0.0006, 2, True), (0.0004, 2, False),
])
def test_worker_processes_are_not_started_if_they_would_not_save_time_in_an_iteration(clock, worker_threads, monkeypatch,
                                                                                    seconds, num_processes, started):
    monkeypatch.setattr(optimizer_many_runs, 'SECONDS_SAVED_TO_USE_WORKERS', 0.001)
    properties = [TakesTime(target_value=5)]
    TakesTime.seconds = [seconds]
    # enough iterations for the run to take long
    workers = new_workers(properties, num_processes=num_processes, iterations=10**6)
    workers.calculate_here(properties, proteins_of(random_sequences(3)))
    assert bool(worker_threads) == started
    if not started:
        assert 'too little for worker processes to save time' in workers.description()
        # nothing is sent to worker processes that were not started
        assert workers.send(random_sequences(5)) is False
    workers.close()


@pytest.mark.parametrize('iterations, started', [(300, True), (200, False)])
def test_worker_processes_are_not_started_for_a_run_that_is_over_before_they_are_ready(clock, worker_threads, monkeypatch,
                                                                                     iterations, started):
    monkeypatch.setattr(optimizer_many_runs, 'SECONDS_OF_RUN_TO_START_WORKERS', 5.0)
    properties = [TakesTime(target_value=5)]
    # 5 sequences in each iteration: 6 seconds with 300 iterations, 4 seconds with 200
    TakesTime.seconds = [0.004]
    workers = new_workers(properties, iterations=iterations)
    workers.calculate_here(properties, proteins_of(random_sequences(3)))
    assert bool(worker_threads) == started
    if not started:
        assert workers.description() == ('not started (they take a few seconds to start, and the properties that they can '
                                         'calculate take at most 4.0 seconds in the whole run)')
    workers.close()


# ---- what worker processes calculate ----

def test_values_of_worker_processes_are_in_the_order_of_the_sequences(worker_threads):
    properties = two_properties()
    workers = started_workers(properties)
    sequences = random_sequences(7)
    assert workers.send(sequences) is True
    # every worker process gets the same number of sequences, or one more
    assert [size for _slot, size in workers._sent] == [2, 2, 3]
    assert workers.receive() == optimizer_many_runs.calculate_one_at_a_time(properties, proteins_of(sequences))
    assert workers.sequences_from_workers == 7
    # fewer sequences than worker processes: one sequence for each
    assert workers.send(sequences[:2]) is True
    assert [size for _slot, size in workers._sent] == [1, 1]
    assert workers.receive() == optimizer_many_runs.calculate_one_at_a_time(properties, proteins_of(sequences[:2]))
    workers.close()


def test_a_step_is_calculated_here_until_two_worker_processes_are_ready(clock, monkeypatch):
    ready = [threading.Event() for _ in range(3)]
    started = []

    def start(payload):
        worker = WorkerThread(payload, wait_for=ready[len(started)])
        started.append(worker)
        return worker, worker.sender, worker.receiver
    monkeypatch.setattr(optimizer_many_runs, '_start_property_worker', start)

    def becomes_ready(number):
        ready[number].set()
        # its answer to the sequence that it was started with has arrived
        assert started[number].receiver.poll(10)
        clock.now += 1.0

    properties = two_properties()
    workers = new_workers(properties)
    workers._seconds_for_sequence = 1.0
    workers._decide(STARTING_SEQUENCE)
    sequences = random_sequences(5)
    here = optimizer_many_runs.calculate_one_at_a_time(properties, proteins_of(sequences))
    assert len(started) == 3
    assert workers.send(sequences) is False
    assert workers.description() == 'not used (they were still starting when the run ended)'
    # one worker process does not calculate anything at the same time as another
    becomes_ready(0)
    assert workers.send(sequences) is False
    becomes_ready(2)
    assert workers.send(sequences) is True
    assert [size for _slot, size in workers._sent] == [2, 3]
    assert workers.receive() == here
    becomes_ready(1)
    assert workers.send(sequences) is True
    assert [size for _slot, size in workers._sent] == [1, 2, 2]
    assert workers.receive() == here
    assert re.fullmatch(r'3 \(ready 3\.0 seconds after the run started, calculated 10 sequences\)', workers.description())
    workers.close()


def test_worker_processes_that_are_starting_are_not_checked_all_the_time(clock, monkeypatch):
    ready = threading.Event()
    started = []

    def start(payload):
        worker = WorkerThread(payload, wait_for=ready)
        started.append(worker)
        return worker, worker.sender, worker.receiver
    monkeypatch.setattr(optimizer_many_runs, '_start_property_worker', start)
    workers = new_workers(two_properties())
    workers._seconds_for_sequence = 1.0
    workers._decide(STARTING_SEQUENCE)
    sequences = random_sequences(5)
    assert workers.send(sequences) is False
    ready.set()
    assert all(worker.receiver.poll(10) for worker in started)
    # they are ready, but it is not time to look at them again
    clock.now += optimizer_many_runs.READY_CHECK_INTERVAL / 2
    assert workers.send(sequences) is False
    clock.now += optimizer_many_runs.READY_CHECK_INTERVAL
    assert workers.send(sequences) is True
    workers.receive()
    workers.close()


def test_a_step_that_worker_processes_would_not_make_faster_is_calculated_here(worker_threads, monkeypatch):
    monkeypatch.setattr(optimizer_many_runs, 'SECONDS_SAVED_TO_USE_WORKERS', 0.001)
    workers = started_workers(two_properties())
    sequences = random_sequences(100)
    # one sequence takes as long in a worker process as here
    assert workers.send(sequences[:1]) is False
    assert workers.send([]) is False
    # 5 sequences in 3 worker processes save the time of 3 sequences, 100 sequences the time of 66
    workers._seconds_for_sequence = 0.0003
    assert workers.send(sequences[:5]) is False
    assert workers.send(sequences) is True
    assert len(workers.receive()[0]) == 100
    workers._seconds_for_sequence = 0.0004
    assert workers.send(sequences[:5]) is True
    workers.receive()
    workers.close()


def test_an_error_in_a_worker_is_raised_here(worker_threads):
    properties = [FailsOutsideMainThread(target_value=5)]
    workers = new_workers(properties)
    workers._seconds_for_sequence = 1.0
    workers._decide(STARTING_SEQUENCE)
    with pytest.raises(ValueError, match='can not be calculated by a worker') as raised:
        workers.wait_until_ready()
    # where it happened is kept
    assert 'This happened in a worker process' in str(raised.value.__cause__)
    assert 'calculate_raw_value' in str(raised.value.__cause__)
    # the worker processes are stopped, and everything is calculated here from then on
    assert all(not worker.is_alive() for worker in worker_threads)
    assert workers.send(random_sequences(5)) is False


def test_a_worker_that_stops_is_an_error(monkeypatch):
    started = []

    def start(payload):
        # ends without an answer, as a process that crashed does
        worker = WorkerThread(payload, answer=lambda payload, requests, answers: None)
        started.append(worker)
        return worker, worker.sender, worker.receiver
    monkeypatch.setattr(optimizer_many_runs, '_start_property_worker', start)
    workers = new_workers(two_properties())
    workers._seconds_for_sequence = 1.0
    workers._decide(STARTING_SEQUENCE)
    with pytest.raises(RuntimeError, match=r'stopped before it returned its values \(exit code 3\)'):
        workers.wait_until_ready()
    assert workers.send(random_sequences(5)) is False


def test_nothing_is_sent_after_the_worker_processes_were_stopped(worker_threads):
    workers = started_workers(two_properties())
    sequences = random_sequences(5)
    assert workers.send(sequences) is True
    workers.receive()
    workers.close()
    assert all(worker.terminated and not worker.is_alive() for worker in worker_threads)
    assert workers.send(sequences) is False
    # how many were ready is still known for what is printed
    assert workers.description().startswith('3 (ready')
    workers.close()


def test_worker_processes_can_not_be_made_while_a_worker_process_imports_the_script(monkeypatch):
    # what multiprocessing sets while a new process imports the script that started it
    monkeypatch.setattr(multiprocessing.current_process(), '_inheriting', True, raising=False)
    with pytest.raises(RuntimeError, match='while a worker process was importing this script'):
        make_optimizer().run(num_processes=2)


# ---- a run with worker processes ----

@pytest.mark.parametrize('problem', list(PROBLEMS))
def test_a_run_makes_the_same_sequence_with_worker_processes(problem, worker_threads, workers_always_used):
    alone = make_optimizer(problem).run()
    optimizer = make_optimizer(problem)
    assert optimizer.run(num_processes=3) == alone
    # the worker processes did calculate sequences of the run
    assert len(workers_always_used) == 1 and workers_always_used[0].sequences_from_workers > 0
    assert len(worker_threads) == 3
    # they are stopped when the run is finished
    assert optimizer._property_workers is None
    assert all(not worker.is_alive() for worker in worker_threads)


def test_a_run_makes_the_same_sequence_if_worker_processes_are_not_started(workers_of_runs, monkeypatch):
    def not_called(payload):
        raise AssertionError('a worker process was started')
    monkeypatch.setattr(optimizer_many_runs, '_start_property_worker', not_called)
    # worker processes never save enough time (the properties of this run take microseconds, so they do not
    # save enough without this either, but the test should not depend on how fast this computer is)
    monkeypatch.setattr(optimizer_many_runs, 'SECONDS_SAVED_TO_USE_WORKERS', 1000.0)
    alone = make_optimizer().run()
    assert workers_of_runs == []
    assert make_optimizer().run(num_processes=4) == alone
    assert len(workers_of_runs) == 1 and workers_of_runs[0].description().startswith('not started (the properties')
    # a run that makes several sequences divides the runs over worker processes instead
    make_optimizer().run(num_sequences=2)
    assert len(workers_of_runs) == 1


def test_one_worker_process_for_every_new_sequence_of_an_iteration(worker_threads, workers_always_used):
    # 8 candidates that are made from the current sequence and 3 swaps
    make_optimizer('more candidates').run(num_processes=20)
    assert len(worker_threads) == 11
    worker_threads.clear()
    # with a composition that can not change, every candidate is a swap already (no swap candidates are added)
    fractions = {aa: STARTING_SEQUENCE.count(aa) / LENGTH for aa in set(STARTING_SEQUENCE)}
    fractions.update({aa: 0.0 for aa in 'ACDEFGHIKLMNPQRSTVWY' if aa not in fractions})
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False, aa_fraction_ranges=fractions, max_iterations=20)
    optimizer.add_property(SCD, target_value=0.0)
    optimizer.add_property(SHD, target_value=3.0)
    optimizer.run(num_processes=20)
    assert len(worker_threads) == 4


def test_properties_that_are_calculated_in_one_call_stay_in_this_process(worker_threads, workers_always_used):
    def recording_optimizer():
        optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False, max_iterations=40)
        optimizer.add_property(Hydrophobicity, target_value=3.0, tolerance=0.05)
        optimizer.add_property(RecordingKappa, target_value=0.25)
        return optimizer
    RecordingKappa.batch_sizes = []
    alone = recording_optimizer().run()
    batch_sizes_alone = RecordingKappa.batch_sizes
    RecordingKappa.batch_sizes, RecordingKappa.threads = [], set()
    assert recording_optimizer().run(num_processes=3) == alone
    assert workers_always_used[0].sequences_from_workers > 0
    # kappa is calculated in the same calls as without worker processes, and by this process
    assert RecordingKappa.batch_sizes == batch_sizes_alone
    assert RecordingKappa.threads == {threading.main_thread()}


def test_a_run_without_properties_for_worker_processes_does_not_use_them(workers_of_runs, monkeypatch):
    def not_called(payload):
        raise AssertionError('a worker process was started')
    monkeypatch.setattr(optimizer_many_runs, '_start_property_worker', not_called)

    def network_optimizer(**settings):
        optimizer = SequenceOptimizer(LENGTH, seed=1, **settings)
        optimizer.add_property(RadiusOfGyration, target_value=20.0, tolerance=0.3)
        optimizer.add_property(Kappa, target_value=0.3, tolerance=0.03)
        return optimizer
    optimizer = network_optimizer(verbose=True)
    messages = messages_of(optimizer)
    sequence = optimizer.run(num_processes=3)
    assert workers_of_runs == [None]
    assert any('does not use worker processes, because all properties' in message for message in messages)
    assert not any('Worker processes:' in message for message in messages)
    assert sequence == network_optimizer(verbose=False).run()


def test_a_run_with_one_new_sequence_in_an_iteration_does_not_use_worker_processes(workers_of_runs):
    optimizer = make_optimizer(verbose=True, num_candidates=2, num_swap_candidates=0)
    messages = messages_of(optimizer)
    sequence = optimizer.run(num_processes=3)
    assert workers_of_runs == [None]
    assert any('fewer than two new sequences' in message for message in messages)
    assert sequence == make_optimizer(num_candidates=2, num_swap_candidates=0).run()
    # two new sequences can be calculated by two worker processes
    assert make_optimizer(num_candidates=2, num_swap_candidates=1)._make_property_workers(3) is not None


def test_properties_that_can_not_be_pickled_are_calculated_here(workers_of_runs, monkeypatch):
    def interaction_optimizer(**kwargs):
        optimizer = SequenceOptimizer(LENGTH, seed=2, verbose=True, max_iterations=3, num_starting_candidates=5)
        optimizer.add_property(MeanSelfEpsilon, target_value=-0.2, tolerance=0.01, **kwargs)
        return optimizer
    # a model that was passed in can not be pickled (see EpsilonProperty.__getstate__)
    optimizer = interaction_optimizer(preloaded_model=Mpipi_frontend())
    messages = messages_of(optimizer)
    sequence = optimizer.run(num_processes=3)
    assert workers_of_runs == [None]
    assert any('does not use worker processes, because one of the properties can not be pickled' in message for message in messages)
    assert sequence == interaction_optimizer().run()
    # a property that loads its model itself can be used
    assert interaction_optimizer()._make_property_workers(3) is not None

    # in a notebook the main module is not a file, so a worker process can not import what it defines
    notebook = types.ModuleType('__main__')
    monkeypatch.setitem(sys.modules, '__main__', notebook)
    in_notebook = type('CountGlycine', (CustomProperty,), {'calculate_raw_value': lambda self, protein: float(protein.sequence.count('G'))})
    in_notebook.__module__ = '__main__'
    notebook.CountGlycine = in_notebook
    optimizer = SequenceOptimizer(LENGTH, seed=2, verbose=True)
    optimizer.add_property(in_notebook, target_value=5, tolerance=0.5)
    messages = messages_of(optimizer)
    assert optimizer._make_property_workers(3) is None
    assert any('does not use worker processes' in message and 'notebook' in message for message in messages)
    # the properties of GOOSE are found by worker processes in a notebook too
    assert make_optimizer()._make_property_workers(3) is not None


def test_a_process_that_can_not_start_processes_does_not_use_them(workers_of_runs, monkeypatch):
    # a process of a multiprocessing Pool is a daemon, which is not allowed to start processes of its own
    monkeypatch.setitem(multiprocessing.current_process()._config, 'daemon', True)
    optimizer = make_optimizer(verbose=True)
    messages = messages_of(optimizer)
    sequence = optimizer.run(num_processes=3)
    assert workers_of_runs == [None]
    assert any('does not use worker processes, because this process is itself a worker process' in message for message in messages)
    # several sequences are made in this process as well
    messages.clear()
    sequences = optimizer.run(num_sequences=2, num_processes=2)
    assert len(set(sequences)) == 2
    assert any('made in one process, because this process is itself a worker process' in message for message in messages)
    assert sequence == make_optimizer().run()


@pytest.mark.parametrize('error', [ValueError, KeyboardInterrupt])
def test_worker_processes_are_stopped_if_the_run_ends_with_an_error(worker_threads, workers_always_used, error):
    FailsAtTenthCalculation.error = error
    FailsAtTenthCalculation.calculations = 0
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False)
    optimizer.add_property(FailsAtTenthCalculation, target_value=5, tolerance=0.5)
    with pytest.raises(error, match='the tenth calculation'):
        optimizer.run(num_processes=3)
    # they were started before the error
    assert len(worker_threads) == 3
    assert all(worker.terminated and not worker.is_alive() for worker in worker_threads)
    assert optimizer._property_workers is None
    # the optimizer can be used again
    FailsAtTenthCalculation.calculations = 100
    assert isinstance(optimizer.run(num_processes=3), str)


def test_an_error_in_a_worker_ends_the_run(worker_threads, workers_always_used):
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False)
    optimizer.add_property(FailsOutsideMainThread, target_value=5, tolerance=0.5)
    with pytest.raises(ValueError, match='can not be calculated by a worker'):
        optimizer.run(num_processes=3)
    assert all(not worker.is_alive() for worker in worker_threads)
    assert optimizer._property_workers is None


def test_what_is_printed_about_worker_processes(worker_threads, workers_always_used):
    optimizer = make_optimizer(verbose=True)
    messages = messages_of(optimizer)
    optimizer.run()
    assert not any('Worker processes' in message for message in messages)
    messages.clear()
    optimizer.run(num_processes=3)
    lines = [message for message in messages if 'Worker processes' in message]
    assert len(lines) == 1
    assert re.fullmatch(r'   Worker processes: 3 \(ready \d+\.\d seconds after the run started, calculated \d+ sequences\)', lines[0])


def test_it_is_printed_why_worker_processes_were_not_started(monkeypatch):
    monkeypatch.setattr(optimizer_many_runs, 'SECONDS_SAVED_TO_USE_WORKERS', 1000.0)
    optimizer = make_optimizer(verbose=True)
    messages = messages_of(optimizer)
    optimizer.run(num_processes=3)
    lines = [message for message in messages if 'Worker processes' in message]
    assert len(lines) == 1 and lines[0].startswith('   Worker processes: not started (the properties that they can calculate take')


# ---- tests that start worker processes ----

def test_worker_processes_give_the_same_values_as_this_process():
    optimizer = SequenceOptimizer(LENGTH, verbose=False)
    optimizer.add_property(Hydrophobicity, target_value=3.0)
    optimizer.add_property(FCR, target_value=0.3)
    optimizer.add_property(NCPR, target_value=0.1)
    optimizer.add_property(SCD, target_value=1.0)
    optimizer.add_property(SHD, target_value=3.0)
    optimizer.add_property(Complexity, target_value=0.8)
    optimizer.add_property(MeanSelfEpsilon, target_value=-0.2)
    optimizer.add_property(MatchSelfIntermap, target_sequence=STARTING_SEQUENCE)
    optimizer.add_property(Hydrophobicity, calculate_as_linear_profile=True, target_sequence=STARTING_SEQUENCE, window_size=9)
    optimizer.add_property(CountAlanine, target_value=5)
    optimizer.add_property(Kappa, target_value=0.3)
    properties = [prop for prop in optimizer.properties if not prop.calculate_in_batch]
    assert len(properties) == 10
    sequences = random_sequences(24) + [STARTING_SEQUENCE]
    workers = started_workers(properties, num_processes=2)
    try:
        assert workers.send(sequences) is True
        values = workers.receive()
    finally:
        workers.close()
    # not a single digit is different
    assert values == optimizer_many_runs.calculate_one_at_a_time(properties, proteins_of(sequences))
    assert not multiprocessing.active_children()


def test_a_run_in_worker_processes_makes_the_same_sequence(workers_always_used):
    alone = make_optimizer('interactions', seed=5).run()
    optimizer = make_optimizer('interactions', seed=5, verbose=True)
    messages = messages_of(optimizer)
    assert optimizer.run(num_processes=2) == alone
    assert workers_always_used[0].sequences_from_workers > 50
    assert any(message.startswith('   Worker processes: 2 (ready') for message in messages)
    assert not multiprocessing.active_children()


def test_an_error_in_a_worker_process_is_raised_here(workers_always_used):
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False)
    optimizer.add_property(FailsInWorkerProcess, target_value=5, tolerance=0.5)
    with pytest.raises(ValueError, match='can not be calculated in a worker process') as raised:
        optimizer.run(num_processes=2)
    # where it happened in the worker process is kept
    assert 'calculate_raw_value' in str(raised.value.__cause__)
    assert not multiprocessing.active_children()


def test_a_worker_process_that_stops_is_an_error(workers_always_used):
    optimizer = SequenceOptimizer(LENGTH, seed=1, verbose=False)
    optimizer.add_property(StopsWorkerProcess, target_value=5, tolerance=0.5)
    with pytest.raises(RuntimeError, match=r'stopped before it returned its values \(exit code 3\)'):
        optimizer.run(num_processes=2)
    assert not multiprocessing.active_children()
