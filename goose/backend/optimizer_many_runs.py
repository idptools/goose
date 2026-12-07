'''
Making several sequences with the SequenceOptimizer at the same time (SequenceOptimizer.run
with num_sequences above 1).

Every sequence is made by its own run: a copy of the optimizer with its own random numbers
and its own state. A run does not use anything from the other runs, so its sequence is the
one that the same optimizer makes on its own with the same seed. (The exception is a property
that uses a network. Its values can differ in the last digits with the number of sequences
that are predicted at once, which now and then changes what a run does.) Two things make this
faster than one run after the other.

The runs go forward together (run_together). A run hands over the sequences that it wants
evaluated next (its starting candidates, then the candidates of each iteration), and the
sequences of all runs are calculated in one call. That saves time for the properties that
cost time for every call and not only for every sequence, which are the ones that use a
network (radius of gyration, end-to-end distance, disorder). It makes no difference for the
other properties, because the number of sequences that are calculated stays the same.

The runs can also be divided over worker processes (run_in_processes), so that they use
more than one core. This helps with every property. Starting the processes takes a few
seconds (each one imports GOOSE), so it only pays off if making the sequences takes longer
than that.

One run on its own can use worker processes too (PropertyWorkers, SequenceOptimizer.run with
one sequence and num_processes above 1). The run stays in the process that called run(), and
the worker processes calculate the properties of the sequences that it evaluates in each
iteration. This helps for properties that take long to calculate for every sequence.
'''
import math
import multiprocessing
import multiprocessing.connection
import pickle
import pickletools
import signal
import sys
import threading
import time
import traceback

import sparrow
import torch
from tqdm.std import tqdm as _tqdm

# The largest number of runs that go forward together. More runs are made in groups, one group
# after the other. With more runs in a group, a network predicts more sequences in one call,
# which is faster for each sequence. But the state of all runs of a group is in use at the same
# time, and that makes everything else a little slower. In tests, runs with a network were
# within 2% of their fastest with 25 runs in a group (2.5 to 2.9 times as fast as one run after
# the other, when every iteration is used), and runs without a network took as long as one run
# after the other (0.98 to 1.04 times as fast). With 100 runs in a group, the runs without a
# network were 6 to 9% slower than one run after the other.
RUNS_TOGETHER = 25

# How long the process that started the worker processes waits for one of them before it
# looks at their progress again (seconds).
PROGRESS_INTERVAL = 0.1

# The constants below are for the worker processes of one run (see PropertyWorkers).

# How much time worker processes have to save in a step of the run before they are used for
# it (seconds). A step with worker processes takes longer than the calculations themselves,
# because the sequences are sent to the processes and the values are sent back. In tests that
# added 0.07 to 0.11 milliseconds to a step (with 2 to 5 worker processes). This is about
# three times as much, so that worker processes are not used where they could make a run slower.
SECONDS_SAVED_TO_USE_WORKERS = 0.0003

# How long the run has to take at most without worker processes before they are started
# (seconds, with every iteration used). Worker processes take a few seconds to start, and
# until they are ready the run is as fast as without them. A run that is over before that
# would start them for nothing.
SECONDS_OF_RUN_TO_START_WORKERS = 5.0

# The number of sequences that are timed before it is decided whether worker processes are
# started. The time of the fastest one is used, because the first calculation of a property
# can take much longer than the ones after it (a model is loaded, for example).
SEQUENCES_TIMED_BEFORE_WORKERS = 3

# How often it is checked whether the worker processes that are starting are ready (seconds).
READY_CHECK_INTERVAL = 0.02


def run_together(optimizers, report=None):
    """
    Make one sequence with each optimizer. All runs go forward at the same time, and the
    sequences that they want evaluated are calculated in one call.

    Parameters
    ----------
    optimizers : list of SequenceOptimizer
        One optimizer for each run. They must have the same properties and the same target
        length (the property objects of the first one calculate the sequences of all of them).
    report : function, optional
        Called after every step with the number of iterations that are done (a run that
        stopped early counts as all of its iterations) and the number of runs that are finished.

    Returns
    -------
    list of tuple
        What the run of each optimizer ended with (see SequenceOptimizer._result_of_run)
    """
    calculator = optimizers[0]
    max_iterations = calculator.max_iterations
    runs = [optimizer._run_steps() for optimizer in optimizers]
    results = [None] * len(optimizers)
    # the sequences that each run that is not finished wants evaluated next
    wanted = {}
    for index, run in enumerate(runs):
        try:
            wanted[index] = next(run)
        except StopIteration:
            results[index] = optimizers[index]._result_of_run()
    steps = 0
    while wanted:
        indices = list(wanted)
        # A run only needs the values of the sequences that are not in its cache. These are the
        # sequences that it would calculate itself if it was the only run.
        new_sequences = [optimizers[index]._uncached_sequences(wanted[index]) for index in indices]
        all_new_sequences = [sequence for sequences in new_sequences for sequence in sequences]
        raw_values = calculator._calculate_raw_values(all_new_sequences) if all_new_sequences else []
        start = 0
        for index, sequences in zip(indices, new_sequences):
            values = raw_values[start:start + len(sequences)]
            start += len(sequences)
            try:
                wanted[index] = runs[index].send(values)
            except StopIteration:
                results[index] = optimizers[index]._result_of_run()
                del wanted[index]
        steps += 1
        if report is not None:
            # the first step is the starting candidates, every step after it is one iteration
            finished = len(optimizers) - len(wanted)
            report(finished * max_iterations + len(wanted) * (steps - 1), finished)
    return results


def run_in_groups(optimizer, seeds, report=None):
    """
    Make one sequence for every seed, each with a copy of the optimizer (see
    SequenceOptimizer._copy_for_run). Up to RUNS_TOGETHER runs go forward at the same time
    (see run_together), one group after the other. The copies of a group are only kept until
    the group is finished, so the memory that is used does not grow with the number of sequences.

    Parameters
    ----------
    optimizer : SequenceOptimizer
        The optimizer that every run is a copy of
    seeds : list of int
        The seed of each run
    report : function, optional
        Called with the progress of all runs (see run_together)

    Returns
    -------
    list of tuple
        What each run ended with, in the order of the seeds
    """
    max_iterations = optimizer.max_iterations
    results = []
    # as few groups as possible, with the same number of runs in each (or one run less)
    num_groups = -(-len(seeds) // RUNS_TOGETHER)
    start = 0
    for group in range(num_groups):
        size = (len(seeds) - start) // (num_groups - group)
        group_report = None
        if report is not None:
            # the runs of the groups before this one are finished
            def group_report(iterations, finished, start=start):
                report(start * max_iterations + iterations, start + finished)
        copies = [optimizer._copy_for_run(seed) for seed in seeds[start:start + size]]
        results.extend(run_together(copies, group_report))
        start += size
    return results


def run_in_this_process(optimizer, seeds, report=None):
    """
    Make one sequence for every seed in this process (see run_in_groups).

    PyTorch is limited to one thread while the sequences are made. The networks that the
    properties use are small, and predicting the candidates of many runs at once is slower
    with more threads (the disorder of the candidates of 10 runs took 1.8 times as long with
    6 threads as with 1). The values are the same with any number of threads.
    """
    threads = torch.get_num_threads()
    torch.set_num_threads(1)
    try:
        return run_in_groups(optimizer, seeds, report)
    finally:
        torch.set_num_threads(threads)


def _uses_main_module(pickled):
    """Whether something in the pickled data is found by its name in the main module."""
    for opcode, argument, _position in pickletools.genops(pickled):
        if opcode.name == 'GLOBAL' and str(argument).split(' ')[0] == '__main__':
            return True
        if argument == '__main__' and 'UNICODE' in opcode.name:
            return True
    return False


def pickle_for_workers(optimizer, seed_groups):
    """
    Pickle what each worker process needs to make its sequences.

    Parameters
    ----------
    optimizer : SequenceOptimizer
        The optimizer that every run of the worker processes is a copy of
    seed_groups : list of list of int
        The seeds of the runs of each worker process

    Returns
    -------
    (list of bytes, None) or (None, str)
        The pickled data for each worker process. If the optimizer can not be used in
        worker processes, None and the reason.
    """
    return _pickle_for_workers([(optimizer, seeds) for seeds in seed_groups], 'the optimizer or one of its properties')


def pickle_properties_for_workers(properties):
    """
    Pickle the properties that the worker processes of one run calculate (see PropertyWorkers).

    Parameters
    ----------
    properties : list of ProteinProperty
        The properties

    Returns
    -------
    (bytes, None) or (None, str)
        The pickled properties. If they can not be used in worker processes, None and the reason.
    """
    payloads, reason = _pickle_for_workers([properties], 'one of the properties')
    if payloads is None:
        return None, reason
    return payloads[0], None


def _pickle_for_workers(items, what):
    """
    Pickle each of the items, which are sent to worker processes.

    Parameters
    ----------
    items : list
        What is pickled (all items hold the same properties)
    what : str
        What the items are, for the reason that is returned if they can not be pickled

    Returns
    -------
    (list of bytes, None) or (None, str)
        The pickled items. If they can not be used in worker processes, None and the reason.
    """
    if multiprocessing.current_process().daemon:
        return None, ('this process is itself a worker process that can not start processes (a process of a '
                      'multiprocessing Pool, for example)')
    try:
        payloads = [pickle.dumps(item) for item in items]
    except Exception as error:
        return None, f'{what} can not be pickled ({type(error).__name__}: {error})'
    # A class or a function of the main module is pickled as its name. A worker process finds it
    # by importing the main module, which is not possible in a notebook or an interactive session.
    main_module = sys.modules.get('__main__')
    main_can_be_imported = (getattr(getattr(main_module, '__spec__', None), 'name', None) is not None
                            or getattr(main_module, '__file__', None) is not None)
    if not main_can_be_imported and _uses_main_module(payloads[0]):
        return None, ('one of the properties is defined in a notebook or an interactive session, where worker processes can not '
                      'find it (a property that is defined in a file that can be imported can be used in worker processes)')
    return payloads, None


def stop_if_a_worker_is_importing_the_script():
    """
    Raise an error if this process is a worker process that is importing the script that
    started it. That happens if the code of the script that calls run() is not under
    ``if __name__ == '__main__':``. Every worker process would then run the script again
    and start worker processes of its own.
    """
    if getattr(multiprocessing.current_process(), '_inheriting', False):
        raise RuntimeError(
            "run() was called with num_processes above 1 while a worker process was importing this script. "
            "Put the code of the script under `if __name__ == '__main__':`, so that worker processes "
            "do not run it again when they import the script."
        )


def _outcome_of_error(error):
    """
    What a worker process sends back if something went wrong.

    Returns
    -------
    (False, the error or None if it can not be pickled, the traceback as text)
    """
    worker_traceback = traceback.format_exc()
    try:
        pickle.loads(pickle.dumps(error))
    except Exception:
        error = None
    return (False, error, worker_traceback)


def _raise_error_of_worker(outcome):
    """Raise the error that a worker process sent back (see _outcome_of_error), with its traceback."""
    _failed, error, worker_traceback = outcome
    description = RuntimeError(f"This happened in a worker process:\n{worker_traceback}")
    if error is None:
        raise description
    raise error from description


def _error_for_stopped_worker(process, what):
    """
    The error for a worker process that stopped without sending anything back.

    Parameters
    ----------
    process : multiprocessing.Process
        The worker process
    what : str
        What the process had to send back

    Returns
    -------
    RuntimeError
    """
    # the process has closed its end of the pipe, so it is gone or about to be
    process.join(timeout=5)
    return RuntimeError(
        f"A worker process stopped before it returned {what} (exit code {process.exitcode}). "
        "If this is a script, the code that calls run() has to be under `if __name__ == '__main__':`, "
        "because every worker process imports the script. Otherwise the process may have run out of "
        "memory (a worker process needs about 0.6 GB), in which case fewer processes can be used."
    )


def _make_sequences_in_worker(payload, slot, progress, sender):
    """
    What a worker process does: it makes the sequences of its seeds and sends them back.

    Parameters
    ----------
    payload : bytes
        The pickled optimizer and the seeds of the runs of this process (see pickle_for_workers)
    slot : int
        The number of this worker process. Its progress is written to progress[2 * slot] (iterations
        that are done) and progress[2 * slot + 1] (runs that are finished).
    progress : shared array of int
        The progress of all worker processes, which the process that started them reads
    sender : multiprocessing.connection.Connection
        Where the result is sent: (True, results of the runs), or (False, the error or None if it
        can not be pickled, the traceback as text)
    """
    # Ctrl-C is handled by the process that started this one, which then stops its workers.
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    # A worker process does not show progress bars, so the lock of tqdm does not have to work between
    # processes. The lock that tqdm makes otherwise is not cleaned up if this process is stopped.
    _tqdm.set_lock(threading.RLock())
    try:
        # one thread for each process, so that the processes together do not use more threads than there are cores
        torch.set_num_threads(1)
        optimizer, seeds = pickle.loads(payload)

        def report(iterations, finished):
            progress[2 * slot] = iterations
            progress[2 * slot + 1] = finished
        outcome = (True, run_in_groups(optimizer, seeds, report))
    except BaseException as error:
        outcome = _outcome_of_error(error)
    sender.send(outcome)
    sender.close()


def run_in_processes(payloads, report=None):
    """
    Make sequences in worker processes, one process for each entry of payloads. The runs of
    a worker process go forward together (see run_in_groups).

    The processes are started with the 'spawn' method on every system, so that they behave
    the same everywhere. Each one imports GOOSE again, which takes a few seconds.

    Parameters
    ----------
    payloads : list of bytes
        The pickled data for each worker process (see pickle_for_workers)
    report : function, optional
        Called about every PROGRESS_INTERVAL seconds with the progress of all runs (see run_together)

    Returns
    -------
    list of list of tuple
        For each worker process, what each of its runs ended with (in the order of its seeds)
    """
    stop_if_a_worker_is_importing_the_script()
    context = multiprocessing.get_context('spawn')
    progress = context.RawArray('q', 2 * len(payloads))
    workers = []
    results = [None] * len(payloads)
    try:
        for slot, payload in enumerate(payloads):
            receiver, sender = context.Pipe(duplex=False)
            process = context.Process(target=_make_sequences_in_worker, args=(payload, slot, progress, sender), daemon=True)
            process.start()
            # Only the worker process keeps the sending end. If it stops without sending a result,
            # this process notices, because the pipe is then closed.
            sender.close()
            workers.append((process, receiver))
        waiting = {slot: receiver for slot, (_process, receiver) in enumerate(workers)}
        while waiting:
            ready = multiprocessing.connection.wait(list(waiting.values()), timeout=PROGRESS_INTERVAL)
            for slot, receiver in list(waiting.items()):
                if not any(receiver is connection for connection in ready):
                    continue
                try:
                    outcome = receiver.recv()
                except EOFError:
                    raise _error_for_stopped_worker(workers[slot][0], 'its sequences') from None
                if not outcome[0]:
                    _raise_error_of_worker(outcome)
                results[slot] = outcome[1]
                del waiting[slot]
            if report is not None:
                report(sum(progress[0::2]), sum(progress[1::2]))
    finally:
        # also stops the worker processes that are still running after an error or Ctrl-C
        for process, receiver in workers:
            if process.is_alive():
                process.terminate()
            process.join()
            receiver.close()
    return results


def calculate_one_at_a_time(properties, proteins):
    """
    Calculate properties for each protein, one protein at a time.

    Parameters
    ----------
    properties : list of ProteinProperty
        The properties
    proteins : list of sparrow.Protein
        The proteins

    Returns
    -------
    list of list of tuple
        For each property, the (raw value, raw error) of each protein
    """
    return [[prop.calculate(protein) for protein in proteins] for prop in properties]


def _answer_requests(payload, requests, answers):
    """
    Calculate the properties of the sequences that arrive, until there are no more.

    Parameters
    ----------
    payload : bytes
        The pickled properties (see pickle_properties_for_workers)
    requests : multiprocessing.connection.Connection
        Where the lists of sequences arrive. None, or the other end being closed, ends this.
    answers : multiprocessing.connection.Connection
        Where the answer to each list is sent: (True, the values as calculate_one_at_a_time
        returns them), or what went wrong (see _outcome_of_error)
    """
    properties = None
    while True:
        try:
            sequences = requests.recv()
        except EOFError:
            # the process that started this one has closed its end, or is gone
            return
        if sequences is None:
            return
        try:
            if properties is None:
                properties = pickle.loads(payload)
            outcome = (True, calculate_one_at_a_time(properties, [sparrow.Protein(sequence) for sequence in sequences]))
        except BaseException as error:
            outcome = _outcome_of_error(error)
        answers.send(outcome)


def _calculate_in_worker(payload, requests, answers):
    """What a worker process of one run does (see PropertyWorkers and _answer_requests)."""
    # Ctrl-C is handled by the process that started this one, which then stops its workers.
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    # see _make_sequences_in_worker
    _tqdm.set_lock(threading.RLock())
    # one thread for each process, so that the processes together do not use more threads than there are cores
    torch.set_num_threads(1)
    _answer_requests(payload, requests, answers)


def _start_property_worker(payload):
    """
    Start one worker process of a run (see PropertyWorkers).

    Returns
    -------
    (multiprocessing.Process, Connection, Connection)
        The process, where lists of sequences are sent to it, and where its answers arrive
    """
    context = multiprocessing.get_context('spawn')
    requests, sender = context.Pipe(duplex=False)
    receiver, answers = context.Pipe(duplex=False)
    process = context.Process(target=_calculate_in_worker, args=(payload, requests, answers), daemon=True)
    process.start()
    # Only the worker process keeps its ends. If it stops, this process notices, because the
    # pipe that the answers arrive through is then closed.
    requests.close()
    answers.close()
    return process, sender, receiver


def _time_in_words(seconds):
    """A time that is shorter than a second, as text."""
    if seconds < 0.001:
        return f'{seconds * 1e6:.0f} microseconds'
    return f'{seconds * 1e3:.1f} milliseconds'


class PropertyWorkers:
    """
    Worker processes that calculate properties for one run of the optimizer
    (SequenceOptimizer.run with one sequence and num_processes above 1).

    The run stays in the process that called run(). In every step it has a few sequences to
    evaluate. The properties that are calculated one sequence at a time are calculated for
    them by the worker processes, each process a part of the sequences. A property gives the
    same value in a worker process as in this process, so the run makes the same sequence as
    without worker processes. The properties that are calculated for all sequences in one
    call (kappa and the ones that use a network) stay in this process: they take little time
    for each sequence, and the values of a network can depend on the sequences that it
    predicts together.

    Worker processes only help if the properties take long to calculate, and they take a few
    seconds to start. So the properties are first timed in this process (calculate_here).
    The worker processes are only started if they would make an iteration faster and the run
    can take long enough for them to be ready before it ends. The run does not wait for them:
    this process calculates everything until they are ready, and it keeps calculating the
    steps that worker processes would not make faster.

    Parameters
    ----------
    payload : bytes
        The pickled properties that are calculated one sequence at a time, in the order in
        which their values are returned (see pickle_properties_for_workers)
    num_processes : int
        The most worker processes that are started
    sequences_in_iteration : int
        The most sequences that an iteration of the run calculates. No more worker processes
        than this are started, because each one needs at least one sequence of an iteration.
    iterations : int
        The most iterations of the run
    """

    def __init__(self, payload, num_processes, sequences_in_iteration, iterations):
        stop_if_a_worker_is_importing_the_script()
        self._payload = payload
        self._sequences_in_iteration = sequences_in_iteration
        self._iterations = iterations
        self._num_workers = min(num_processes, sequences_in_iteration)
        self._created = time.perf_counter()
        # how long the properties take for one sequence (the fastest one that was timed), and how many were timed
        self._seconds_for_sequence = None
        self._sequences_timed = 0
        # whether it was decided if worker processes are started, and why they were not (None if they were)
        self._decided = False
        self._why_not_started = None
        # (process, where sequences are sent, where answers arrive) of each worker process
        self._workers = []
        # the numbers of the worker processes that are still starting, and of the ones that are ready
        self._starting = []
        self._ready = []
        self._seconds_until_ready = None
        self._next_ready_check = 0.0
        # (number of the worker process, number of sequences) for what was sent in the step that is being calculated
        self._sent = []
        # the number of sequences that worker processes calculated
        self.sequences_from_workers = 0

    def calculate_here(self, properties, proteins):
        """
        Calculate the properties in this process, for a step that the worker processes do
        not calculate. Until it is decided whether worker processes are started, the
        calculations are timed (see _decide).

        Parameters
        ----------
        properties : list of ProteinProperty
            The properties that are calculated one sequence at a time (the property objects of this process)
        proteins : list of sparrow.Protein
            The proteins

        Returns
        -------
        list of list of tuple
            For each property, the (raw value, raw error) of each protein
        """
        if self._decided:
            return calculate_one_at_a_time(properties, proteins)
        # one protein at a time, so that the time of the properties is known for every protein
        values = [[] for _ in properties]
        for protein in proteins:
            start = time.perf_counter()
            for values_of_property, prop in zip(values, properties):
                values_of_property.append(prop.calculate(protein))
            if not self._decided:
                seconds = time.perf_counter() - start
                if self._seconds_for_sequence is None or seconds < self._seconds_for_sequence:
                    self._seconds_for_sequence = seconds
                self._sequences_timed += 1
                if self._sequences_timed >= SEQUENCES_TIMED_BEFORE_WORKERS:
                    self._decide(protein.sequence)
        return values

    def _seconds_saved(self, num_sequences, num_workers):
        """
        How much less time the properties of a step take if worker processes calculate them
        (not counting what it takes to send the sequences and the values).
        """
        workers_used = min(num_workers, num_sequences)
        if workers_used < 1:
            return 0.0
        # this process calculates the sequences one after the other, and waits for the worker process with the most sequences
        return self._seconds_for_sequence * (num_sequences - math.ceil(num_sequences / workers_used))

    def _decide(self, sequence):
        """
        Decide whether worker processes are started, now that it is known how long the
        properties take, and start them if they are.

        Parameters
        ----------
        sequence : str
            A sequence that this process has calculated. It is the first thing that the
            worker processes calculate (see _start).
        """
        self._decided = True
        seconds_of_run = self._seconds_for_sequence * self._sequences_in_iteration * self._iterations
        if self._seconds_saved(self._sequences_in_iteration, self._num_workers) <= SECONDS_SAVED_TO_USE_WORKERS:
            self._why_not_started = (f'the properties that they can calculate take {_time_in_words(self._seconds_for_sequence)} '
                                     'for a sequence, which is too little for worker processes to save time')
        elif seconds_of_run <= SECONDS_OF_RUN_TO_START_WORKERS:
            self._why_not_started = ('they take a few seconds to start, and the properties that they can calculate take at most '
                                     f'{seconds_of_run:.1f} seconds in the whole run')
        else:
            self._start(sequence)

    def _start(self, sequence):
        """
        Start the worker processes. They are not waited for (see _check_starting).

        Parameters
        ----------
        sequence : str
            The first sequence that every worker process calculates. Its values are not used
            (this process has calculated it). The answer says that the process is ready: it
            has imported GOOSE and has done what the properties do in their first calculation.
        """
        for slot in range(self._num_workers):
            self._workers.append(_start_property_worker(self._payload))
            self._starting.append(slot)
            self._send_to(slot, [sequence])

    def _send_to(self, slot, sequences):
        """Send sequences to a worker process."""
        process, sender, _receiver = self._workers[slot]
        try:
            sender.send(sequences)
        except OSError:
            # nothing reads the other end of the pipe anymore
            error = _error_for_stopped_worker(process, 'its values')
            self.close()
            raise error from None

    def _receive_from(self, slot):
        """
        Get the answer of a worker process to the sequences that it was sent. An error is
        raised if the process stopped, or if something went wrong in it.

        Returns
        -------
        list of list of tuple
            The values (see calculate_one_at_a_time)
        """
        process, _sender, receiver = self._workers[slot]
        try:
            try:
                outcome = receiver.recv()
            except EOFError:
                raise _error_for_stopped_worker(process, 'its values') from None
            if not outcome[0]:
                _raise_error_of_worker(outcome)
        except BaseException:
            # The answers that were not read would be taken for the answers of a later step. This is
            # also where Ctrl-C arrives while this process waits for the worker processes.
            self.close()
            raise
        return outcome[1]

    def _check_starting(self, wait=False):
        """
        See which of the worker processes that are starting are ready by now.

        Parameters
        ----------
        wait : bool
            Whether to wait until all of them are ready. Default: False, and it is checked
            at most once every READY_CHECK_INTERVAL seconds.
        """
        if not self._starting:
            return
        now = time.perf_counter()
        if not wait and now < self._next_ready_check:
            return
        self._next_ready_check = now + READY_CHECK_INTERVAL
        for slot in list(self._starting):
            if wait or self._workers[slot][2].poll():
                # the answer for the sequence that the process was sent when it was started
                self._receive_from(slot)
                self._starting.remove(slot)
                self._ready.append(slot)
                self._seconds_until_ready = time.perf_counter() - self._created

    def wait_until_ready(self):
        """
        Wait until every worker process that was started is ready. A run does not do this
        (it calculates in this process until they are ready). It is for tests and timing.
        """
        self._check_starting(wait=True)

    def send(self, sequences):
        """
        Send the sequences of a step to the worker processes, if they calculate this step.
        They do if at least two of them are ready and they are expected to save more time
        than SECONDS_SAVED_TO_USE_WORKERS.

        Parameters
        ----------
        sequences : list of str
            The sequences of the step

        Returns
        -------
        bool
            Whether the sequences were sent. If so, receive returns their values. Otherwise
            they have to be calculated in this process (calculate_here).
        """
        if not self._workers:
            return False
        self._check_starting()
        workers_used = min(len(self._ready), len(sequences))
        if workers_used < 2 or self._seconds_saved(len(sequences), workers_used) <= SECONDS_SAVED_TO_USE_WORKERS:
            return False
        # every worker process gets the same number of sequences (or one more)
        start = 0
        for position in range(workers_used):
            size = (len(sequences) - start) // (workers_used - position)
            slot = self._ready[position]
            self._send_to(slot, sequences[start:start + size])
            self._sent.append((slot, size))
            start += size
        return True

    def receive(self):
        """
        Get the values of the sequences that were sent to the worker processes (see send).

        Returns
        -------
        list of list of tuple
            For each property, the (raw value, raw error) of each sequence, in the order of the sequences
        """
        values = None
        for slot, size in self._sent:
            values_of_worker = self._receive_from(slot)
            if values is None:
                values = values_of_worker
            else:
                for values_of_property, more_values in zip(values, values_of_worker):
                    values_of_property.extend(more_values)
            self.sequences_from_workers += size
        self._sent = []
        return values

    def close(self):
        """Stop the worker processes. Everything is calculated in this process after this."""
        for process, sender, receiver in self._workers:
            if process.is_alive():
                process.terminate()
            process.join()
            sender.close()
            receiver.close()
        self._workers = []
        self._starting = []
        self._sent = []

    def description(self):
        """
        What the worker processes did in the run, for what is printed when the run is finished.

        Returns
        -------
        str
        """
        if not self._decided:
            return 'not used (too few sequences were calculated to tell whether they would save time)'
        if self._why_not_started is not None:
            return f'not started ({self._why_not_started})'
        if not self._ready:
            return 'not used (they were still starting when the run ended)'
        return (f'{len(self._ready)} (ready {self._seconds_until_ready:.1f} seconds after the run started, '
                f'calculated {self.sequences_from_workers} sequences)')
