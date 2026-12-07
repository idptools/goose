'''
A linear model of the properties of a sequence, which the SequenceOptimizer uses to choose
some of the candidates of an iteration (the "guided" candidates).

Most properties change with the composition of a sequence in a way that a straight line
describes well over the few mutations of an iteration: FCR, NCPR and hydropathy exactly, and
properties such as the radius of gyration or the complexity approximately. The optimizer
evaluates many sequences during a run, and every one of them shows what the properties are for
one composition. The model in this module is fitted to those sequences (the number of each
amino acid in the sequence against the value of each property). It then predicts how every
substitution of one amino acid by another changes every property, and which substitutions
bring the sequence closer to the targets. No sequences are evaluated for the model that the
optimizer would not have evaluated anyway.

The model does not know what the properties are. It only uses the numbers that the properties
return, so it works for any property, including custom ones. A property that does not follow
from the composition (kappa, for example, depends on the order of the residues) can not be
predicted this way. The predictions of the model are compared to what the candidates of each
iteration turned out to be, and a property that is predicted badly is not predicted any more.

If numba is installed, the substitutions are found with compiled code (good_substitutions
below). It finds exactly the same substitutions as the numpy code, which is used without numba
(CompositionModel._good_substitutions_with_numpy), so a run gives the same sequence either way.
'''
import numpy as np

from goose.backend import fast_kappa

# The number of evaluated sequences that the model is fitted to. The newest sequences are used,
# so that the model describes the sequences close to the one that is being optimized.
GUIDED_WINDOW = 100

# No substitutions are chosen before this many sequences were evaluated.
GUIDED_MIN_SEQUENCES = 30

# The model is fitted again after this many new sequences were evaluated.
GUIDED_REFIT_SEQUENCES = 25

# Size of the ridge term of the fit, relative to the mean of the diagonal of the matrix it is added
# to. It keeps the fit defined for amino acids that the evaluated sequences say nothing about.
GUIDED_RIDGE = 1e-3

# The most substitutions in a series of substitutions.
GUIDED_MAX_SUBSTITUTIONS = 10

# A substitution can be chosen if it is predicted to lower the error by at least this fraction of
# what the best substitution is predicted to lower it by. The choice between those substitutions
# is random, so that different runs do not all use the same few substitutions.
GUIDED_MIN_SHARE_OF_BEST = 0.5

# How well the model predicted the candidates of an iteration counts this much less for every
# iteration that came after it.
GUIDED_TRUST_DECAY = 0.9

# A property is not predicted if the model explains less than this fraction of its changes.
GUIDED_MIN_TRUST = 0.25

# The (decayed) number of predictions that have to be compared to what happened before the trust
# in the model comes from those comparisons. Before that, it comes from how well the model fits
# the sequences that it was fitted to.
GUIDED_MIN_PREDICTIONS = 8.0

# An error that is within the tolerance of its property counts as no error. A property without a
# tolerance has to be this close to its target (the same value as in the optimizer).
ERROR_WITHOUT_TOLERANCE = 1e-8

# A substitution has to be predicted to lower the error by more than this to be chosen.
SMALLEST_IMPROVEMENT = 1e-12


# ----------------------------------------------------------------------------------------
# compiled code for finding substitutions (used if numba is installed, see fast_kappa)
# ----------------------------------------------------------------------------------------

@fast_kappa.compiled
def _weighted_error(value, target, is_exact, sign, factor, tolerance):
    '''
    The error of one property times its factor, where an error within the tolerance counts
    as no error.

    The steps are those of total_error in CompositionModel._good_substitutions_with_numpy,
    so that the result is the same down to the last bit.
    '''
    difference = value - target
    if is_exact:
        error = abs(difference)
    else:
        # a value on the allowed side of a minimum or a maximum has no error
        error = difference * sign
        if error < 0.0:
            error = 0.0
    if error > tolerance:
        return error * factor
    # The numpy code multiplies by 0 here. That is 0, unless the error is not a number.
    return error * factor * 0.0


@fast_kappa.compiled
def weighted_errors(values, is_used, is_exact, signs, targets, factors, tolerances, terms):
    '''
    Calculate the error of every property that counts towards the error of a sequence, times
    its factor (0 for an error within the tolerance).

    Parameters
    ----------
    values : np.ndarray
        1D array of floats with the number of every property for the sequence
    is_used : np.ndarray
        1D array of bool: whether a property counts towards the error
    is_exact : np.ndarray
        1D array of bool: whether the constraint of a property is 'exact'
    signs : np.ndarray
        1D array of floats: -1.0 for a property with a 'minimum' constraint, 1.0 for the others
    targets : np.ndarray
        1D array of floats with the target of every property
    factors : np.ndarray
        1D array of floats with what the error of every property is multiplied by
    tolerances : np.ndarray
        1D array of floats with the tolerance of every property (above 0)
    terms : np.ndarray
        1D array of floats with room for one value per property. The errors of the properties
        that count are written to the start of it, in the order of the properties.

    Returns
    -------
    int
        The number of errors that were written to terms
    '''
    number = 0
    for prop in range(values.shape[0]):
        if is_used[prop]:
            terms[number] = _weighted_error(values[prop], targets[prop], is_exact[prop], signs[prop],
                                            factors[prop], tolerances[prop])
            number += 1
    return number


@fast_kappa.compiled
def good_substitutions(coefficients, is_used, is_exact, signs, targets, factors, tolerances, values, available,
                       current_error, chosen_replaced, chosen_replacement, min_share_of_best, smallest_improvement,
                       errors_after, good):
    '''
    Find the substitutions that are predicted to lower the error of a sequence by enough to be
    chosen. Compiled version of the function that CompositionModel._good_substitutions_with_numpy
    makes.

    A series of substitutions is made with one call for every substitution. The first call is
    for the sequence as it is. Every call after that is given the substitution that was chosen
    from the substitutions of the call before it, and finds the substitutions for the sequence
    with that substitution. The arrays values, available and errors_after have to be passed on
    from one call to the next as they are.

    Parameters
    ----------
    coefficients : np.ndarray
        2D array of floats (amino acid, property): the predicted change of every property for
        one more residue of every amino acid
    is_used : np.ndarray
        1D array of bool: whether a property counts towards the error
    is_exact : np.ndarray
        1D array of bool: whether the constraint of a property is 'exact'
    signs : np.ndarray
        1D array of floats: -1.0 for a property with a 'minimum' constraint, 1.0 for the others
    targets : np.ndarray
        1D array of floats with the target of every property
    factors : np.ndarray
        1D array of floats with what the error of every property is multiplied by
    tolerances : np.ndarray
        1D array of floats with the tolerance of every property (above 0)
    values : np.ndarray
        1D array of floats with the number of every property for the sequence. With a chosen
        substitution, they are changed to what is predicted for the sequence with it.
    available : np.ndarray
        1D array of integers with the number of positions with each amino acid that can be
        changed. With a chosen substitution, the amino acid that is replaced has one less.
    current_error : float
        The error of the sequence as it is (the sum of weighted_errors). It is only used in
        the first call. In a call with a chosen substitution, the error of the sequence is
        the error that the call before it predicted for that substitution.
    chosen_replaced : int
        The amino acid that is replaced by the substitution that was chosen (its position in
        the list of amino acids), or -1 in the first call
    chosen_replacement : int
        The amino acid that replaces it, or -1 in the first call
    min_share_of_best : float
        A substitution is good enough if it is predicted to lower the error by at least this
        fraction of what the best substitution is predicted to lower it by
    smallest_improvement : float
        A substitution has to be predicted to lower the error by more than this
    errors_after : np.ndarray
        2D array of floats (replaced, replacement). The predicted error of the sequence after
        every substitution is written to it (infinity for a substitution that can not be made).
    good : np.ndarray
        1D array of integers with room for every substitution. The substitutions that are good
        enough are written to the start of it in increasing order, each one as
        replaced * number of amino acids + replacement.

    Returns
    -------
    int
        The number of substitutions that were written to good. It is 0 if no substitution is
        predicted to lower the error.
    '''
    number_of_amino_acids, number_of_properties = coefficients.shape
    if chosen_replaced >= 0:
        # the sequence with the substitution that was chosen
        current_error = errors_after[chosen_replaced, chosen_replacement]
        for prop in range(number_of_properties):
            if is_used[prop]:
                values[prop] = values[prop] + (coefficients[chosen_replacement, prop] - coefficients[chosen_replaced, prop])
        available[chosen_replaced] -= 1

    best = -np.inf
    not_a_number = False
    for replaced in range(number_of_amino_acids):
        # an amino acid can only be replaced as often as there are positions with it that can be changed
        can_be_replaced = available[replaced] > 0
        for replacement in range(number_of_amino_acids):
            if replaced == replacement or not can_be_replaced:
                error_after = np.inf
            else:
                # the properties are added up one after the other, as numpy does along the first axis of an array
                error_after = 0.0
                for prop in range(number_of_properties):
                    if is_used[prop]:
                        value = values[prop] + (coefficients[replacement, prop] - coefficients[replaced, prop])
                        error_after += _weighted_error(value, targets[prop], is_exact[prop], signs[prop],
                                                       factors[prop], tolerances[prop])
            errors_after[replaced, replacement] = error_after
            improvement = current_error - error_after
            if improvement != improvement:
                not_a_number = True
            elif improvement > best:
                best = improvement
    # the largest of numbers of which one is not a number is not a number for numpy, and then nothing is chosen
    if not_a_number or not best > smallest_improvement:
        return 0
    good_enough = min_share_of_best * best
    if smallest_improvement > good_enough:
        good_enough = smallest_improvement
    number = 0
    for replaced in range(number_of_amino_acids):
        for replacement in range(number_of_amino_acids):
            if current_error - errors_after[replaced, replacement] >= good_enough:
                good[number] = replaced * number_of_amino_acids + replacement
                number += 1
    return number


class CompositionModel:
    '''
    Linear model of the values of properties with the composition of a sequence.

    Sequences that were evaluated are handed over with queue_sequences. They are added to the
    model when it is fitted, which is done when substitutions are chosen and enough new
    sequences were handed over since the last fit.

    Every property has one number that is modelled. For most properties that is the value of
    the property, and the error follows from the value, the target and the kind of constraint.
    For a property whose error does not follow from one value (a linear profile, for example),
    the number is the error itself, which is used as a value that must not be above 0.

    Parameters
    ----------
    amino_acids : list of str
        The amino acids that sequences are made of. A substitution is given as two positions
        in this list: (amino acid that is replaced, amino acid that replaces it).
    sequence_length : int
        Length of the sequences
    constraints : list of str
        The kind of constraint of every property: 'exact', 'minimum' or 'maximum'
    targets : list of float
        The target of every property
    '''

    def __init__(self, amino_acids, sequence_length, constraints, targets):
        if len(constraints) != len(targets):
            raise ValueError('constraints and targets must have one entry for every property.')
        for constraint in constraints:
            if constraint not in ('exact', 'minimum', 'maximum'):
                raise ValueError(f"A constraint must be 'exact', 'minimum' or 'maximum', got {constraint!r}.")
        self.amino_acids = list(amino_acids)
        self.sequence_length = int(sequence_length)
        self.number_of_properties = len(targets)
        self._codes = np.frombuffer(''.join(self.amino_acids).encode('ascii'), dtype=np.uint8)
        number_of_amino_acids = len(self.amino_acids)

        # how the error of a property follows from its number
        self._is_exact = np.array([constraint == 'exact' for constraint in constraints], dtype=bool)
        self._signs = np.array([-1.0 if constraint == 'minimum' else 1.0 for constraint in constraints])
        self._targets = np.array(targets, dtype=float)

        # the sequences that the model is fitted to: the number of each amino acid and the number
        # of each property. The newest sequence takes the place of the oldest one.
        self._count_rows = np.zeros((GUIDED_WINDOW, number_of_amino_acids))
        self._value_rows = np.zeros((GUIDED_WINDOW, self.number_of_properties))
        self._stored = 0
        self._next_row = 0

        # sequences that were handed over since the last fit
        self._queue = []
        self.number_of_sequences = 0
        self._sequences_since_fit = 0

        # the fit: the change of every property for one more residue of every amino acid
        self._coefficients = None
        # the same, multiplied by how far the model is trusted for every property
        self._trusted_coefficients = None
        self.trust = np.zeros(self.number_of_properties)
        # whether a property is predicted at all (it is not if the model is not trusted for it)
        self._is_predicted = np.zeros(self.number_of_properties, dtype=bool)
        self.number_of_fits = 0

        # how well the model predicted the candidates of the last iterations
        self._squared_error = np.zeros(self.number_of_properties)
        self._squared_change = np.zeros(self.number_of_properties)
        self._predictions = 0.0

        # the substitutions that were chosen last, and what they were chosen for
        self._chosen_for = None
        self._chosen = ([], [])

    def is_ready(self):
        '''
        Whether enough sequences were evaluated to choose substitutions.

        Returns
        -------
        bool
        '''
        return self.number_of_sequences >= GUIDED_MIN_SEQUENCES

    def queue_sequences(self, sequences, values, parent=None, parent_values=None):
        '''
        Hand over sequences that were evaluated. They are added to the model the next time
        that it is fitted.

        Parameters
        ----------
        sequences : list of str
            The sequences
        values : list of lists of float
            For every sequence, the number of every property
        parent : str, optional
            The sequence that the sequences were made from, if they are the candidates of an
            iteration. The changes from the parent to the candidates are compared to the
            changes that the model predicts, to find out how far the model can be trusted.
        parent_values : list of float, optional
            The number of every property for the parent. Needed if parent is given.
        '''
        if not sequences:
            return
        if parent is not None and parent_values is None:
            raise ValueError('parent_values is needed if parent is given.')
        self._queue.append((list(sequences), list(values), parent, parent_values))
        self.number_of_sequences += len(sequences)
        self._sequences_since_fit += len(sequences)

    def count_residues(self, sequences):
        '''
        Count the amino acids of sequences.

        Parameters
        ----------
        sequences : list of str
            Sequences of length sequence_length

        Returns
        -------
        np.ndarray
            2D array (sequence, amino acid) with the number of each amino acid in each sequence
        '''
        number = len(sequences)
        codes = np.frombuffer(''.join(sequences).encode('ascii'), dtype=np.uint8).reshape(number, self.sequence_length)
        # every sequence gets its own range of 256 numbers, so that one bincount counts all of them
        offsets = (np.arange(number) * 256)[:, None]
        counts = np.bincount((codes.astype(np.intp) + offsets).ravel(), minlength=256 * number)
        return counts.reshape(number, 256)[:, self._codes].astype(float)

    def _add_queued_sequences(self):
        '''
        Add the sequences that were handed over since the last fit to the sequences that the
        model is fitted to, and compare the changes of the candidates to what the model predicted.
        '''
        sequences, values, parents, values_of_parents, ages = [], [], [], [], []
        number_of_batches = len(self._queue)
        for batch_number, (batch, batch_values, parent, parent_values) in enumerate(self._queue):
            for sequence, sequence_values in zip(batch, batch_values):
                if len(sequence) != self.sequence_length:
                    continue
                sequences.append(sequence)
                values.append(sequence_values)
                parents.append(parent if parent is not None and len(parent) == self.sequence_length else None)
                values_of_parents.append(parent_values)
                # how many iterations ago the sequence was evaluated
                ages.append(number_of_batches - 1 - batch_number)
        self._queue = []
        if not sequences:
            return
        counts = self.count_residues(sequences)
        values = np.array(values, dtype=float)

        # How well did the model predict the changes from each parent to its candidates? This is
        # checked with the model as it was when the candidates were made (before it is fitted again).
        rows = [i for i, parent in enumerate(parents) if parent is not None]
        if self._coefficients is not None and rows:
            unique_parents = list(dict.fromkeys(parents[i] for i in rows))
            parent_counts = self.count_residues(unique_parents)
            row_of_parent = {parent: i for i, parent in enumerate(unique_parents)}
            parent_rows = [row_of_parent[parents[i]] for i in rows]
            change = values[rows] - np.array([values_of_parents[i] for i in rows], dtype=float)
            predicted = (counts[rows] - parent_counts[parent_rows]) @ self._coefficients
            usable = np.isfinite(change).all(axis=1)
            weights = (GUIDED_TRUST_DECAY ** np.array([ages[i] for i in rows], dtype=float)) * usable
            change = np.where(usable[:, None], change, 0.0)
            older = GUIDED_TRUST_DECAY ** number_of_batches
            self._squared_error = self._squared_error * older + (((change - predicted) ** 2) * weights[:, None]).sum(axis=0)
            self._squared_change = self._squared_change * older + ((change ** 2) * weights[:, None]).sum(axis=0)
            self._predictions = self._predictions * older + float(weights.sum())

        # a sequence with a value that is not a number can not be used for the fit
        usable = np.isfinite(values).all(axis=1)
        if not usable.all():
            counts, values = counts[usable], values[usable]
        # the newest sequences take the place of the oldest ones
        if len(counts) > GUIDED_WINDOW:
            counts, values = counts[-GUIDED_WINDOW:], values[-GUIDED_WINDOW:]
        if len(counts) == 0:
            return
        where = (self._next_row + np.arange(len(counts))) % GUIDED_WINDOW
        self._count_rows[where] = counts
        self._value_rows[where] = values
        self._next_row = int((self._next_row + len(counts)) % GUIDED_WINDOW)
        self._stored = min(GUIDED_WINDOW, self._stored + len(counts))

    def fit(self):
        '''
        Fit the model to the sequences that were evaluated last, and work out how far it can be
        trusted for every property.

        The fit is a least squares fit (with a small ridge term) of the number of every property
        against the number of each amino acid in the sequence.
        '''
        self._add_queued_sequences()
        self._sequences_since_fit = 0
        self.number_of_fits += 1
        number_of_amino_acids = len(self.amino_acids)
        if self._stored == 0:
            self._coefficients = np.zeros((number_of_amino_acids, self.number_of_properties))
            self._trusted_coefficients = self._coefficients
            self.trust = np.zeros(self.number_of_properties)
            self._is_predicted = np.zeros(self.number_of_properties, dtype=bool)
            return
        counts = self._count_rows[:self._stored]
        values = self._value_rows[:self._stored]
        counts = counts - counts.mean(axis=0)
        values = values - values.mean(axis=0)
        gram = counts.T @ counts
        gram.flat[::number_of_amino_acids + 1] += GUIDED_RIDGE * (np.trace(gram) / number_of_amino_acids + 1e-12)
        try:
            coefficients = np.linalg.solve(gram, counts.T @ values)
        except np.linalg.LinAlgError:
            # There is no fit for these sequences (the ridge term should not let this happen). The
            # model predicts no changes then, so that all candidates are made at random.
            coefficients = np.zeros((number_of_amino_acids, self.number_of_properties))

        # How far the model is trusted for every property: the fraction of the changes of the
        # property that the model explained. Once enough candidates were compared to what the model
        # predicted for them, those comparisons are used. They are made with sequences that the
        # model was not fitted to, and with the kind of change that the model is used for (a few
        # mutations of one sequence). Before that, it is how well the model fits its own sequences.
        if self._predictions >= GUIDED_MIN_PREDICTIONS:
            total = self._squared_change
            unexplained = self._squared_error
        else:
            residual = values - counts @ coefficients
            total = (values * values).sum(axis=0)
            unexplained = (residual * residual).sum(axis=0)
        trust = np.where(total > 0, 1.0 - unexplained / np.where(total > 0, total, 1.0), 0.0)
        trust = np.where(np.isfinite(trust), trust, 0.0).clip(0.0, 1.0)
        trust[trust < GUIDED_MIN_TRUST] = 0.0
        self.trust = trust
        self._coefficients = coefficients
        # A prediction is made smaller by how far the model is trusted for the property. The array is
        # always stored row after row in memory: numba compiles a function again (about half a second)
        # for an array that is laid out in another way.
        self._trusted_coefficients = np.ascontiguousarray(coefficients * trust)
        self._is_predicted = np.abs(self._trusted_coefficients).sum(axis=0) > 0

    def choose_substitutions(self, counts, values, factors, tolerances, available, max_substitutions, rng,
                             is_allowed=None):
        '''
        Choose substitutions that the model predicts to lower the error of a sequence.

        The error is the sum over the properties of the error of the property times its
        factor, where an error within the tolerance of the property counts as no error (the
        weighted error of the optimizer). Properties that the model is not trusted for are
        left out: it is not known how a substitution changes them.

        Parameters
        ----------
        counts : list of int
            The number of each amino acid in the sequence
        values : list of float
            The number of every property for the sequence
        factors : list of float
            What the error of every property is multiplied by before the errors are added up
        tolerances : list of float
            The tolerance of every property (0 for a property without a tolerance)
        available : list of int
            The number of positions with each amino acid that can be changed
        max_substitutions : int
            The most substitutions in the series
        rng : random.Random or the random module
            Used to choose between the substitutions that are predicted to be about as good
        is_allowed : function, optional
            is_allowed(counts, replaced, replacement) returns whether one residue of the amino
            acid `replaced` can be replaced by the amino acid `replacement` in a sequence with
            these counts. Every substitution is allowed if this is not given.

        Returns
        -------
        tuple
            (single_substitutions, series). single_substitutions is a list of substitutions
            (replaced, replacement) that are each predicted to lower the error on their own by
            at least GUIDED_MIN_SHARE_OF_BEST of the best one. series is a list of substitutions
            that are predicted to lower the error one after the other. If the series is one
            substitution, that substitution is not in single_substitutions. Both lists are empty
            if no substitution is predicted to lower the error.
        '''
        if self._coefficients is None or self._sequences_since_fit >= GUIDED_REFIT_SEQUENCES:
            self.fit()
        predicted = self._is_predicted
        # The substitutions only depend on what is listed here. A swap of two residues changes none of
        # it (the composition stays the same, and so do the properties that follow from it), so the
        # substitutions that were chosen for the sequence before the swap are used again.
        chosen_for = (tuple(counts), tuple(available), self.number_of_fits, tuple(factors), tuple(tolerances),
                      tuple(value for value, is_predicted in zip(values, predicted.tolist()) if is_predicted),
                      max_substitutions)
        if chosen_for != self._chosen_for:
            self._chosen_for = chosen_for
            self._chosen = self._choose(list(counts), np.array(values, dtype=float), np.array(factors, dtype=float),
                                        np.array(tolerances, dtype=float), list(available), max_substitutions,
                                        rng, is_allowed, predicted)
        single_substitutions, series = self._chosen
        return list(single_substitutions), list(series)

    def _choose(self, counts, values, factors, tolerances, available, max_substitutions, rng, is_allowed, predicted):
        '''
        Choose the substitutions (see choose_substitutions). predicted says for every property
        whether the model predicts it.
        '''
        number_of_amino_acids = len(self.amino_acids)
        # only the properties that are predicted and that count towards the error are calculated
        is_used = predicted & (factors != 0)
        if not is_used.any():
            return [], []
        tolerances = np.where(tolerances > 0, tolerances, ERROR_WITHOUT_TOLERANCE)
        # The substitutions that can be chosen are found with compiled code if numba is installed,
        # and with numpy code if it is not. Both find the same substitutions.
        if fast_kappa.USE_NUMBA:
            good_substitutions_after = self._good_substitutions_with_numba(values, factors, tolerances, available, is_used)
        else:
            good_substitutions_after = self._good_substitutions_with_numpy(values, factors, tolerances, available, is_used)

        # the substitutions that can be chosen for the sequence as it is
        candidates = good_substitutions_after(None)
        single_substitutions = []
        for flat in candidates:
            replaced, replacement = divmod(flat, number_of_amino_acids)
            if is_allowed is None or is_allowed(counts, replaced, replacement):
                single_substitutions.append((replaced, replacement))

        # a series of substitutions, where each one is chosen for the sequence with the ones before it
        series = []
        counts = list(counts)
        while candidates and len(series) < max_substitutions:
            rng.shuffle(candidates)
            chosen = None
            for flat in candidates:
                replaced, replacement = divmod(flat, number_of_amino_acids)
                if is_allowed is None or is_allowed(counts, replaced, replacement):
                    chosen = (replaced, replacement)
                    break
            if chosen is None:
                break
            series.append(chosen)
            counts[replaced] -= 1
            counts[replacement] += 1
            if len(series) < max_substitutions:
                candidates = good_substitutions_after(chosen)

        # the single substitution is made in addition to the series, so it should not be the same change
        if len(series) == 1:
            single_substitutions = [substitution for substitution in single_substitutions if substitution != series[0]]
        return single_substitutions, series

    def _good_substitutions_with_numpy(self, values, factors, tolerances, available, is_used):
        '''
        Make the function that finds the substitutions that can be chosen for a sequence.
        This is the numpy code. With numba, _good_substitutions_with_numba is used.

        Parameters
        ----------
        values : np.ndarray
            1D array of floats with the number of every property for the sequence
        factors : np.ndarray
            1D array of floats with what the error of every property is multiplied by
        tolerances : np.ndarray
            1D array of floats with the tolerance of every property (above 0)
        available : list of int
            The number of positions with each amino acid that can be changed
        is_used : np.ndarray
            1D array of bool: whether a property counts towards the error

        Returns
        -------
        function
            good_substitutions_after(chosen) returns the substitutions that are predicted to
            lower the error by at least GUIDED_MIN_SHARE_OF_BEST of what the best one lowers
            it by, as a list in increasing order of replaced * number of amino acids +
            replacement. The list is empty if no substitution is predicted to lower the
            error. The first call is good_substitutions_after(None), for the sequence as it
            is. Every call after that is given the substitution (replaced, replacement) that
            was chosen from the list of the call before it, and returns the substitutions
            for the sequence with that substitution.
        '''
        number_of_amino_acids = len(self.amino_acids)
        used = np.flatnonzero(is_used)
        # In all arrays here, the properties are the first axis. numpy adds up along the first axis of
        # an array one value after the other, and the compiled code adds up the properties in that
        # order too. (Along the last axis numpy adds up in another order, which gives sums that can
        # differ in the last digits.)
        coefficients = np.ascontiguousarray(self._trusted_coefficients.T[used])
        values, factors, tolerances = values[used], factors[used], tolerances[used]
        of_property = (self._targets[used], self._is_exact[used], self._signs[used], factors, tolerances)
        # the same for arrays with one value for every property and substitution (property, replaced, replacement)
        of_substitution = tuple(array[:, None, None] for array in of_property)
        # the change of every property for every substitution
        change = coefficients[:, None, :] - coefficients[:, :, None]

        def total_error(values, targets, is_exact, signs, factors, tolerances):
            difference = values - targets
            errors = np.where(is_exact, np.abs(difference), np.maximum(difference * signs, 0.0))
            return (errors * factors * (errors > tolerances)).sum(axis=0)

        # a residue can not be replaced by itself, and an amino acid can only be replaced
        # as often as there are positions with it that can be changed
        available = list(available)
        blocked = np.zeros((number_of_amino_acids, number_of_amino_acids), dtype=bool)
        for replaced in range(number_of_amino_acids):
            if available[replaced] <= 0:
                blocked[replaced, :] = True
        np.fill_diagonal(blocked, True)
        errors_after = None

        def good_substitutions_after(chosen):
            nonlocal values, errors_after
            if chosen is None:
                current_error = float(total_error(values, *of_property))
                if not current_error > 0.0:
                    return []
            else:
                # the sequence with the substitution that was chosen
                replaced, replacement = chosen
                current_error = float(errors_after[replaced, replacement])
                values = values + change[:, replaced, replacement]
                available[replaced] -= 1
                if available[replaced] <= 0:
                    blocked[replaced, :] = True
            errors_after = total_error(values[:, None, None] + change, *of_substitution)
            errors_after[blocked] = np.inf
            improvements = current_error - errors_after
            best = float(improvements.max())
            if not best > SMALLEST_IMPROVEMENT:
                return []
            good_enough = max(GUIDED_MIN_SHARE_OF_BEST * best, SMALLEST_IMPROVEMENT)
            return np.flatnonzero(improvements.ravel() >= good_enough).tolist()

        return good_substitutions_after

    def _good_substitutions_with_numba(self, values, factors, tolerances, available, is_used):
        '''
        Make the function that finds the substitutions that can be chosen for a sequence, with
        the compiled code (good_substitutions). The parameters and the function that is returned
        are those of _good_substitutions_with_numpy, and the function returns the same lists.
        '''
        number_of_amino_acids = len(self.amino_acids)
        coefficients, is_exact, signs, targets = self._trusted_coefficients, self._is_exact, self._signs, self._targets
        # the compiled code changes these two arrays from one call to the next
        values = values.copy()
        available = np.array(available, dtype=np.int64)
        # and it writes to these two
        errors_after = np.empty((number_of_amino_acids, number_of_amino_acids))
        good = np.empty(number_of_amino_acids * number_of_amino_acids, dtype=np.int64)

        def good_substitutions_after(chosen):
            if chosen is None:
                # The error of the sequence as it is. The numpy code adds up a 1D array for it, which
                # numpy does not do one value after the other. pairwise_sum adds up in the order of numpy.
                terms = np.empty(self.number_of_properties)
                number_of_terms = weighted_errors(values, is_used, is_exact, signs, targets, factors, tolerances, terms)
                current_error = fast_kappa.pairwise_sum(terms, 0, number_of_terms)
                if not current_error > 0.0:
                    return []
                replaced, replacement = -1, -1
            else:
                # the compiled code takes the error of the sequence from the errors of the call before
                current_error = 0.0
                replaced, replacement = chosen
            number = good_substitutions(coefficients, is_used, is_exact, signs, targets, factors, tolerances, values,
                                        available, current_error, replaced, replacement,
                                        GUIDED_MIN_SHARE_OF_BEST, SMALLEST_IMPROVEMENT, errors_after, good)
            return good[:number].tolist()

        return good_substitutions_after
