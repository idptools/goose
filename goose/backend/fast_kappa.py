'''
Compiled versions of the calculations that take most of the time when kappa is
calculated and optimized.

The functions in this module are compiled with numba the first time they are called.
The compiled code is kept on disk (cache=True), so it is only compiled once. numba is
optional: if it cannot be imported, NUMBA_AVAILABLE and USE_NUMBA are False and the
functions that would call this module use their numpy code instead.

Every function here returns exactly the same values as the numpy code that it stands in
for. This includes the order in which floating point numbers are added up (see
pairwise_sum), because adding the same numbers in a different order can change the last
digits of the result. None of the functions uses random numbers, so the random number
generator is used in exactly the same way with and without numba.

The functions that are called from Python only return numbers. A function that calculates
an array writes it to an array that is passed in. This is because numba runs Python code
when it hands an array back to Python. If the user interrupts GOOSE (Ctrl-C) at that moment
and the function returns more than one array, the interrupt ends with a SystemError and not
with a KeyboardInterrupt.

The decorator compiled, the switch USE_NUMBA and pairwise_sum are also used by
goose.backend.optimizer_guidance, which has the compiled code for the guided candidates of
the SequenceOptimizer. A compiled function should only call compiled functions of its own
file: numba compiles a function again when its file changes, but not when a function that it
calls in another file changes.
'''
import numpy as np

try:
    import numba
    NUMBA_AVAILABLE = True
# numba is optional, and it can fail to import for more reasons than not being installed
# (for example a numpy version that it does not support), so every exception is caught.
except Exception:
    NUMBA_AVAILABLE = False

# The functions that have a compiled version check USE_NUMBA every time they are called and
# use their numpy code if it is False. Setting it to False switches the compiled code off
# (the results are the same either way, the numpy code is only slower).
USE_NUMBA = NUMBA_AVAILABLE


def compiled(function):
    '''
    Decorator that compiles a function with numba if numba is available.

    Without numba the function is returned unchanged. It is not used in that case (USE_NUMBA
    is False), but it can still be called as an ordinary Python function.

    Parameters
    ----------
    function : function
        The function to compile

    Returns
    -------
    function
        The compiled function, or the function itself without numba
    '''
    if not NUMBA_AVAILABLE:
        return function
    try:
        return numba.njit(cache=True)(function)
    # numba cannot keep the compiled code on disk if it does not find a folder that it can
    # write to. The function is then compiled again in every Python session.
    except Exception:
        return numba.njit(function)


def can_be_used_for(array):
    '''
    Check if the compiled functions can be used for an array: they are switched on and the
    array holds integers, floats or True and False values.

    Parameters
    ----------
    array : np.ndarray
        Array of ternarized sequences

    Returns
    -------
    bool
        True if the compiled functions can be used. If False, the numpy code is used.
    '''
    return USE_NUMBA and isinstance(array, np.ndarray) and array.dtype.kind in 'biuf'


# numpy adds up arrays of up to this many values in one block (see pairwise_sum)
PAIRWISE_BLOCK_SIZE = 128


@compiled
def _block_sum(values, start, number):
    '''
    Add up values[start:start + number] for up to 128 values in the same order as numpy does
    (see pairwise_sum).
    '''
    if number < 8:
        total = 0.0
        for index in range(start, start + number):
            total += values[index]
        return total
    sum_0 = values[start]
    sum_1 = values[start + 1]
    sum_2 = values[start + 2]
    sum_3 = values[start + 3]
    sum_4 = values[start + 4]
    sum_5 = values[start + 5]
    sum_6 = values[start + 6]
    sum_7 = values[start + 7]
    index = 8
    last_full_block = number - (number % 8)
    while index < last_full_block:
        sum_0 += values[start + index]
        sum_1 += values[start + index + 1]
        sum_2 += values[start + index + 2]
        sum_3 += values[start + index + 3]
        sum_4 += values[start + index + 4]
        sum_5 += values[start + index + 5]
        sum_6 += values[start + index + 6]
        sum_7 += values[start + index + 7]
        index += 8
    total = ((sum_0 + sum_1) + (sum_2 + sum_3)) + ((sum_4 + sum_5) + (sum_6 + sum_7))
    # the values that do not fill a block of 8 are added one at a time
    while index < number:
        total += values[start + index]
        index += 1
    return total


@compiled
def pairwise_sum(values, start, number):
    '''
    Add up values[start:start + number] in the same order as numpy does.

    numpy adds up the values of a contiguous array with pairwise summation: blocks of
    up to 128 values are added up with 8 running sums that are combined at the end, and
    longer arrays are split in two halves that are added up separately. Adding the values
    in this order gives the same result as np.sum down to the last bit.

    Parameters
    ----------
    values : np.ndarray
        1D array of floats
    start : int
        Index of the first value to add
    number : int
        Number of values to add

    Returns
    -------
    float
        The sum of the values
    '''
    if number <= PAIRWISE_BLOCK_SIZE:
        return _block_sum(values, start, number)

    # numpy splits a longer array in two halves (the first one a multiple of 8 values), adds
    # them up in the same way and adds the two sums. The halves are kept track of here with
    # a list of the parts that still need to be done, because compiled functions that call
    # themselves cannot be kept in the cache of numba.
    part_start = np.empty(64, dtype=np.int64)
    part_number = np.empty(64, dtype=np.int64)
    # 0: nothing is done for this part, 1: the first half is being added up, 2: the second half
    part_stage = np.empty(64, dtype=np.int64)
    first_half_sum = np.empty(64, dtype=np.float64)
    part_start[0] = start
    part_number[0] = number
    part_stage[0] = 0
    depth = 0
    total = 0.0
    while depth >= 0:
        number_here = part_number[depth]
        if number_here <= PAIRWISE_BLOCK_SIZE:
            total = _block_sum(values, part_start[depth], number_here)
            depth -= 1
            continue
        half = number_here // 2
        half -= half % 8
        if part_stage[depth] == 0:
            part_stage[depth] = 1
            part_start[depth + 1] = part_start[depth]
            part_number[depth + 1] = half
            part_stage[depth + 1] = 0
            depth += 1
        elif part_stage[depth] == 1:
            first_half_sum[depth] = total
            part_stage[depth] = 2
            part_start[depth + 1] = part_start[depth] + half
            part_number[depth + 1] = number_here - half
            part_stage[depth + 1] = 0
            depth += 1
        else:
            total = first_half_sum[depth] + total
            depth -= 1
    return total


# ----------------------------------------------------------------------------------------
# kappa values
# ----------------------------------------------------------------------------------------

@compiled
def charge_counts(ternary_arrays, pos_counts, neg_counts):
    '''
    Count the positive and negative residues of every sequence.

    Parameters
    ----------
    ternary_arrays : np.ndarray
        2D array of shape (n_sequences, sequence_length) with 1 for positive, -1 for
        negative and 0 for neutral residues
    pos_counts : np.ndarray
        1D array of integers with one value per sequence. The number of positive residues
        of every sequence is written to it.
    neg_counts : np.ndarray
        1D array of integers with one value per sequence. The number of negative residues
        of every sequence is written to it.
    '''
    n_sequences, seq_length = ternary_arrays.shape
    for seq_idx in range(n_sequences):
        count_pos = 0
        count_neg = 0
        for position in range(seq_length):
            value = ternary_arrays[seq_idx, position]
            if value == 1:
                count_pos += 1
            elif value == -1:
                count_neg += 1
        pos_counts[seq_idx] = count_pos
        neg_counts[seq_idx] = count_neg


@compiled
def _patterning_asymmetry_of_sequence(ternary_arrays, seq_idx, window_size, overall_asymmetry,
                                      window_asymmetry_lookup, squared_diffs):
    '''
    Patterning asymmetry (delta) of one sequence for one window size.

    The windows slide over the sequence with a wing of window_size neutral positions on both
    sides, as in calculate_kappa.patterning_asymmetry. squared_diffs is an array that the
    values of the windows are written to before they are added up. It needs to have room
    for seq_length + window_size + 1 values.
    '''
    seq_length = ternary_arrays.shape[1]
    n_windows = seq_length + window_size + 1
    count_pos = 0
    count_neg = 0
    for window in range(n_windows):
        # Window number `window` holds the positions window - window_size to window - 1 of
        # the sequence. Compared to the window before it, position window - 1 is new and
        # position window - 1 - window_size is gone.
        entering = window - 1
        if 0 <= entering < seq_length:
            value = ternary_arrays[seq_idx, entering]
            if value == 1:
                count_pos += 1
            elif value == -1:
                count_neg += 1
        leaving = entering - window_size
        if 0 <= leaving < seq_length:
            value = ternary_arrays[seq_idx, leaving]
            if value == 1:
                count_pos -= 1
            elif value == -1:
                count_neg -= 1
        difference = window_asymmetry_lookup[count_pos * (window_size + 1) + count_neg] - overall_asymmetry
        squared_diffs[window] = difference * difference
    return pairwise_sum(squared_diffs, 0, n_windows) / n_windows


@compiled
def kappa_of_valid_sequences(ternary_arrays, overall_asymmetry_5, deltamax_5, overall_asymmetry_6, deltamax_6,
                             window_asymmetry_lookup_5, window_asymmetry_lookup_6, flatten, flatten_each_window,
                             kappa_values):
    '''
    Kappa (average of window sizes 5 and 6) of sequences that have positive and negative residues.

    This is the part of calculate_kappa.kappa that comes after the global asymmetries and
    the deltamax values of the sequences are known.

    Parameters
    ----------
    ternary_arrays : np.ndarray
        2D array of shape (n_sequences, sequence_length) with 1 for positive, -1 for
        negative and 0 for neutral residues
    overall_asymmetry_5, deltamax_5, overall_asymmetry_6, deltamax_6 : np.ndarray
        Global asymmetry and deltamax of every sequence for window sizes 5 and 6
    window_asymmetry_lookup_5, window_asymmetry_lookup_6 : np.ndarray
        Asymmetry of a window for every number of positive and negative residues in it
        (see calculate_kappa._window_asymmetry_lookup)
    flatten : bool
        If True, kappa values above 1 are set to 1
    flatten_each_window : bool
        If True, the kappa of each window size is set to 1 if it is above 1 before the two
        are averaged
    kappa_values : np.ndarray
        1D array of floats with one value per sequence. The kappa of every sequence is written
        to it, or -1.0 for sequences where deltamax of a window size is not above 0.
    '''
    n_sequences, seq_length = ternary_arrays.shape
    squared_diffs = np.empty(seq_length + 7)
    for seq_idx in range(n_sequences):
        # kappa is only calculated where both window sizes are valid
        if not (deltamax_5[seq_idx] > 0 and deltamax_6[seq_idx] > 0):
            kappa_values[seq_idx] = -1.0
            continue
        delta_5 = _patterning_asymmetry_of_sequence(ternary_arrays, seq_idx, 5, overall_asymmetry_5[seq_idx],
                                                    window_asymmetry_lookup_5, squared_diffs)
        delta_6 = _patterning_asymmetry_of_sequence(ternary_arrays, seq_idx, 6, overall_asymmetry_6[seq_idx],
                                                    window_asymmetry_lookup_6, squared_diffs)
        kappa_5 = delta_5 * (1.0 / deltamax_5[seq_idx])
        kappa_6 = delta_6 * (1.0 / deltamax_6[seq_idx])
        if flatten_each_window:
            if kappa_5 > 1.0:
                kappa_5 = 1.0
            if kappa_6 > 1.0:
                kappa_6 = 1.0
        kappa_avg = (kappa_5 + kappa_6) * 0.5
        if flatten and kappa_avg > 1.0:
            kappa_avg = 1.0
        kappa_values[seq_idx] = kappa_avg


# ----------------------------------------------------------------------------------------
# kappa minimization
# ----------------------------------------------------------------------------------------

@compiled
def _affected_windows_sum(ternary_seq, from_pos, to_pos, window_size, overall_asymmetry, squared_diffs):
    '''
    Sum of the squared differences between window asymmetry and overall asymmetry for the
    windows that hold from_pos or to_pos (see affected_windows_sum). squared_diffs is an
    array with room for 2 * window_size values.
    '''
    seq_length = ternary_seq.shape[0]
    last_window_end = seq_length - window_size + 1
    first_start = max(0, from_pos - window_size + 1)
    first_end = min(from_pos + 1, last_window_end)
    second_start = max(0, to_pos - window_size + 1)
    second_end = min(to_pos + 1, last_window_end)

    # go through the windows of both positions in increasing order, each window once
    number = 0
    for window_start in range(min(first_start, second_start), max(first_end, second_end)):
        if not (first_start <= window_start < first_end or second_start <= window_start < second_end):
            continue
        count_pos = 0
        count_neg = 0
        for position in range(window_start, window_start + window_size):
            value = ternary_seq[position]
            if value == 1:
                count_pos += 1
            elif value == -1:
                count_neg += 1
        fa_local = count_pos / window_size
        fb_local = count_neg / window_size
        denominator = fa_local + fb_local
        window_asymmetry = 0.0
        if denominator > 0:
            charge_difference = fa_local - fb_local
            window_asymmetry = (charge_difference * charge_difference) / denominator
        difference = window_asymmetry - overall_asymmetry
        squared_diffs[number] = difference * difference
        number += 1
    return pairwise_sum(squared_diffs, 0, number)


@compiled
def affected_windows_sum(ternary_seq, from_pos, to_pos, window_size, overall_asymmetry):
    '''
    Compiled version of minimize_kappa.calc_affected_windows_fast.

    Parameters
    ----------
    ternary_seq : np.ndarray
        1D array representing a single ternary sequence
    from_pos : int
        Position to swap from
    to_pos : int
        Position to swap to
    window_size : int
        Size of the sliding window
    overall_asymmetry : float
        Global asymmetry value for this sequence

    Returns
    -------
    float
        Sum of squared differences for affected windows only
    '''
    squared_diffs = np.empty(2 * window_size)
    return _affected_windows_sum(ternary_seq, from_pos, to_pos, window_size, overall_asymmetry, squared_diffs)


@compiled
def best_swap_target(ternary_seq, from_pos, candidates, window_size, overall_asymmetry, best_improvement):
    '''
    Find the position that from_pos is best swapped with.

    Every candidate is tried in order. A swap is better than the best one so far if it
    lowers the sum over the affected windows by more than best_improvement.

    Parameters
    ----------
    ternary_seq : np.ndarray
        1D array representing a single ternary sequence. The swaps are tried in this array,
        but it is the same as before when the function returns.
    from_pos : int
        Position to swap from
    candidates : np.ndarray
        Positions that from_pos could be swapped with
    window_size : int
        Size of the sliding window
    overall_asymmetry : float
        Global asymmetry value for this sequence
    best_improvement : float
        Improvement of the best swap that was found before

    Returns
    -------
    tuple
        (best improvement, best position). The position is -1 if no candidate is better
        than best_improvement.
    '''
    best_target = -1
    squared_diffs = np.empty(2 * window_size)
    for index in range(candidates.shape[0]):
        to_pos = candidates[index]
        from_value = ternary_seq[from_pos]
        to_value = ternary_seq[to_pos]
        # try the swap
        ternary_seq[from_pos] = to_value
        ternary_seq[to_pos] = from_value
        new_affected_sum = _affected_windows_sum(ternary_seq, from_pos, to_pos, window_size,
                                                 overall_asymmetry, squared_diffs)
        # revert
        ternary_seq[from_pos] = from_value
        ternary_seq[to_pos] = to_value
        old_affected_sum = _affected_windows_sum(ternary_seq, from_pos, to_pos, window_size,
                                                 overall_asymmetry, squared_diffs)
        improvement = old_affected_sum - new_affected_sum
        if improvement > best_improvement:
            best_improvement = improvement
            best_target = to_pos
    return best_improvement, best_target


@compiled
def swap_candidates(ternary_seq, from_pos, window_start, window_end, is_fixed, outside_window, inside_window):
    '''
    Get the positions that the residue at from_pos can be swapped with.

    These are the positions with a different value than from_pos that are not fixed.

    Parameters
    ----------
    ternary_seq : np.ndarray
        1D array representing a single ternary sequence
    from_pos : int
        Position to swap from
    window_start : int
        First position of the window that from_pos is in
    window_end : int
        Position after the last position of the window
    is_fixed : np.ndarray
        1D array of bool that is True for the positions that cannot be changed
    outside_window : np.ndarray
        1D array of integers with room for one value per position of the sequence. The
        positions outside of the window are written to the start of it, in increasing order.
    inside_window : np.ndarray
        1D array of integers with room for one value per position of the sequence. The
        positions inside of the window are written to the start of it, in increasing order.

    Returns
    -------
    tuple
        (number of positions outside of the window, number of positions inside of the window)
    '''
    seq_length = ternary_seq.shape[0]
    from_charge = ternary_seq[from_pos]
    num_outside = 0
    num_inside = 0
    for position in range(seq_length):
        if ternary_seq[position] != from_charge and not is_fixed[position]:
            if window_start <= position < window_end:
                inside_window[num_inside] = position
                num_inside += 1
            else:
                outside_window[num_outside] = position
                num_outside += 1
    return num_outside, num_inside


# ----------------------------------------------------------------------------------------
# moving charges to change kappa
# ----------------------------------------------------------------------------------------

@compiled
def linear_ncpr(seqs_array, window_size, result):
    '''
    Compiled version of the calculation in modify_kappa.calculate_linear_ncpr.

    Parameters
    ----------
    seqs_array : np.ndarray
        2D array of floats, where each row is a ternarized sequence
    window_size : int
        The size of the sliding window to use for calculating NCPR
    result : np.ndarray
        2D array of floats that the mean of every window of every sequence is written to. The
        sequences are padded on both ends with window_size // 2 copies of the residue at that
        end, so it has seq_length + 2 * (window_size // 2) - window_size + 1 values per sequence.
    '''
    n_sequences, seq_length = seqs_array.shape
    half_window = window_size // 2
    n_windows = seq_length + 2 * half_window - window_size + 1
    for seq_idx in range(n_sequences):
        for window in range(n_windows):
            # The values of a window are added in order from its first to its last position.
            # Position `window + offset - half_window` of the sequence is used, or the first
            # or last residue if that position is outside of the sequence (the padding).
            window_sum = 0.0
            for offset in range(window_size):
                position = window + offset - half_window
                if position < 0:
                    position = 0
                elif position >= seq_length:
                    position = seq_length - 1
                if offset == 0:
                    window_sum = seqs_array[seq_idx, position]
                else:
                    window_sum += seqs_array[seq_idx, position]
            result[seq_idx, window] = window_sum / window_size


@compiled
def charged_positions(ternary_seq, start, end, is_fixed, any_fixed, positions):
    '''
    Get the positions from start to end - 1 that hold a charged residue (1 or -1) and are
    not fixed. is_fixed is only used if any_fixed is True. The positions are written to the
    start of the array positions (it needs to have room for end - start values) in increasing
    order, and the number of positions is returned.
    '''
    number = 0
    for position in range(start, end):
        value = ternary_seq[position]
        if (value == 1 or value == -1) and not (any_fixed and is_fixed[position]):
            positions[number] = position
            number += 1
    return number


@compiled
def positions_without_value(ternary_seq, start, end, value, is_fixed, any_fixed, positions):
    '''
    Get the positions from start to end - 1 that do not hold value and are not fixed.
    is_fixed is only used if any_fixed is True. The positions are written to the start of the
    array positions (it needs to have room for end - start values) in increasing order, and
    the number of positions is returned.
    '''
    number = 0
    for position in range(start, end):
        if ternary_seq[position] != value and not (any_fixed and is_fixed[position]):
            positions[number] = position
            number += 1
    return number


@compiled
def positions_not_fixed(start, end, is_fixed, positions):
    '''
    Get the positions from start to end - 1 that are not fixed. The positions are written to
    the start of the array positions (it needs to have room for end - start values) in
    increasing order, and the number of positions is returned.
    '''
    number = 0
    for position in range(start, end):
        if not is_fixed[position]:
            positions[number] = position
            number += 1
    return number


@compiled
def charges_to_move(ternary_seq, is_fixed, any_fixed):
    '''
    Find the positive and the negative residue that increase_kappa_aggressive moves.

    The positive residues are moved to the half of the sequence that their center of mass
    is in, and the negative residues to the other half. The residue that is moved is the
    one that is furthest away from the side that it is moved to. Fixed positions are not
    counted (is_fixed is only used if any_fixed is True).

    Returns
    -------
    tuple
        (True if the sequence has positive and negative residues that can be moved,
        position of the positive residue to move, position of the negative residue to
        move, True if the positive residues are moved to the right)
    '''
    seq_length = ternary_seq.shape[0]
    num_positive = 0
    num_negative = 0
    positive_position_sum = 0
    first_positive = -1
    last_positive = -1
    first_negative = -1
    last_negative = -1
    for position in range(seq_length):
        if any_fixed and is_fixed[position]:
            continue
        value = ternary_seq[position]
        if value == 1:
            if num_positive == 0:
                first_positive = position
            last_positive = position
            num_positive += 1
            positive_position_sum += position
        elif value == -1:
            if num_negative == 0:
                first_negative = position
            last_negative = position
            num_negative += 1
    if num_positive == 0 or num_negative == 0:
        return False, 0, 0, False

    # center of mass of the positive charges
    pos_center = positive_position_sum / (num_positive + 1e-9)
    pos_target_is_right = pos_center > (seq_length - 1) / 2
    if pos_target_is_right:
        return True, first_positive, last_negative, True
    return True, last_positive, first_negative, False
