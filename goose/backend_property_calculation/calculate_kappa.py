'''
Streamlined kappa calculation module for charged residues only.

This module is optimized for:
- Charged residue kappa calculation only (K, R as positive; D, E as negative)
- np.ndarray input (from sequences_to_matrices)
- Minimal redundancy and maximum performance
- Dual-window (5 & 6) calculations as the standard
'''

from collections import OrderedDict
from functools import lru_cache
from itertools import combinations
from math import comb
from threading import Lock

import numpy as np

from goose.backend import fast_kappa


_NORMALIZATION_CACHE_SIZE = 4096
_normalization_cache = OrderedDict()
_normalization_cache_lock = Lock()


def charge_matrix_to_ternary(seq_matrix):
    """
    Convert sequence matrix to ternary array for charge-based kappa calculation.
    
    This function is optimized specifically for charged residues:
    - Positive charges: K(8), R(14) → +1
    - Negative charges: D(2), E(3) → -1
    - All others → 0
    
    Parameters
    ----------
    seq_matrix : np.ndarray
        2D array of shape (n_sequences, sequence_length) with integer amino acid codes
        
    Returns
    -------
    np.ndarray
        2D array of shape (n_sequences, sequence_length) with ternary charge values
    """
    # Use direct boolean indexing - faster than np.isin for small sets
    ternary_arrays = np.zeros_like(seq_matrix, dtype=np.int8)
    
    # Positive charges: K(8), R(14) - direct comparisons are faster than np.isin
    pos_mask = (seq_matrix == 8) | (seq_matrix == 14)
    ternary_arrays[pos_mask] = 1
    
    # Negative charges: D(2), E(3)
    neg_mask = (seq_matrix == 2) | (seq_matrix == 3)
    ternary_arrays[neg_mask] = -1
    
    return ternary_arrays


def analytical_deltamax_vectorized(ternary_arrays, window_size, overall_asymmetry, *, ordered_sum=False):
    """
    Fully vectorized analytical deltamax computation - eliminates all loops.
    
    This ultra-optimized version uses advanced NumPy broadcasting to compute
    all window positions simultaneously, providing maximum performance.
    """
    count_pos = np.sum(ternary_arrays == 1, axis=1)
    count_neg = np.sum(ternary_arrays == -1, axis=1)
    return _deltamax_from_counts(
        ternary_arrays.shape[1], count_pos, count_neg, window_size, overall_asymmetry, ordered_sum=ordered_sum,
    )


def _deltamax_from_counts(seq_length, count_pos, count_neg, window_size, overall_asymmetry, *, ordered_sum):
    n_sequences = len(count_pos)
    
    # Pre-compute constants
    winged_length = seq_length + 2 * window_size
    n_windows = winged_length - window_size + 1
    inv_window_size = 1.0 / window_size
    
    # Maximally segregated arrangement positions - these are arrays now
    pos_start = np.full(n_sequences, window_size)  # All sequences have same pos_start
    pos_end = window_size + count_pos  # Shape: (n_sequences,)
    neg_start = window_size + seq_length - count_neg
    neg_end = np.full(n_sequences, window_size + seq_length)  # All sequences have same neg_end
    
    # Create all window positions at once - shape: (n_windows,)
    window_starts = np.arange(n_windows)
    window_ends = window_starts + window_size
    
    # Broadcast for all sequences and windows - shapes: (n_sequences, n_windows)
    pos_start_bc = pos_start[:, np.newaxis]  # (n_sequences, 1)
    pos_end_bc = pos_end[:, np.newaxis]      # (n_sequences, 1)
    neg_start_bc = neg_start[:, np.newaxis]  # (n_sequences, 1)
    neg_end_bc = neg_end[:, np.newaxis]      # (n_sequences, 1)
    
    window_starts_bc = window_starts[np.newaxis, :]  # (1, n_windows)
    window_ends_bc = window_ends[np.newaxis, :]      # (1, n_windows)
    
    # Vectorized window charge calculations for ALL windows and sequences
    window_pos = np.maximum(0, 
                           np.minimum(pos_end_bc, window_ends_bc) - 
                           np.maximum(pos_start_bc, window_starts_bc))
    
    window_neg = np.maximum(0,
                           np.minimum(neg_end_bc, window_ends_bc) - 
                           np.maximum(neg_start_bc, window_starts_bc))
    
    # Calculate window asymmetries for ALL windows - shape: (n_sequences, n_windows)
    total_charges = window_pos + window_neg
    valid_windows = total_charges > 0
    
    # Initialize window asymmetries
    window_asymmetry = np.zeros((n_sequences, n_windows))
    
    if np.any(valid_windows):
        fa_local = window_pos * inv_window_size
        fb_local = window_neg * inv_window_size
        fa_plus_fb = fa_local + fb_local
        fa_minus_fb = fa_local - fb_local
        
        # Only compute for valid windows
        window_asymmetry[valid_windows] = (fa_minus_fb[valid_windows] ** 2) / fa_plus_fb[valid_windows]
    
    # Broadcast overall asymmetry and compute squared differences
    overall_asymmetry_bc = overall_asymmetry[:, np.newaxis]  # (n_sequences, 1)
    squared_diffs = (window_asymmetry - overall_asymmetry_bc) ** 2
    
    if ordered_sum:
        # Match the former small-batch loop's left-to-right addition and
        # multiplication by a reciprocal. This preserves exact tolerance ties.
        np.add.accumulate(squared_diffs, axis=1, out=squared_diffs)
        return squared_diffs[:, -1] * (1.0 / n_windows)
    return np.sum(squared_diffs, axis=1) / n_windows


def analytical_deltamax(ternary_arrays, window_size, overall_asymmetry):
    """Compute deltamax in NumPy while retaining both historical rounding paths."""
    n_sequences, seq_length = ternary_arrays.shape
    return analytical_deltamax_vectorized(
        ternary_arrays, window_size, overall_asymmetry,
        ordered_sum=n_sequences <= 50 and seq_length <= 200,
    )


@lru_cache(maxsize=None)
def _window_asymmetry_lookup(window_size):
    """
    Get the asymmetry of a window for every possible number of charges in the window.
    
    The asymmetry of a window only depends on the number of positive and negative
    charges in the window. This means the asymmetries only need to be computed once
    for each window size and can then be looked up for every window of every sequence.
    Each value is computed in the same way as it would be for a single window, so 
    the looked up values are exactly the same as computing the asymmetry of every window.
    
    Parameters
    ----------
    window_size : int
        Size of the sliding window
        
    Returns
    -------
    np.ndarray
        1D array where the value at index count_pos * (window_size + 1) + count_neg 
        is the asymmetry of a window with count_pos positive charges and 
        count_neg negative charges
    """
    # All possible numbers of positive charges (rows) and negative charges (columns) in a window
    window_count_pos, window_count_neg = np.meshgrid(
        np.arange(window_size + 1), np.arange(window_size + 1), indexing='ij'
    )
    
    # Calculate local fractions
    fa_local = window_count_pos / window_size
    fb_local = window_count_neg / window_size
    
    # Compute window asymmetries
    denominator = fa_local + fb_local
    window_asymmetry = np.zeros((window_size + 1, window_size + 1))
    valid_mask = denominator > 0
    window_asymmetry[valid_mask] = ((fa_local[valid_mask] - fb_local[valid_mask])**2) / denominator[valid_mask]
    
    return window_asymmetry.ravel()


def patterning_asymmetry(ternary_winged, window_size, overall_asymmetry):
    """
    Compute patterning asymmetry using fully vectorized sliding windows.
    
    Parameters
    ----------
    ternary_winged : np.ndarray
        2D array with wings added for proper window calculation
    window_size : int
        Size of the sliding window
    overall_asymmetry : np.ndarray
        Array of global asymmetry values for each sequence
        
    Returns
    -------
    np.ndarray
        Array of patterning asymmetry values for each sequence
    """
    n_sequences, winged_length = ternary_winged.shape
    n_windows = winged_length - window_size + 1
    
    # OPTIMIZATION: Count charges across all windows without creating a 3D array of windows.
    # Each positive charge is given a value of window_size + 1 and each negative charge is 
    # given a value of 1. The sum of the values in a window is then 
    # count_pos * (window_size + 1) + count_neg, which is a unique index for every 
    # combination of the number of positive and negative charges in a window.
    charge_values = np.where(ternary_winged == 1, window_size + 1, 0).astype(np.int32)
    charge_values += (ternary_winged == -1)
    
    # Add up the values in every window by adding the values shifted by each position in the window
    window_charge_index = charge_values[:, :n_windows].copy()
    for window_position in range(1, window_size):
        window_charge_index += charge_values[:, window_position:window_position + n_windows]
    
    # OPTIMIZATION: Look up window asymmetries rather than computing them for every window.
    # int() is used so that the window size can be any integer type (for example a numpy integer).
    window_asymmetry = _window_asymmetry_lookup(int(window_size))[window_charge_index]
    
    # Calculate squared differences from overall asymmetry
    overall_asymmetry_broadcast = overall_asymmetry[:, np.newaxis]
    squared_diffs = (window_asymmetry - overall_asymmetry_broadcast)**2
    
    # Return average patterning asymmetry
    return np.sum(squared_diffs, axis=1) / n_windows


def global_asymmetry(ternary_winged):
    """
    Compute global compositional asymmetry for multiple sequences.
    
    Parameters
    ----------
    ternary_winged : np.ndarray
        2D array with ternary charge values including wings
        
    Returns
    -------
    np.ndarray
        Array of global asymmetry values for each sequence
    """
    count_pos = np.sum(ternary_winged == 1, axis=1)
    count_neg = np.sum(ternary_winged == -1, axis=1)
    return _global_asymmetry_from_counts(count_pos, count_neg, ternary_winged.shape[1])


def _global_asymmetry_from_counts(count_pos, count_neg, winged_length):
    fa = count_pos / winged_length
    fb = count_neg / winged_length
    
    # Compute asymmetry
    denominator = fa + fb
    asymmetry = np.zeros(len(count_pos))
    valid_mask = denominator > 0
    asymmetry[valid_mask] = ((fa[valid_mask] - fb[valid_mask])**2) / denominator[valid_mask]
    
    return asymmetry


def _composition_normalizations(length, count_pos, count_neg, *, ordered_sum):
    """Get the global asymmetries and deltamax values for windows 5 and 6."""
    keys = [(length, pos, neg, ordered_sum) for pos, neg in zip(count_pos.tolist(), count_neg.tolist())]
    normalizations = {}
    missing = []
    with _normalization_cache_lock:
        for key in dict.fromkeys(keys):
            value = _normalization_cache.get(key)
            if value is None:
                missing.append(key)
            else:
                _normalization_cache.move_to_end(key)
                normalizations[key] = value

    if missing:
        positive = np.array([key[1] for key in missing])
        negative = np.array([key[2] for key in missing])
        columns = []
        # Batch cold compositions too, so a varied batch does not invoke
        # the NumPy kernel once per sequence.
        for window in (5, 6):
            overall = _global_asymmetry_from_counts(positive, negative, length + 2 * window)
            deltamax = _deltamax_from_counts(length, positive, negative, window, overall, ordered_sum=ordered_sum)
            columns.extend((overall, deltamax))
        computed = dict(zip(missing, zip(*columns)))
        normalizations.update(computed)

        with _normalization_cache_lock:
            _normalization_cache.update(computed)
            while len(_normalization_cache) > _NORMALIZATION_CACHE_SIZE:
                _normalization_cache.popitem(last=False)

    # If every sequence has the same composition (as when sequences are made for one FCR and
    # NCPR), the values are the same for every sequence. Repeating them is much faster for many
    # sequences than making the array from one tuple per sequence, and gives the same array.
    if len(normalizations) == 1:
        return np.repeat(np.array(normalizations[keys[0]])[:, np.newaxis], len(keys), axis=1)
    return np.array([normalizations[key] for key in keys]).T


def _kappa_with_numba(ternary_arrays, flatten, flatten_each_window):
    """
    Calculate kappa for ternarized sequences with the compiled functions in fast_kappa.

    This does the same as the part of kappa() that comes after the sequences are ternarized and
    returns exactly the same values. The charges are counted and the sliding windows are evaluated
    by compiled code, which is much faster for a small number of sequences than the numpy code.

    Parameters
    ----------
    ternary_arrays : np.ndarray
        2D array of shape (n_sequences, sequence_length) with ternary charge values
    flatten : bool
        If True, kappa values above 1 will be set to 1
    flatten_each_window : bool
        If True, the kappa of each window size is set to 1 if it is above 1 before the two
        are averaged

    Returns
    -------
    np.ndarray
        Array of kappa values (average of window sizes 5 and 6) for each sequence
    """
    n_sequences, seq_length = ternary_arrays.shape
    # The compiled functions write their results to arrays that are passed in (see fast_kappa
    # for why they do not return arrays).
    pos_counts = np.empty(n_sequences, dtype=np.int64)
    neg_counts = np.empty(n_sequences, dtype=np.int64)
    fast_kappa.charge_counts(ternary_arrays, pos_counts, neg_counts)
    valid_sequences = (pos_counts > 0) & (neg_counts > 0)
    kappa_avg = np.full(n_sequences, -1.0)
    n_valid = int(np.count_nonzero(valid_sequences))
    if n_valid == 0:
        return kappa_avg

    # Only process valid sequences. If every sequence is valid, no copies are needed.
    if n_valid == n_sequences:
        valid_ternary = ternary_arrays
    else:
        valid_ternary = ternary_arrays[valid_sequences]
        pos_counts = pos_counts[valid_sequences]
        neg_counts = neg_counts[valid_sequences]

    # the summation order is selected from the number of valid rows, as in kappa()
    overall_asymmetry_5, deltamax_5, overall_asymmetry_6, deltamax_6 = _composition_normalizations(
        seq_length, pos_counts, neg_counts, ordered_sum=n_valid <= 50 and seq_length <= 200,
    )
    valid_kappa = np.empty(n_valid)
    fast_kappa.kappa_of_valid_sequences(
        valid_ternary, overall_asymmetry_5, deltamax_5, overall_asymmetry_6, deltamax_6,
        _window_asymmetry_lookup(5), _window_asymmetry_lookup(6), bool(flatten), bool(flatten_each_window),
        valid_kappa,
    )
    kappa_avg[valid_sequences] = valid_kappa
    return kappa_avg


def kappa(seq_matrix, flatten=False, is_ternarized=False, flatten_each_window=False):
    """
    Calculate kappa for charged residues using dual windows (5 and 6) for maximum performance.
    
    This is the primary function for kappa calculation, optimized for the standard
    approach of averaging window sizes 5 and 6.
    
    Parameters
    ----------
    seq_matrix : np.ndarray
        2D array of shape (n_sequences, sequence_length) with integer amino acid codes
    flatten : bool, optional
        If True, kappa values above 1 will be set to 1
    is_ternarized : bool, optional
        If True, seq_matrix is already in ternary format (1 for positive, -1 for negative, 0 for neutral)
    flatten_each_window : bool, optional
        If True, the kappa of each window size (5 and 6) is set to 1 if it is above 1 before the
        two are averaged. This is how Sparrow calculates kappa. It only makes a difference for
        sequences with many more charges of one sign than of the other. GOOSE's sequence generation
        and kappa optimization use True, so that their kappa values are the values that Sparrow gives.
        
    Returns
    -------
    np.ndarray
        Array of kappa values (average of window sizes 5 and 6) for each sequence
    """
    n_sequences, seq_length = seq_matrix.shape
    
    # Input validation
    if seq_length < 6:  # Need at least 6 for window_size=6
        return np.full(n_sequences, -1.0)
    
    # Convert to ternary charge array ONCE
    if not is_ternarized:
        ternary_arrays = charge_matrix_to_ternary(seq_matrix)
    else:
        ternary_arrays = seq_matrix.astype(np.int8)

    # The rest of this function is also available as compiled code that returns the same values.
    if fast_kappa.USE_NUMBA:
        return _kappa_with_numba(ternary_arrays, flatten, flatten_each_window)
    
    # Check for valid sequences ONCE with faster operations
    pos_counts = np.sum(ternary_arrays == 1, axis=1)
    neg_counts = np.sum(ternary_arrays == -1, axis=1)
    valid_sequences = (pos_counts > 0) & (neg_counts > 0)
    
    if not np.any(valid_sequences):
        return np.full(n_sequences, -1.0)
    
    # Pre-allocate result array
    kappa_avg = np.full(n_sequences, -1.0)
    
    # Only process valid sequences to save computation
    valid_indices = np.where(valid_sequences)[0]
    if len(valid_indices) == 0:
        return kappa_avg
    
    # Extract only valid sequences for processing
    valid_ternary = ternary_arrays[valid_sequences]
    n_valid = valid_ternary.shape[0]
    
    # OPTIMIZATION: Create both winged arrays in a single allocation
    # Use the larger wing size (6) and create views for the smaller one
    max_wing = 6
    winged_length = seq_length + 2 * max_wing  # 2 * 6 = 12
    ternary_winged_6 = np.zeros((n_valid, winged_length), dtype=np.int8)
    ternary_winged_6[:, max_wing:max_wing+seq_length] = valid_ternary
    
    # Create view for window size 5 (trim 1 from each side)
    ternary_winged_5 = ternary_winged_6[:, 1:-1]
    
    # Both historical summation orders must retain their own cached values.
    # Select the order from the full set of valid rows, not just cache misses.
    overall_asymmetry_5, deltamax_5, overall_asymmetry_6, deltamax_6 = _composition_normalizations(
        seq_length, pos_counts[valid_sequences], neg_counts[valid_sequences],
        ordered_sum=n_valid <= 50 and seq_length <= 200,
    )
    delta_5 = patterning_asymmetry(ternary_winged_5, 5, overall_asymmetry_5)
    delta_6 = patterning_asymmetry(ternary_winged_6, 6, overall_asymmetry_6)
    
    # Calculate kappa values for both window sizes - vectorized operations
    valid_5 = deltamax_5 > 0
    valid_6 = deltamax_6 > 0
    both_valid = valid_5 & valid_6
    
    # Only compute where both window sizes are valid
    if np.any(both_valid):
        # OPTIMIZATION: Pre-compute reciprocals to avoid division in tight loop
        inv_deltamax_5 = 1.0 / deltamax_5[both_valid]
        inv_deltamax_6 = 1.0 / deltamax_6[both_valid]
        
        kappa_5_valid = delta_5[both_valid] * inv_deltamax_5
        kappa_6_valid = delta_6[both_valid] * inv_deltamax_6
        if flatten_each_window:
            kappa_5_valid = np.minimum(kappa_5_valid, 1.0)
            kappa_6_valid = np.minimum(kappa_6_valid, 1.0)
        kappa_avg_valid = (kappa_5_valid + kappa_6_valid) * 0.5
        
        if flatten:
            kappa_avg_valid = np.minimum(kappa_avg_valid, 1.0)
        
        # Map back to original indices
        kappa_avg[valid_indices[both_valid]] = kappa_avg_valid
    
    return kappa_avg


@lru_cache(maxsize=64)
def _small_composition_kappas(length, positive, negative):
    """Return the distinct kappa scores for a bounded charge-pattern space."""
    if not 6 <= length <= 128 or min(positive, negative) <= 0 or positive + negative > length:
        return None

    # Anchor the first charge at position zero. The padded windows keep all
    # local contributions when charges are translated, so this only reorders
    # the terms in the score. The fraction of arrangements charged at zero is
    # (positive + negative) / length.
    charged = int(positive) + int(negative)
    num_patterns = comb(length, positive) * comb(length - positive, negative) * charged // length
    if num_patterns > 4096:
        return None

    patterns = np.zeros((num_patterns, length), dtype=np.int8)
    positions = range(1, length)
    row = 0
    for first_charge in (1, -1):
        remaining_positive = positive - (first_charge == 1)
        remaining_negative = negative - (first_charge == -1)
        for positives in combinations(positions, remaining_positive):
            remaining = sorted(set(positions).difference(positives))
            for negatives in combinations(remaining, remaining_negative):
                patterns[row, 0] = first_charge
                patterns[row, list(positives)] = 1
                patterns[row, list(negatives)] = -1
                row += 1

    # Score the patterns as the kappa optimizer does (and as Sparrow does): the kappa of each
    # window size is set to 1 if it is above 1.
    return np.unique(kappa(patterns, is_ternarized=True, flatten_each_window=True))


def kappa_target_is_unreachable(length, positive, negative, target, tolerance):
    """Reject a target only when exhaustive charge-pattern scoring rules it out."""
    scores = _small_composition_kappas(length, positive, negative)
    if scores is None:
        return False
    # Translation and the larger scoring batch can change floating-point
    # summation order. Defer ties to the optimizer's original tolerance check.
    return not bool(np.any(np.abs(scores - target) <= tolerance + 1e-12))


# Number of residues that the calculation of the lowest kappa keeps track of. With the last 5
# residues of a sequence, every window of 5 or 6 residues that a new residue completes is known.
_LOWEST_KAPPA_HISTORY = 5
_LOWEST_KAPPA_NUM_HISTORIES = 3 ** _LOWEST_KAPPA_HISTORY
# The lowest kappa is only calculated if the size of its table times the sequence length is at
# most this value. A calculation of that size takes about half a second. For larger sequences
# the lowest kappa is not known.
_LOWEST_KAPPA_MAX_TABLE_STEPS = 2e8


@lru_cache(maxsize=None)
def _history_charge_counts():
    """
    Get the number of positive and negative residues in the most recent residues of every history.

    A history is the last 5 residues of a sequence, written as a number in base 3 (0 for a neutral,
    1 for a positive and 2 for a negative residue) with the most recent residue as the lowest digit.

    Returns
    -------
    tuple of np.ndarray
        Two arrays of shape (number of histories, 5). Column k - 1 holds the number of positive
        (first array) or negative (second array) residues in the k most recent residues.
    """
    histories = np.arange(_LOWEST_KAPPA_NUM_HISTORIES)
    residues = np.stack([(histories // 3 ** back) % 3 for back in range(_LOWEST_KAPPA_HISTORY)], axis=1)
    return np.cumsum(residues == 1, axis=1), np.cumsum(residues == 2, axis=1)


def _lowest_kappa_window_costs(length, positive, negative, window_size):
    """
    Get what every window of one window size adds to kappa.

    The kappa of a window size is the sum over all windows of (window asymmetry - overall
    asymmetry)^2, divided by the number of windows and by deltamax. The asymmetry of a window
    only depends on the number of positive and negative residues in the window.

    Parameters
    ----------
    length : int
        Length of the sequence
    positive : int
        Number of positive residues in the sequence
    negative : int
        Number of negative residues in the sequence
    window_size : int
        Size of the sliding window (5 or 6)

    Returns
    -------
    tuple or None
        (step_costs, end_costs, outside_cost). step_costs[residue][history] is what the window
        adds that is completed when the residue (0 neutral, 1 positive, 2 negative) follows the
        history. end_costs[history] is what the windows add that run past the end of a sequence
        that ends with the history. outside_cost is what the two windows add that are completely
        outside of the sequence. None if kappa is not defined for the composition.
    """
    positive_recent, negative_recent = _history_charge_counts()
    count_pos, count_neg = np.array([positive]), np.array([negative])
    overall_asymmetry = _global_asymmetry_from_counts(count_pos, count_neg, length + 2 * window_size)
    deltamax = _deltamax_from_counts(length, count_pos, count_neg, window_size, overall_asymmetry, ordered_sum=False)
    if deltamax[0] <= 0:
        return None
    window_asymmetry = _window_asymmetry_lookup(window_size).reshape(window_size + 1, window_size + 1)
    # the windows are counted over the sequence with a wing of neutral positions on both sides
    num_windows = length + window_size + 1
    costs = (window_asymmetry - overall_asymmetry[0]) ** 2 / (num_windows * deltamax[0])

    # the window that a new residue completes holds that residue and the window_size - 1 residues before it
    step_costs = [costs[positive_recent[:, window_size - 2] + (residue == 1),
                        negative_recent[:, window_size - 2] + (residue == 2)] for residue in range(3)]
    # the windows that run into the wing after the sequence hold its last 1 to window_size - 1 residues
    end_costs = np.zeros(_LOWEST_KAPPA_NUM_HISTORIES)
    for num_residues in range(1, window_size):
        end_costs += costs[positive_recent[:, num_residues - 1], negative_recent[:, num_residues - 1]]
    return step_costs, end_costs, 2 * costs[0, 0]


def _lowest_total_cost(length, num_neutral, num_positive, num_negative, step_costs, end_costs):
    """
    Get the lowest total cost over all orders of the residues of a sequence.

    The orders are built one residue at a time. For every history and every number of residues
    that have been used, only the lowest cost of all orders that end that way is kept, because
    what the remaining residues add does not depend on anything else. This gives the lowest total
    cost of all orders without looking at each of them. The two rarest of the three kinds of
    residues are counted in the table (the number of residues of the third kind follows from the
    position), which keeps the table small for sequences that are nearly all charged.

    Parameters
    ----------
    length : int
        Length of the sequence
    num_neutral : int
        Number of neutral residues
    num_positive : int
        Number of positive residues
    num_negative : int
        Number of negative residues
    step_costs : list of np.ndarray
        step_costs[residue][history] is the cost of adding the residue after the history
    end_costs : np.ndarray
        end_costs[history] is the cost of ending the sequence with the history

    Returns
    -------
    float
        The lowest total cost
    """
    counts = (num_neutral, num_positive, num_negative)
    first, second, _ = sorted(range(3), key=lambda kind: counts[kind])
    size_first, size_second = counts[first] + 1, counts[second] + 1
    num_histories = _LOWEST_KAPPA_NUM_HISTORIES

    # lowest cost for every (history, residues of the first kind used, residues of the second kind used).
    # Before the sequence there are only neutral positions (the wing), which is history 0.
    table = np.full((num_histories, size_first, size_second), np.inf)
    table[0, 0, 0] = 0.0
    for _ in range(length):
        new_table = np.full((num_histories // 3, 3, size_first, size_second), np.inf)
        for residue in range(3):
            # histories that only differ in their oldest residue become the same history
            candidates = (table + step_costs[residue][:, np.newaxis, np.newaxis]).reshape(
                3, num_histories // 3, size_first, size_second)
            lowest = candidates.min(axis=0)
            if residue == first:
                new_table[:, residue, 1:, :] = lowest[:, :-1, :]
            elif residue == second:
                new_table[:, residue, :, 1:] = lowest[:, :, :-1]
            else:
                new_table[:, residue] = lowest
        table = new_table.reshape(num_histories, size_first, size_second)
    # Only the orders that have used all residues of the first and the second kind are complete. The
    # rest of their positions hold the third kind, so they have the right number of it as well.
    return float(np.min(table[:, counts[first], counts[second]] + end_costs))


def lowest_kappa_table_steps(length, positive, negative):
    """
    Get the size of the table that the lowest kappa is calculated with times the sequence length.

    The time that lowest_possible_kappa takes is proportional to this number (about half a
    second for _LOWEST_KAPPA_MAX_TABLE_STEPS).

    Parameters
    ----------
    length : int
        Length of the sequence
    positive : int
        Number of positive residues in the sequence
    negative : int
        Number of negative residues in the sequence

    Returns
    -------
    int
        Number of entries of the table times the sequence length
    """
    rarest, second_rarest, _ = sorted((length - positive - negative, positive, negative))
    return _LOWEST_KAPPA_NUM_HISTORIES * (rarest + 1) * (second_rarest + 1) * length


def _lowest_kappa_is_calculated(length, positive, negative):
    """Check that kappa is defined for the composition and that the calculation is not too large."""
    if length < 6 or min(positive, negative) < 1 or positive + negative > length:
        return False
    return lowest_kappa_table_steps(length, positive, negative) <= _LOWEST_KAPPA_MAX_TABLE_STEPS


@lru_cache(maxsize=256)
def lowest_possible_kappa(length, positive, negative):
    """
    Get the lowest kappa that the residues of a sequence can have in any order.

    kappa only depends on which positions hold a positive, a negative or a neutral residue, so the
    lowest kappa only depends on the length of a sequence and on its number of positive and negative
    residues. It is calculated without a search (see _lowest_total_cost). kappa is calculated as
    Sparrow calculates it, with the kappa of each window size set to 1 if it is above 1.

    Parameters
    ----------
    length : int
        Length of the sequence
    positive : int
        Number of positive residues in the sequence
    negative : int
        Number of negative residues in the sequence

    Returns
    -------
    float or None
        The lowest kappa. No order of the residues has a kappa below it. If it is 0.5 or lower,
        it is the kappa of the order with the lowest kappa. If it is higher, the kappa of the
        order with the lowest kappa can be slightly higher than the value that is returned.
        None if kappa is not defined for the composition or if the calculation would be too
        large (see _LOWEST_KAPPA_MAX_TABLE_STEPS).
    """
    if not _lowest_kappa_is_calculated(length, positive, negative):
        return None
    num_neutral = length - positive - negative
    window_costs = [_lowest_kappa_window_costs(length, positive, negative, window_size) for window_size in (5, 6)]
    if None in window_costs:
        return None
    (step_5, end_5, outside_5), (step_6, end_6, outside_6) = window_costs

    # lowest average of the two window sizes without setting values above 1 to 1
    average_step = [0.5 * (step_5[residue] + step_6[residue]) for residue in range(3)]
    lowest_average = _lowest_total_cost(length, num_neutral, positive, negative, average_step,
                                        0.5 * (end_5 + end_6)) + 0.5 * (outside_5 + outside_6)
    if lowest_average <= 0.5:
        # An order with a window size above 1 has a kappa of at least 0.5 (that window size
        # counts as 1), so no order is below the lowest average.
        return lowest_average
    # An order either has both window sizes at 1 or below, so that its kappa is at least the lowest
    # average, or one window size counts as 1 and the other one is at least its own lowest value.
    lowest_window = min(_lowest_total_cost(length, num_neutral, positive, negative, step_5, end_5) + outside_5,
                        _lowest_total_cost(length, num_neutral, positive, negative, step_6, end_6) + outside_6)
    return min(lowest_average, 0.5 + 0.5 * min(1.0, lowest_window))


def kappa_target_is_below_lowest_kappa(length, positive, negative, target, tolerance):
    """
    Check if a kappa target cannot be reached because every order of the residues of a sequence
    has a higher kappa.

    Parameters
    ----------
    length : int
        Length of the sequence
    positive : int
        Number of positive residues in the sequence
    negative : int
        Number of negative residues in the sequence
    target : float
        Target kappa value
    tolerance : float
        Acceptable difference from the target kappa

    Returns
    -------
    bool
        True if no order of the residues is within tolerance of the target. False if there can
        be one, which includes the sequences that the lowest kappa is not calculated for.
    """
    lowest = lowest_possible_kappa(int(length), int(positive), int(negative))
    if lowest is None:
        return False
    # The lowest kappa is added up in a different order than kappa() adds up the same values, so
    # the two can differ in the last digits. A target that is that close is left to the optimizer.
    return bool(target + tolerance < lowest - 1e-9)
