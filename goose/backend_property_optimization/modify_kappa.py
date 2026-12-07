import numpy as np

from goose.backend import fast_kappa

# np.random.choice as it is when this module is imported. This is used to check if
# np.random.choice has been replaced by something else (see choose_random_value).
NUMPY_RANDOM_CHOICE = np.random.choice

# Passed to the compiled functions in fast_kappa when no positions are fixed (they do not
# look at it in that case).
NO_FIXED_POSITIONS = np.zeros(0, dtype=bool)


def get_fixed_positions(fixed_indices, seq_length):
    '''
    Get the fixed positions as an array of True and False for the compiled functions in fast_kappa.

    Parameters
    ----------
    fixed_indices : list or np.ndarray or None
        Indices to keep constant during optimization. If None, all positions can be modified.
    seq_length : int
        Length of the sequences

    Returns
    -------
    tuple
        (array that is True at the fixed positions, True if fixed_indices is not None)
    '''
    if fixed_indices is None:
        return NO_FIXED_POSITIONS, False
    is_fixed = np.zeros(seq_length, dtype=bool)
    is_fixed[np.array(fixed_indices)] = True
    return is_fixed, True


def choose_random_value(values):
    '''
    Choose a single random value from a 1D numpy array.

    np.random.choice is slow when only one value is chosen. Choosing a random index
    with np.random.randint returns exactly the same value and uses the random number
    generator in exactly the same way, but is about 3 times faster. If np.random.choice
    has been replaced with a different function (for example, in a test), that function
    is used instead so that it still controls which value is chosen.

    Parameters
    ----------
    values : np.ndarray
        1D array of values to choose from. Can not be empty.

    Returns
    -------
    The value that was chosen (the same type that np.random.choice returns).
    '''
    if np.random.choice is NUMPY_RANDOM_CHOICE:
        return values[np.random.randint(0, len(values))]
    return np.random.choice(values)


def calculate_linear_ncpr(ternarized_seqs, window_size):
    '''
    Pure numpy implementation that sums shifted copies of the sequences for maximum efficiency.
    
    Parameters
    ----------
    ternarized_seqs : list of np.ndarray
        List of ternarized sequences, where each sequence is a 2D numpy array.
    window_size : int
        The size of the sliding window to use for calculating NCPR.
    
    Returns
    -------
    np.ndarray
        A 2D numpy array where each row corresponds to a sequence and each column corresponds to a position in the sequence.
        The values are the linear NCPR calculated for each position in the sequence.
    '''
    # Convert to numpy array
    seqs_array = np.array(ternarized_seqs, dtype=float)
    n_sequences, seq_length = seqs_array.shape

    # The compiled version of the calculation below returns the same values.
    if fast_kappa.USE_NUMBA:
        # the sequences are padded with window_size // 2 residues on both ends (see below)
        n_windows = seq_length + 2 * (window_size // 2) - window_size + 1
        linear_ncpr = np.empty((n_sequences, n_windows))
        fast_kappa.linear_ncpr(seqs_array, window_size, linear_ncpr)
        # keep the memory layout the same as the input sequences (see the end of this function)
        if seqs_array.flags.fnc:
            linear_ncpr = np.asfortranarray(linear_ncpr)
        return linear_ncpr
    
    # Pad sequences to handle edge effects. Each end of the sequence is padded 
    # with the value at that end of the sequence (same as np.pad with mode='edge',
    # but without the overhead of np.pad).
    half_window = window_size // 2
    padded_seqs = np.empty((n_sequences, seq_length + 2 * half_window), dtype=float)
    padded_seqs[:, half_window:half_window + seq_length] = seqs_array
    padded_seqs[:, :half_window] = seqs_array[:, :1]
    padded_seqs[:, half_window + seq_length:] = seqs_array[:, -1:]
    
    # Sum the values in each sliding window for all sequences at once. This is done by
    # adding the padded sequences shifted by each position in the window, which adds the
    # values in each window in order from the first to the last position in the window.
    # Ternarized sequences only contain -1, 0, and 1, so the window sums are exact.
    n_windows = padded_seqs.shape[1] - window_size + 1
    window_sums = padded_seqs[:, :n_windows].copy()
    for window_position in range(1, window_size):
        window_sums += padded_seqs[:, window_position:window_position + n_windows]
    
    # Calculate mean across the window dimension
    linear_ncpr = window_sums / window_size
    
    # Keep the memory layout the same as the input sequences. If the sequences are in
    # Fortran order (for example after selecting columns from an array), the linear NCPR
    # is also returned in Fortran order. The values are the same either way, but the order
    # that numpy adds values up in later calculations depends on the memory layout.
    if seqs_array.flags.fnc:
        linear_ncpr = np.asfortranarray(linear_ncpr)
    
    return linear_ncpr

def decrease_kappa(ternarized_sequences, fixed_indices=None):
    '''
    Function to decrease the kappa value of a sequence by applying a sliding window approach.
    This function is vectorized for efficiency.
    
    Parameters
    ----------
    ternarized_sequences : list of np.ndarray
        List of ternarized sequences, where each sequence is a 2D numpy array.
    fixed_indices : list or np.ndarray, optional
        Indices to keep constant during optimization. If None, all positions can be modified.
    
    Returns
    -------
    list of np.ndarray
        Modified ternarized sequences with charges moved to decrease kappa.
    '''
    # Convert to numpy array for easier manipulation
    seqs_array = np.array(ternarized_sequences)
    n_sequences, seq_length = seqs_array.shape
    window_size = 5
    half_window = window_size // 2

    # The version of this function that uses compiled code makes the same change to the
    # sequences and uses the random number generator in the same way.
    if fast_kappa.can_be_used_for(seqs_array):
        return _decrease_kappa_with_numba(seqs_array, fixed_indices)
    
    # Handle fixed indices
    if fixed_indices is not None:
        fixed_indices = np.array(fixed_indices)
        # Create a mask for positions that can be modified
        modifiable_mask = np.ones(seq_length, dtype=bool)
        modifiable_mask[fixed_indices] = False
    
    # Calculate the linear NCPR for each sequence
    linear_ncpr = calculate_linear_ncpr(seqs_array, window_size=window_size)
    
    # Create a copy of the sequences to modify
    modified_sequences = seqs_array.copy()
    
    # Vectorized selection of random indices
    sorted_indices = np.argsort(linear_ncpr, axis=1)
    num_to_choose = max(1, seq_length // 10)
    
    # For each sequence, choose a random index from the first 10% of sorted indices
    first_indices_cols = np.random.randint(0, num_to_choose, size=n_sequences)
    random_first_indices = sorted_indices[np.arange(n_sequences), first_indices_cols]

    # For each sequence, choose a random index from the last 10% of sorted indices
    last_indices_cols = np.random.randint(0, num_to_choose, size=n_sequences)
    random_last_indices = sorted_indices[np.arange(n_sequences), -last_indices_cols - 1]

    # Process each sequence individually for the charge moving logic
    for seq_idx in range(n_sequences):
        seq = seqs_array[seq_idx]
        random_first_index = random_first_indices[seq_idx]
        random_last_index = random_last_indices[seq_idx]

        # Find the charged positions in the first window, filtered by modifiable indices.
        # Only the positions in the window need to be checked for charged residues. This
        # is faster than getting all charged positions in the sequence and intersecting
        # them with the positions in the window.
        first_window_start = max(0, random_first_index - half_window)
        first_window_end = min(seq_length, random_first_index + half_window + 1)
        first_window_positions = np.arange(first_window_start, first_window_end)
        first_window_charged_mask = np.abs(seq[first_window_start:first_window_end]) == 1
        if fixed_indices is not None:
            first_window_charged_mask = first_window_charged_mask & modifiable_mask[first_window_start:first_window_end]
        first_window_charged_positions = first_window_positions[first_window_charged_mask]
        
        if len(first_window_charged_positions) == 0:
            continue
        
        random_first_pos = choose_random_value(first_window_charged_positions)
        
        # Find a random position in the last window, filtered by modifiable indices
        last_window_start = max(0, random_last_index - half_window)
        last_window_end = min(seq_length, random_last_index + half_window + 1)
        last_window_positions = np.arange(last_window_start, last_window_end)
        if fixed_indices is not None:
            last_window_positions = last_window_positions[modifiable_mask[last_window_start:last_window_end]]
        
        if len(last_window_positions) == 0:
            continue

        random_last_position = choose_random_value(last_window_positions)
        
        # Move the charge
        if random_first_pos != random_last_position:
            displaced_value = modified_sequences[seq_idx, random_last_position]
            charge_value = modified_sequences[seq_idx, random_first_pos]
            modified_sequences[seq_idx, random_last_position] = charge_value
            modified_sequences[seq_idx, random_first_pos] = displaced_value
            
    # Convert back to list of arrays
    return [modified_sequences[i] for i in range(len(modified_sequences))]


def _decrease_kappa_with_numba(seqs_array, fixed_indices):
    '''
    Version of decrease_kappa that finds the positions in the two windows with compiled
    code (fast_kappa). It makes exactly the same change to the sequences as the numpy code
    in decrease_kappa and uses the random number generator in exactly the same way.

    Parameters
    ----------
    seqs_array : np.ndarray
        2D array where each row is a ternarized sequence
    fixed_indices : list or np.ndarray, optional
        Indices to keep constant during optimization. If None, all positions can be modified.

    Returns
    -------
    list of np.ndarray
        Modified ternarized sequences with charges moved to decrease kappa.
    '''
    n_sequences, seq_length = seqs_array.shape
    window_size = 5
    half_window = window_size // 2
    is_fixed, any_fixed = get_fixed_positions(fixed_indices, seq_length)
    # array that the compiled functions write the positions to that they find in a window
    window_positions = np.empty(2 * half_window + 1, dtype=np.int64)

    # Calculate the linear NCPR for each sequence
    linear_ncpr = calculate_linear_ncpr(seqs_array, window_size=window_size)

    # Create a copy of the sequences to modify
    modified_sequences = seqs_array.copy()

    sorted_indices = np.argsort(linear_ncpr, axis=1)
    num_to_choose = max(1, seq_length // 10)

    # For each sequence, choose a random index from the first 10% of sorted indices and then a
    # random index from the last 10% of sorted indices. For a single sequence the two random
    # numbers are drawn one at a time, which uses the random number generator in the same way
    # as drawing an array with one number, but is faster.
    if n_sequences == 1:
        first_indices_cols = [np.random.randint(0, num_to_choose)]
        last_indices_cols = [np.random.randint(0, num_to_choose)]
    else:
        first_indices_cols = np.random.randint(0, num_to_choose, size=n_sequences)
        last_indices_cols = np.random.randint(0, num_to_choose, size=n_sequences)

    # Process each sequence individually for the charge moving logic
    for seq_idx in range(n_sequences):
        seq = seqs_array[seq_idx]
        random_first_index = int(sorted_indices[seq_idx, first_indices_cols[seq_idx]])
        random_last_index = int(sorted_indices[seq_idx, -last_indices_cols[seq_idx] - 1])

        # Find the charged positions in the first window, filtered by modifiable indices
        num_charged = fast_kappa.charged_positions(
            seq, max(0, random_first_index - half_window), min(seq_length, random_first_index + half_window + 1),
            is_fixed, any_fixed, window_positions)

        if num_charged == 0:
            continue

        random_first_pos = choose_random_value(window_positions[:num_charged])

        # Find a random position in the last window, filtered by modifiable indices
        last_window_start = max(0, random_last_index - half_window)
        last_window_end = min(seq_length, random_last_index + half_window + 1)
        if any_fixed:
            num_not_fixed = fast_kappa.positions_not_fixed(last_window_start, last_window_end, is_fixed, window_positions)
            last_window_positions = window_positions[:num_not_fixed]
        else:
            last_window_positions = np.arange(last_window_start, last_window_end)

        if len(last_window_positions) == 0:
            continue

        random_last_position = choose_random_value(last_window_positions)

        # Move the charge
        if random_first_pos != random_last_position:
            displaced_value = modified_sequences[seq_idx, random_last_position]
            charge_value = modified_sequences[seq_idx, random_first_pos]
            modified_sequences[seq_idx, random_last_position] = charge_value
            modified_sequences[seq_idx, random_first_pos] = displaced_value

    # Convert back to list of arrays
    return [modified_sequences[i] for i in range(len(modified_sequences))]


def increase_kappa(ternarized_sequences, window_size=5, fixed_indices=None):
    '''
    Moves a negative residue to the more negative half of the sequence and a positive residue to the more positive half of the sequence.
    Fully vectorized implementation for improved performance - removes the for loop entirely.
    
    Parameters
    ----------
    ternarized_sequences : list of np.ndarray
        List of ternarized sequences, where each sequence is a 2D numpy array.
    window_size : int, optional
        The size of the sliding window to use for calculating NCPR. Default is 5
    fixed_indices : list or np.ndarray, optional
        Indices to keep constant during optimization. If None, all positions can be modified.
    Returns
    -------
    list of np.ndarray
        List of modified sequences with increased kappa values.
    '''
    # Calculate the linear NCPR for each sequence
    linear_ncpr = calculate_linear_ncpr(ternarized_sequences, window_size=window_size)
    # get the mean for the first half of the sequence 
    mean_first_half = np.mean(linear_ncpr[:, :linear_ncpr.shape[1] // 2], axis=1)
    # get the mean for the second half of the sequence
    mean_second_half = np.mean(linear_ncpr[:, linear_ncpr.shape[1] // 2:], axis=1)
    
    quarter_length = linear_ncpr.shape[1] // 4
    if np.mean(mean_first_half) > np.mean(mean_second_half):
        # set positive positions to the indices at the first 1/4 of the sequence
        positive_positions = np.arange(quarter_length)
        negative_positions = np.arange(quarter_length*3, linear_ncpr.shape[1])
    else:
        # set positive positions to the indices at the last 1/4 of the sequence
        negative_positions = np.arange(quarter_length)
        positive_positions = np.arange(quarter_length*3, linear_ncpr.shape[1])
    
    # Convert to numpy array for easier manipulation
    seqs_array = np.array(ternarized_sequences)
    n_sequences, seq_length = seqs_array.shape
    
    # Handle fixed indices
    if fixed_indices is not None:
        fixed_indices = np.array(fixed_indices)
        # Create a mask for positions that can be modified
        modifiable_mask = np.ones(seq_length, dtype=bool)
        modifiable_mask[fixed_indices] = False
    
    # Create modified sequences as a copy
    modified_sequences = seqs_array.copy()
    
    # Vectorized analysis: find all charge positions across all sequences
    positive_masks = (seqs_array == 1)  # Shape: (n_sequences, seq_length)
    negative_masks = (seqs_array == -1)  # Shape: (n_sequences, seq_length)
    neutral_masks = (seqs_array == 0)    # Shape: (n_sequences, seq_length)
    
    # Apply fixed indices constraint - only consider modifiable positions
    if fixed_indices is not None:
        modifiable_position_mask = np.ones(seq_length, dtype=bool)
        modifiable_position_mask[fixed_indices] = False
        
        # Only consider charges at modifiable positions
        positive_masks = positive_masks & modifiable_position_mask
        negative_masks = negative_masks & modifiable_position_mask
        neutral_masks = neutral_masks & modifiable_position_mask
    
    # Create target region masks for all sequences
    positive_region_mask = np.zeros((n_sequences, seq_length), dtype=bool)
    negative_region_mask = np.zeros((n_sequences, seq_length), dtype=bool)
    
    # Apply the same target regions to all sequences, but only to modifiable positions
    valid_positive_positions = positive_positions[positive_positions < seq_length]
    valid_negative_positions = negative_positions[negative_positions < seq_length]
    
    if fixed_indices is not None:
        # Filter target positions to only include modifiable ones
        valid_positive_positions = valid_positive_positions[modifiable_mask[valid_positive_positions]]
        valid_negative_positions = valid_negative_positions[modifiable_mask[valid_negative_positions]]
    
    positive_region_mask[:, valid_positive_positions] = True
    negative_region_mask[:, valid_negative_positions] = True
    
    # Find misplaced charges vectorized across all sequences
    misplaced_positive_masks = positive_masks & ~positive_region_mask  # Positive charges not in positive region
    misplaced_negative_masks = negative_masks & ~negative_region_mask  # Negative charges not in negative region
    
    # Vectorized swap for misplaced charges
    # Process sequences that have misplaced charges
    has_misplaced_pos = np.any(misplaced_positive_masks, axis=1)
    has_misplaced_neg = np.any(misplaced_negative_masks, axis=1)
    main_swap_mask = has_misplaced_pos & has_misplaced_neg

    if np.any(main_swap_mask):
        # Get indices of sequences to process
        swap_indices = np.where(main_swap_mask)[0]

        # Vectorized random choice of source positions
        source_pos_indices = np.argmax(misplaced_positive_masks[swap_indices], axis=1)
        source_neg_indices = np.argmax(misplaced_negative_masks[swap_indices], axis=1)

        # Vectorized random choice of target positions
        available_pos_targets = positive_region_mask & ~positive_masks
        available_neg_targets = negative_region_mask & ~negative_masks
        
        target_pos_indices = np.argmax(available_pos_targets[swap_indices], axis=1)
        target_neg_indices = np.argmax(available_neg_targets[swap_indices], axis=1)

        # Perform swaps
        # Swap positive charges
        temp_val = modified_sequences[swap_indices, target_pos_indices]
        modified_sequences[swap_indices, target_pos_indices] = modified_sequences[swap_indices, source_pos_indices]
        modified_sequences[swap_indices, source_pos_indices] = temp_val

        # Swap negative charges
        temp_val = modified_sequences[swap_indices, target_neg_indices]
        modified_sequences[swap_indices, target_neg_indices] = modified_sequences[swap_indices, source_neg_indices]
        modified_sequences[swap_indices, source_neg_indices] = temp_val

    # Fallback for sequences that didn't have misplaced charges
    fallback_mask = ~main_swap_mask
    if np.any(fallback_mask):
        fallback_indices = np.where(fallback_mask)[0]
        
        for seq_idx in fallback_indices:
            # Only consider modifiable positions for neutral positions and charges
            if fixed_indices is not None:
                neutral_positions = np.where(neutral_masks[seq_idx])[0]
                all_positive_pos = np.where(positive_masks[seq_idx])[0]
                all_negative_pos = np.where(negative_masks[seq_idx])[0]
            else:
                neutral_positions = np.where(neutral_masks[seq_idx])[0]
                all_positive_pos = np.where(positive_masks[seq_idx])[0]
                all_negative_pos = np.where(negative_masks[seq_idx])[0]

            if len(neutral_positions) >= 2 and len(all_positive_pos) > 0 and len(all_negative_pos) > 0:
                first_half_more_positive = mean_first_half[seq_idx] > mean_second_half[seq_idx]
                
                if first_half_more_positive:
                    furthest_pos = np.max(all_positive_pos)
                    furthest_neg = np.min(all_negative_pos)
                    pos_target_region = neutral_positions[:max(1, len(neutral_positions)//2)]
                    neg_target_region = neutral_positions[len(neutral_positions)//2:]
                else:
                    furthest_pos = np.min(all_positive_pos)
                    furthest_neg = np.max(all_negative_pos)
                    pos_target_region = neutral_positions[len(neutral_positions)//2:]
                    neg_target_region = neutral_positions[:max(1, len(neutral_positions)//2)]

                if len(pos_target_region) > 0:
                    pos_dest = choose_random_value(pos_target_region)
                    if furthest_pos != pos_dest:
                        modified_sequences[seq_idx, pos_dest], modified_sequences[seq_idx, furthest_pos] = \
                            modified_sequences[seq_idx, furthest_pos], modified_sequences[seq_idx, pos_dest]
                        neg_target_region = neg_target_region[neg_target_region != pos_dest]
                
                if len(neg_target_region) > 0:
                    neg_dest = choose_random_value(neg_target_region)
                    if furthest_neg != neg_dest:
                        modified_sequences[seq_idx, neg_dest], modified_sequences[seq_idx, furthest_neg] = \
                            modified_sequences[seq_idx, furthest_neg], modified_sequences[seq_idx, neg_dest]
    
    # Convert back to list of arrays
    return [modified_sequences[i] for i in range(len(modified_sequences))]

def increase_kappa_aggressive_single_sequence(ternarized_sequence, fixed_indices=None):
    """
    Version of increase_kappa_aggressive for a single sequence. This makes exactly the
    same change to the sequence as increase_kappa_aggressive and uses the random number
    generator in exactly the same way, so both functions return the same sequence.
    For a single sequence this function is about 3 times faster because it works with
    the positions of the charged residues directly instead of making masks for a
    matrix of sequences.

    Parameters
    ----------
    ternarized_sequence : np.ndarray
        A single ternarized sequence as a 1D numpy array.
    fixed_indices : list or np.ndarray, optional
        Indices to keep constant during optimization. If None, all positions can be modified.

    Returns
    -------
    np.ndarray
        The modified sequence with an increased kappa value. The sequence that was
        passed in is not changed.
    """
    # The version of this function that uses compiled code makes the same change to the
    # sequence and uses the random number generator in the same way.
    if fast_kappa.can_be_used_for(ternarized_sequence):
        return _increase_kappa_aggressive_single_sequence_with_numba(ternarized_sequence, fixed_indices)

    seq_length = len(ternarized_sequence)

    # Create the modified sequence as a copy
    modified_sequence = ternarized_sequence.copy()

    # Positions of the charged residues
    positive_positions = np.flatnonzero(ternarized_sequence == 1)
    negative_positions = np.flatnonzero(ternarized_sequence == -1)

    # Handle fixed indices
    if fixed_indices is not None:
        fixed_indices = np.array(fixed_indices)
        # Create a mask for positions that can be modified
        modifiable_mask = np.ones(seq_length, dtype=bool)
        modifiable_mask[fixed_indices] = False
        # Only consider charges at modifiable positions
        positive_positions = positive_positions[modifiable_mask[positive_positions]]
        negative_positions = negative_positions[modifiable_mask[negative_positions]]

    # The sequence needs to have at least one of each charge
    if len(positive_positions) == 0 or len(negative_positions) == 0:
        return modified_sequence

    # Calculate center of mass for positive charges
    pos_center = np.sum(positive_positions) / (len(positive_positions) + 1e-9)

    # Determine target direction
    pos_target_is_right = pos_center > (seq_length - 1) / 2

    # Find source charges. The positive charge that is furthest from the side that the
    # positive charges are moved to is the one that is moved. The negative charge that
    # is moved is the one furthest from the other side.
    if pos_target_is_right:
        pos_source = positive_positions[0]
        neg_source = negative_positions[-1]
    else:
        pos_source = positive_positions[-1]
        neg_source = negative_positions[0]

    half_len = seq_length // 2

    # Positive swap. The available positions are in the half of the sequence that the positive
    # charges are moved to, are further in that direction than the source charge, and
    # do not already have a positive charge.
    if pos_target_is_right:
        first_target = max(half_len, pos_source + 1)
        available = np.flatnonzero(ternarized_sequence[first_target:] != 1) + first_target
    else:
        available = np.flatnonzero(ternarized_sequence[:min(half_len, pos_source)] != 1)
    # Filter available positions to only include modifiable positions
    if fixed_indices is not None:
        available = available[modifiable_mask[available]]
    if len(available) > 0:
        target_pos = choose_random_value(available)
        modified_sequence[target_pos], modified_sequence[pos_source] = \
            modified_sequence[pos_source], modified_sequence[target_pos]

    # Negative swap (operates on the result of the positive swap). The negative charges
    # are moved to the opposite side of the sequence from the positive charges.
    if not pos_target_is_right: # Negative target is right
        first_target = max(half_len, neg_source + 1)
        available = np.flatnonzero(modified_sequence[first_target:] != -1) + first_target
    else: # Negative target is left
        available = np.flatnonzero(modified_sequence[:min(half_len, neg_source)] != -1)
    # Filter available positions to only include modifiable positions
    if fixed_indices is not None:
        available = available[modifiable_mask[available]]
    if len(available) > 0:
        target_pos = choose_random_value(available)
        modified_sequence[target_pos], modified_sequence[neg_source] = \
            modified_sequence[neg_source], modified_sequence[target_pos]

    return modified_sequence


def _increase_kappa_aggressive_single_sequence_with_numba(ternarized_sequence, fixed_indices):
    '''
    Version of increase_kappa_aggressive_single_sequence that finds the charges to move and
    the positions that they can be moved to with compiled code (fast_kappa). It makes exactly
    the same change to the sequence as the numpy code in increase_kappa_aggressive_single_sequence
    and uses the random number generator in exactly the same way.

    Parameters
    ----------
    ternarized_sequence : np.ndarray
        A single ternarized sequence as a 1D numpy array.
    fixed_indices : list or np.ndarray, optional
        Indices to keep constant during optimization. If None, all positions can be modified.

    Returns
    -------
    np.ndarray
        The modified sequence with an increased kappa value. The sequence that was
        passed in is not changed.
    '''
    seq_length = len(ternarized_sequence)

    # Create the modified sequence as a copy
    modified_sequence = ternarized_sequence.copy()
    is_fixed, any_fixed = get_fixed_positions(fixed_indices, seq_length)

    # The sequence needs to have at least one of each charge
    has_both_charges, pos_source, neg_source, pos_target_is_right = fast_kappa.charges_to_move(
        ternarized_sequence, is_fixed, any_fixed)
    if not has_both_charges:
        return modified_sequence

    half_len = seq_length // 2
    # array that the compiled function writes the positions to that a charge can be moved to
    available_positions = np.empty(seq_length, dtype=np.int64)

    # Positive swap. The available positions are in the half of the sequence that the positive
    # charges are moved to, are further in that direction than the source charge, and
    # do not already have a positive charge.
    if pos_target_is_right:
        num_available = fast_kappa.positions_without_value(
            ternarized_sequence, max(half_len, pos_source + 1), seq_length, 1, is_fixed, any_fixed, available_positions)
    else:
        num_available = fast_kappa.positions_without_value(
            ternarized_sequence, 0, min(half_len, pos_source), 1, is_fixed, any_fixed, available_positions)
    if num_available > 0:
        target_pos = choose_random_value(available_positions[:num_available])
        modified_sequence[target_pos], modified_sequence[pos_source] = \
            modified_sequence[pos_source], modified_sequence[target_pos]

    # Negative swap (operates on the result of the positive swap). The negative charges
    # are moved to the opposite side of the sequence from the positive charges.
    if not pos_target_is_right: # Negative target is right
        num_available = fast_kappa.positions_without_value(
            modified_sequence, max(half_len, neg_source + 1), seq_length, -1, is_fixed, any_fixed, available_positions)
    else: # Negative target is left
        num_available = fast_kappa.positions_without_value(
            modified_sequence, 0, min(half_len, neg_source), -1, is_fixed, any_fixed, available_positions)
    if num_available > 0:
        target_pos = choose_random_value(available_positions[:num_available])
        modified_sequence[target_pos], modified_sequence[neg_source] = \
            modified_sequence[neg_source], modified_sequence[target_pos]

    return modified_sequence


def increase_kappa_aggressive(ternarized_sequences, window_size=5, fixed_indices=None):
    """
    Alternative aggressive increase_kappa function that systematically moves charges
    toward sequence ends to maximize asymmetry. This function is designed to avoid
    getting stuck in local optima that plague the standard increase_kappa function.
    This is a fully vectorized implementation for maximum speed. If only one sequence
    is passed in, increase_kappa_aggressive_single_sequence is used instead, which
    returns the same sequence but is faster for a single sequence.

    Parameters
    ----------
    ternarized_sequences : list of np.ndarray
        List of ternarized sequences, where each sequence is a 2D numpy array.
    window_size : int, optional
        The size of the sliding window to use for calculating NCPR. Default is 5.
        (Note: window_size is not used in this aggressive implementation but is kept for API consistency).
    fixed_indices : list or np.ndarray, optional
        Indices to keep constant during optimization. If None, all positions can be modified.

    Returns
    -------
    list of np.ndarray
        List of modified sequences with increased kappa values.
    """
    # Convert to numpy array for easier manipulation
    seqs_array = np.array(ternarized_sequences)
    n_sequences, seq_length = seqs_array.shape

    # If there is only one sequence, use the version of this function for a single
    # sequence. It returns the same sequence but is faster because it does not need
    # to make masks for a matrix of sequences. optimize_kappa calls this function with
    # one sequence at a time, so this is how this function is used most of the time.
    if n_sequences == 1:
        return [increase_kappa_aggressive_single_sequence(seqs_array[0], fixed_indices=fixed_indices)]

    # Handle fixed indices
    if fixed_indices is not None:
        fixed_indices = np.array(fixed_indices)
        # Create a mask for positions that can be modified
        modifiable_mask = np.ones(seq_length, dtype=bool)
        modifiable_mask[fixed_indices] = False

    # Create modified sequences as a copy
    modified_sequences = seqs_array.copy()

    # Masks for charge positions - only consider modifiable positions
    positive_masks = (seqs_array == 1)
    negative_masks = (seqs_array == -1)
    
    if fixed_indices is not None:
        # Filter masks to only include modifiable positions
        modifiable_position_mask = np.ones(seq_length, dtype=bool)
        modifiable_position_mask[fixed_indices] = False
        positive_masks = positive_masks & modifiable_position_mask
        negative_masks = negative_masks & modifiable_position_mask

    # Find sequences that have at least one of each charge
    valid_indices = np.where(np.any(positive_masks, axis=1) & np.any(negative_masks, axis=1))[0]

    if len(valid_indices) == 0:
        return [modified_sequences[i] for i in range(len(modified_sequences))]

    # Process only the valid sequences
    valid_pos_masks = positive_masks[valid_indices]
    valid_neg_masks = negative_masks[valid_indices]

    # Calculate centers of mass for positive charges
    positions = np.arange(seq_length)
    pos_centers = np.sum(valid_pos_masks * positions, axis=1) / (np.sum(valid_pos_masks, axis=1) + 1e-9)

    # Determine target direction
    pos_target_is_right = pos_centers > (seq_length - 1) / 2

    # Find source charges
    leftmost_pos = np.argmax(valid_pos_masks, axis=1)
    rightmost_pos = seq_length - 1 - np.argmax(np.fliplr(valid_pos_masks), axis=1)
    leftmost_neg = np.argmax(valid_neg_masks, axis=1)
    rightmost_neg = seq_length - 1 - np.argmax(np.fliplr(valid_neg_masks), axis=1)

    pos_source = np.where(pos_target_is_right, leftmost_pos, rightmost_pos)
    neg_source = np.where(pos_target_is_right, rightmost_neg, leftmost_neg)

    # --- Fully Vectorized Swaps ---
    half_len = seq_length // 2
    
    # Target ranges for the right half and the left half of the sequence. These are
    # the same for every sequence, so they only need to be made (and filtered) once.
    right_target_range = np.arange(half_len, seq_length)
    left_target_range = np.arange(half_len)
    # Filter target ranges to only include modifiable positions
    if fixed_indices is not None:
        right_target_range = right_target_range[modifiable_mask[right_target_range]]
        left_target_range = left_target_range[modifiable_mask[left_target_range]]
    
    # Create a temporary array to hold the results of the first (positive) swap
    temp_sequences = modified_sequences.copy()

    # Positive Swaps
    for i, seq_idx in enumerate(valid_indices):
        source_pos = pos_source[i]
        if pos_target_is_right[i]:
            target_range = right_target_range
            available = target_range[(seqs_array[seq_idx, target_range] != 1) & (target_range > source_pos)]
            if len(available) > 0:
                target_pos = choose_random_value(available)
                temp_sequences[seq_idx, target_pos], temp_sequences[seq_idx, source_pos] = \
                    temp_sequences[seq_idx, source_pos], temp_sequences[seq_idx, target_pos]
        else:
            target_range = left_target_range
            available = target_range[(seqs_array[seq_idx, target_range] != 1) & (target_range < source_pos)]
            if len(available) > 0:
                target_pos = choose_random_value(available)
                temp_sequences[seq_idx, target_pos], temp_sequences[seq_idx, source_pos] = \
                    temp_sequences[seq_idx, source_pos], temp_sequences[seq_idx, target_pos]

    # Negative Swaps (operates on the result of the positive swaps)
    for i, seq_idx in enumerate(valid_indices):
        source_pos = neg_source[i]
        if not pos_target_is_right[i]: # Negative target is right
            target_range = right_target_range
            available = target_range[(temp_sequences[seq_idx, target_range] != -1) & (target_range > source_pos)]
            if len(available) > 0:
                target_pos = choose_random_value(available)
                temp_sequences[seq_idx, target_pos], temp_sequences[seq_idx, source_pos] = \
                    temp_sequences[seq_idx, source_pos], temp_sequences[seq_idx, target_pos]
        else: # Negative target is left
            target_range = left_target_range
            available = target_range[(temp_sequences[seq_idx, target_range] != -1) & (target_range < source_pos)]
            if len(available) > 0:
                target_pos = choose_random_value(available)
                temp_sequences[seq_idx, target_pos], temp_sequences[seq_idx, source_pos] = \
                    temp_sequences[seq_idx, source_pos], temp_sequences[seq_idx, target_pos]
    
    # Assign the final modified sequences
    modified_sequences = temp_sequences

    # Convert back to list of arrays
    return [modified_sequences[i] for i in range(len(modified_sequences))]
