'''
Code for optimizing the disorder of a sequence. 

Includes general disorder optimization and a version that only swaps residues within the same class.
This is useful for generating sequences with high disorder while maintaining specific residue classes.
'''
from bisect import bisect_right
from itertools import islice
import random
import numpy as np
import metapredict as meta
from goose.backend import parameters
from goose.data.defined_aa_classes import aa_classes_by_aa

# How far from a position that is below the disorder cutoff a residue can be for optimize_disorder
# to move it (the number of positions, on both sides). The disorder of a position depends on the
# residues around it, so the residues around a position with low disorder are moved, and not only
# the residue at that position. In tests with sequences that GOOSE could not make disordered
# (1,479 runs of optimize_disorder), 4 and 8 gave a disordered sequence equally often (278 and 277
# runs) and 1 and 2 less often (235 and 254). Moving only the residues at positions below the
# cutoff gave 191, and moving residues at any position 256.
RESIDUES_AROUND_LOW_DISORDER = 4

def optimize_disorder(input_sequence, disorder_cutoff=0.5,
                      max_iterations=100, preserve_charge_placement=True,
                      metapredict_version=3,
                      allowed_fraction_below_cutoff=0.01,
                      device=parameters.METAPREDICT_DEFAULT_DEVICE):
    '''
    Function to optimize the disorder of a sequence. 
    Identifies regions that are below the disorder cutoff and moves residues around
    to try to increase the disorder of the sequence. 

    In every iteration, residues in the regions with low disorder are swapped with residues
    at the most disordered positions. If that raises the lowest disorder score of the
    sequence, the new sequence is kept, and the iterations after it change that sequence
    and use its disorder scores. A region with low disorder is a position that is below the
    disorder cutoff and the RESIDUES_AROUND_LOW_DISORDER positions on each side of it.
    Disorder is predicted once for the input sequence and once in every iteration.

    Parameters
    ----------
    input_sequence : str
        The input protein sequence.
    disorder_cutoff : float
        The disorder cutoff value. Default is 0.5.
    max_iterations : int
        Maximum number of optimization iterations. Default is 100.
    preserve_charge_placement : bool
        If True, charged residues (D, E, K, R) will not be modified. Default is True.
    metapredict_version : int
        The version of metapredict to use for disorder prediction. Default is 3.
    allowed_fraction_below_cutoff : float
        Fraction of residues that can be below the disorder cutoff to allow optimization. Default is 0.01.
    device : str
        The device that metapredict predicts disorder on ('cpu', 'mps', 'cuda', or 'cuda:N'). Default is 'cpu'.
    
    Returns
    -------
    str
        Optimized sequence with improved disorder score.
    '''
    allowed_res_below_cutoff = int(len(input_sequence) * allowed_fraction_below_cutoff)

    # make sequence a copy of input_sequence
    sequence = input_sequence
    
    # get initial disorder score
    disorder_scores = meta.predict_disorder(sequence, version=metapredict_version, device=device)
    best_disorder_score = np.min(disorder_scores)

    # convert sequence to numpy array for vectorized operations
    sequence_array = np.array(list(sequence))
    
    # determine which positions can be modified using vectorized operations
    if preserve_charge_placement:
        # create boolean mask for non-charged residues
        charged_mask = np.isin(sequence_array, ['D', 'E', 'K', 'R'])
        potential_targets = np.where(~charged_mask)[0]
    else:
        # all positions are potential targets
        potential_targets = np.arange(len(sequence))

    # if no potential targets, return the original sequence
    if len(potential_targets) == 0:
        return sequence

    # iterate through optimization attempts
    for _ in range(max_iterations):
        # disorder_scores is the disorder of the sequence that this iteration changes: the input
        # sequence, or the best sequence that an earlier iteration found (see the end of the loop).

        # use vectorized operations to find top disordered indices
        # filter potential targets and get their disorder scores
        target_mask = np.isin(np.arange(len(disorder_scores)), potential_targets)
        valid_indices = np.where(target_mask)[0]
        valid_scores = disorder_scores[valid_indices]
        
        # get top 10 most disordered indices using vectorized operations
        if len(valid_indices) >= 10:
            top_k = 10
        else:
            top_k = len(valid_indices)
        
        # use argpartition for efficient top-k selection (faster than full sort)
        top_indices_local = np.argpartition(valid_scores, -top_k)[-top_k:]
        top_disordered_indices = valid_indices[top_indices_local]
        
        # shuffle using numpy for consistency
        np.random.shuffle(top_disordered_indices)

        # find low disorder indices using vectorized operations
        low_disorder_mask = disorder_scores < disorder_cutoff
        low_disorder_all = np.where(low_disorder_mask)[0]
        
        # filter to only include modifiable positions using vectorized operations
        low_disorder_indices = np.intersect1d(low_disorder_all, potential_targets)

        # if all residues are above cutoff, return the sequence
        if len(low_disorder_indices) == 0:
            return sequence

        # The residues that can be moved are the ones at the positions below the cutoff and the ones
        # up to RESIDUES_AROUND_LOW_DISORDER positions away from them (see the comment at the constant).
        near_low_disorder_mask = np.zeros(len(sequence), dtype=bool)
        for low_disorder_index in low_disorder_indices:
            start = max(0, low_disorder_index - RESIDUES_AROUND_LOW_DISORDER)
            near_low_disorder_mask[start:low_disorder_index + RESIDUES_AROUND_LOW_DISORDER + 1] = True
        near_low_disorder_indices = np.intersect1d(np.where(near_low_disorder_mask)[0], potential_targets)
            
        # randomly select how many changes to make in this iteration
        per_round_iteration = random.randint(1, min(len(near_low_disorder_indices), len(top_disordered_indices)))
        
        # if per_round_iteration is 0, skip this iteration
        if per_round_iteration == 0:
            continue

        # use numpy random choice for efficient sampling without replacement
        indices_to_change = np.random.choice(near_low_disorder_indices, size=per_round_iteration, replace=False)
        target_swaps = np.random.choice(top_disordered_indices, size=per_round_iteration, replace=False)

        # create sequence as list for efficient modification
        sequence_list = list(sequence)
        
        # perform swaps using vectorized indexing
        for i, (index_to_change, swap_index) in enumerate(zip(indices_to_change, target_swaps)):
            sequence_list[index_to_change], sequence_list[swap_index] = sequence_list[swap_index], sequence_list[index_to_change]
        
        # check the disorder of the new sequence
        new_sequence = ''.join(sequence_list)
        cur_disorder = meta.predict_disorder(new_sequence, version=metapredict_version, device=device)
        new_disorder_min = np.min(cur_disorder)
        
        # if minimum disorder is above cutoff, return immediately
        if new_disorder_min >= disorder_cutoff:
            return new_sequence
        
        # use vectorized operation to count residues below cutoff
        residues_below_cutoff = np.sum(cur_disorder < disorder_cutoff)
        
        # update sequence if improvement is found
        if new_disorder_min > best_disorder_score:
            sequence = new_sequence
            best_disorder_score = new_disorder_min
            # The next iterations change this sequence, so they use its disorder to find the most
            # disordered positions and the positions that are below the cutoff, and not the disorder
            # of the input sequence. Its disorder was just predicted, so it is not predicted again.
            disorder_scores = cur_disorder
            # if the number of residues below cutoff is within allowed fraction, return
            if residues_below_cutoff <= allowed_res_below_cutoff:
                return new_sequence

    return sequence



def _sample_within_class_swaps(sequence, limit, rng):
    """Yield a sample of distinct, single-swap variants of a sequence."""
    positions_by_residue = {}
    for position, residue in enumerate(sequence):
        positions_by_residue.setdefault(residue.upper(), []).append(position)

    # Each pair of distinct residue types defines a block of possible swaps.
    # Sample by index so long sequences do not require storing every pair.
    swap_groups = []
    offsets = [0]
    for residue, left_positions in positions_by_residue.items():
        for partner in aa_classes_by_aa[residue]:
            if residue < partner and partner in positions_by_residue:
                right_positions = positions_by_residue[partner]
                swap_groups.append((left_positions, right_positions))
                offsets.append(offsets[-1] + len(left_positions) * len(right_positions))

    residues = list(sequence)
    swap_count = offsets[-1]
    for swap_index in rng.sample(range(swap_count), min(swap_count, limit)):
        group = bisect_right(offsets, swap_index) - 1
        left_positions, right_positions = swap_groups[group]
        left, right = divmod(swap_index - offsets[group], len(right_positions))
        i, j = left_positions[left], right_positions[right]
        residues[i], residues[j] = residues[j], residues[i]
        yield ''.join(residues)
        residues[i], residues[j] = residues[j], residues[i]


def optimize_disorder_within_class(
    input_sequence,
    disorder_cutoff=0.5,
    max_iterations=100,
    metapredict_version=3,
    num_iter_without_improvement_stop=20,
    device=parameters.METAPREDICT_DEFAULT_DEVICE,
):
    """Improve predicted disorder by swapping residues of the same class.

    The search preserves sequence composition and the class at each position.
    It minimizes the sum of per-residue shortfalls below the cutoff while
    keeping the minimum score at least as high as that of the input. The
    minimum score breaks ties between profiles with the same total shortfall.

    Parameters
    ----------
    input_sequence : str
        The input protein sequence.
    disorder_cutoff : float
        Target disorder score for every residue. Default is 0.5.
    max_iterations : int
        Maximum number of candidate batches to score. Default is 100.
    metapredict_version : int or str
        Metapredict network version. Default is 3.
    num_iter_without_improvement_stop : int
        Stop after this many consecutive batches without improvement.
        Default is 20.
    device : str
        The device that metapredict predicts disorder on ('cpu', 'mps',
        'cuda', or 'cuda:N'). Default is 'cpu'.

    Returns
    -------
    str
        The best sequence found, or the input if it already meets the cutoff
        or the search finds no improvement.
    """
    def score(profile):
        return np.minimum(profile, disorder_cutoff).sum(dtype=np.float64), float(np.min(profile))

    sequence = input_sequence
    initial_disorder = meta.predict_disorder(sequence, version=metapredict_version, device=device)
    best_score = score(initial_disorder)
    initial_minimum = best_score[1]
    if initial_minimum >= disorder_cutoff or max_iterations <= 0:
        return sequence

    batch_size = 16
    candidate_limit = batch_size * max(1, min(max_iterations, num_iter_without_improvement_stop))
    # Retain reproducibility for callers who seed NumPy's global RNG.
    rng = random.Random(int(np.random.randint(2**32, dtype=np.uint32)))
    swaps = _sample_within_class_swaps(sequence, candidate_limit, rng)
    no_improvement = 0

    for _ in range(max_iterations):
        candidates = list(islice(swaps, batch_size))
        if not candidates:
            break

        previous_score = best_score
        for candidate, profile in meta.predict_disorder(candidates, version=metapredict_version, device=device):
            candidate_score = score(profile)
            if candidate_score[1] >= initial_minimum and candidate_score > best_score:
                sequence, best_score = candidate, candidate_score

        if best_score[1] >= disorder_cutoff:
            break
        if best_score > previous_score:
            no_improvement = 0
            swaps = _sample_within_class_swaps(sequence, candidate_limit, rng)
        else:
            no_improvement += 1
        if no_improvement >= num_iter_without_improvement_stop:
            break

    return sequence

