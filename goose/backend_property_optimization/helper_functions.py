'''
takes in a sequence and makes a specific number of shuffles and returns
the shuffled sequences in a matrix format
'''

import numpy as np
from goose.goose_exceptions import GooseInputError
from goose.data import aa_list_probabilities as aa_probs

def shuffle_sequence_return_matrix(seq_array, num_shuffles=1000, fixed_indices=None):
    """
    Shuffle a sequence multiple times and return the results in a matrix format.
    
    Args:
        seq_array (str): The input sequence to shuffle, represented as a np array of ints
        with shape (1, n) where n is the length of the sequence.
        
        num_shuffles (int): The number of times to shuffle the sequence.
        
        fixed_indices (list or np.ndarray, optional): Indices to keep constant during shuffling.
                                                     If None, all positions can be shuffled.
        
    Returns:
        np.ndarray: A matrix where each row is a shuffled version of the input sequence.
    """
    seq_length = seq_array.shape[1]
    shuffled_matrix = np.zeros((num_shuffles, seq_length), dtype=seq_array.dtype)
    
    # Convert fixed_indices to a numpy array for easier handling
    if fixed_indices is not None:
        fixed_indices = np.array(fixed_indices)
        # Create a mask for positions that can be shuffled
        shuffleable_mask = np.ones(seq_length, dtype=bool)
        shuffleable_mask[fixed_indices] = False
        shuffleable_indices = np.where(shuffleable_mask)[0]
    else:
        shuffleable_indices = np.arange(seq_length)
    
    for i in range(num_shuffles):
        # only shuffle if i > 0 to avoid shuffling the original sequence
        if i == 0:
            shuffled_seq = seq_array[0].copy()
        else:
            shuffled_seq = seq_array[0].copy()
            # Only shuffle the non-fixed positions
            if len(shuffleable_indices) > 1:
                # Get the values at shuffleable positions
                shuffleable_values = shuffled_seq[shuffleable_indices]
                # Shuffle these values
                np.random.shuffle(shuffleable_values)
                # Put the shuffled values back
                shuffled_seq[shuffleable_indices] = shuffleable_values
        shuffled_matrix[i] = shuffled_seq
    
    return shuffled_matrix


def generate_random_sequence(length, probabilities=None, *, exclude_aas=None):
    """
    Generate a random sequence of a given length based on specified amino acid probabilities.
    
    Args:
        length (int): The length of the sequence to generate.
        probabilities (dict, optional): A dictionary mapping amino acids to their probabilities.
                                    If None, uses default probabilities.
        exclude_aas (list, optional): Amino acids to omit from sampling.
                                    
    Returns:
        str: A random sequence of amino acids.
    """
    if probabilities is None:
        probabilities = aa_probs.IDRProbs
    if exclude_aas:
        excluded = set(exclude_aas)
        probabilities = {aa: value for aa, value in probabilities.items() if aa not in excluded}
    amino_acids = list(probabilities.keys())
    probabilities = np.array(list(probabilities.values()), dtype=float)
    
    # Normalize probabilities to ensure they sum to 1
    total = probabilities.sum()
    if total <= 0:
        raise GooseInputError('No amino acids with positive sampling weight remain.')
    probabilities /= total
    
    # Generate random sequence
    sequence = np.random.choice(amino_acids, size=length, p=probabilities)
    
    return ''.join(sequence)
