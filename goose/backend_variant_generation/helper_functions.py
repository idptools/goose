from sparrow.protein import Protein
import numpy as np
from goose.data.defined_aa_classes import aa_classes_by_aa, min_class_hydro, max_class_hydro
import metapredict as meta
from goose.backend import parameters
from goose import goose_exceptions
from goose.backend_property_calculation.calculate_properties_batch import AA_TO_INT, HYDROPATHY_SCALE


def _make_class_options():
    """
    Make arrays that hold the same information as aa_classes_by_aa (the residues
    that each residue can be changed to within its class) so that residues can
    be changed for many sequences at once.

    Returns
    -------
    tuple
        (options, number_of_options) where options has one row per amino acid
        (in the order of AA_TO_INT) with the amino acids it can be changed to as
        integers, and number_of_options is the number of options for each amino acid.
        Rows with fewer options than columns have their last option repeated.
    """
    max_options = max(len(options) for options in aa_classes_by_aa.values())
    class_options = np.zeros((len(AA_TO_INT), max_options), dtype=np.int8)
    num_class_options = np.zeros(len(AA_TO_INT), dtype=int)
    for aa, options in aa_classes_by_aa.items():
        option_indices = [AA_TO_INT[option] for option in options]
        num_class_options[AA_TO_INT[aa]] = len(option_indices)
        # repeat the last option so every row has the same number of values.
        option_indices = option_indices + [option_indices[-1]] * (max_options - len(option_indices))
        class_options[AA_TO_INT[aa]] = option_indices
    return class_options, num_class_options


# The residues each residue can be changed to within its class (as integers).
# These are made once here so they are not remade every time sequences are generated.
CLASS_OPTIONS, NUM_CLASS_OPTIONS = _make_class_options()
# the hydropathy of each option
CLASS_OPTION_HYDROPATHY = HYDROPATHY_SCALE[CLASS_OPTIONS]
# True for the options that are real options (not the repeats of the last option)
CLASS_OPTION_IS_REAL = np.arange(CLASS_OPTIONS.shape[1]) < NUM_CLASS_OPTIONS[:, np.newaxis]
# lowest and highest hydropathy each residue can have after it is changed
MIN_CLASS_OPTION_HYDROPATHY = np.min(np.where(CLASS_OPTION_IS_REAL, CLASS_OPTION_HYDROPATHY, np.inf), axis=1)
MAX_CLASS_OPTION_HYDROPATHY = np.max(np.where(CLASS_OPTION_IS_REAL, CLASS_OPTION_HYDROPATHY, -np.inf), axis=1)


def count_charge_signs(sequence):
    """Return positive (K/R) and negative (D/E) residue counts."""
    return sequence.count('K') + sequence.count('R'), sequence.count('D') + sequence.count('E')


def has_kappa_defined(sequence):
    """Return whether the kappa calculation has a sufficient length and both signs."""
    return len(sequence) >= 6 and min(count_charge_signs(sequence)) > 0


def charge_compositions_support_kappa(length, original_counts, variant_counts,
                                      min_fcr, min_charge_balance):
    """Check whether both charge compositions qualify for kappa preservation."""
    if length < 6:
        return False

    for positive, negative in (original_counts, variant_counts):
        minority = min(positive, negative)
        if minority <= 0 or (positive + negative) / length < min_fcr:
            return False
        # FCR - abs(NCPR) is twice the fraction of the less abundant charge sign.
        if 2 * minority / length < min_charge_balance:
            return False

    return True


def fraction_net_charge(length, fraction, net_charge):

    """

    Function for figuring out NCPR / FCR values for a sequence based 
    on the sequence length, the wanted fraction, and the wanted
    net_charge. The reason this is a bit convoluted is that the
    function was written to get the fraction and net_charge as
    close as possible, and if the FCR / NCPR / length 
    combination is not possible, to prioritize
    getting the NCPR correct over the FCR. 


    Parameters
    -------------

    length : Int
        How long the sequence is.

    fraction : Float
        The objective FCR as a decimal value.

    net_charge : Float
        The objective NCPR as a decimal value.


    Returns
    ---------

    Dict
        Returns a dictionary holding the NCPR and FCR
        values based on the length, fraction, and net_charge.

    """

    # figure out how many charged residues will be needed
    added_NCPR_residues = round(length * abs(net_charge))
    
    #figure out the remaining FCR fraction
    remaining_FCR_fraction = fraction - abs(net_charge)

    # based on the remamining_FCR_fraction, figure out how many residues to add
    added_FCR_residues = round((length * remaining_FCR_fraction)/2)
    remaining_residues_over_two = round(length - added_NCPR_residues/2)

    # figure ot the number of possible residues to add to the sequence
    remaining_residues = (length - added_NCPR_residues)

    # if the number of added_FCR_residues are less than or equal to 
    # remaining residues over 2, added_residues = added_FCR_residues        
    if added_FCR_residues <= remaining_residues_over_two:
        added_residues = added_FCR_residues 

    # otherwise, added_residues are qualt to remaining_residues_over_two       
    else:
        added_residues = remaining_residues_over_two

    # if the number of residues to add is greater than the remaining number of residues...
    if (added_residues * 2) > remaining_residues:
        added_residues = added_residues - 1

    # otherwise, don't do anything to added_residues       
    else:
        added_residues = added_residues 
    # return the final dict
    return {'NCPR_residues': added_NCPR_residues, 'FCR_residues': added_residues}   


def needed_charged_residues(length, fraction, net_charge):
    '''
    function to figure out how many positive and 
    how many negative charged residues are need
    to satisfy the ncpr and fcr of a 
    given sequence.
    '''
    total_charged = fraction_net_charge(length, fraction, net_charge)

    if net_charge > 0:
        num_positive = total_charged['NCPR_residues'] + round(total_charged['FCR_residues'])
        num_negative = round(total_charged['FCR_residues'])
    elif net_charge < 0:
        num_negative = total_charged['NCPR_residues'] + round(total_charged['FCR_residues'])
        num_positive = round(total_charged['FCR_residues'])
    else:
        num_positive = round(total_charged['FCR_residues'])
        num_negative = round(total_charged['FCR_residues'])

    return {'positive':num_positive, 'negative':num_negative}

def hydropathy_range(length, fraction, net_charge):
    """
    Determine the mathematically possible hydropathy values based on
    the charge requirements. 
    
    parameters
    ----------
    length : int
        The length of the sequence.
    fraction : float
        The fraction of charged residues in the sequence.
    net_charge : float
        The net charge of the sequence.
    """
    charged_residues = needed_charged_residues(length, fraction, net_charge)
    negative_residues = charged_residues['negative']
    positive_residues = charged_residues['positive']

    # calculate negative residue contribution (D and E are both 1.0 so length = possible value.)
    min_negative_contribution = negative_residues
    max_negative_contribution = negative_residues
    # get min positive contribution (R = 0, so 0 is the min.)
    min_positive_contribution = 0
    # get max positive contribution (K is 0.6 so 0.6 is the max)
    max_positive_contribution = 0.6 * positive_residues

    # figure out non-charged residue number
    non_charged_residues = length - (positive_residues + negative_residues)

    # now get min non-charged contribution (Q and N = 1.0.)
    min_non_charged_contribution = non_charged_residues

    # I = 9.0
    max_non_charged_contribution = non_charged_residues * 9.0

    # calculate the min and max hydropathy values
    min_hydropathy = (min_negative_contribution + min_positive_contribution + min_non_charged_contribution) / length
    max_hydropathy = (max_negative_contribution + max_positive_contribution + max_non_charged_contribution) / length
    return min_hydropathy, max_hydropathy

def change_all_residues_within_class(input_sequence):
    '''
    function to take in an input sequence and change all residues in
    that sequence to a different residue within the same class. 
    '''
    seq_list = [np.random.choice(aa_classes_by_aa[aa]) for aa in input_sequence]
    return ''.join(seq_list)


def class_option_probabilities(hydropathy_weight=0.0):
    """
    Get the probability of choosing each of the residues that a residue can be
    changed to within its class.

    Parameters
    ----------
    hydropathy_weight : float
        How much the choice depends on the hydropathy of the options.
        If 0, every option is equally likely. Positive values make options with
        a higher hydropathy more likely and negative values make options with a
        lower hydropathy more likely.
        Default is 0.0

    Returns
    -------
    np.ndarray
        Array with one row per amino acid (in the order of AA_TO_INT) that has
        the probability of each of its options (see CLASS_OPTIONS).
    """
    weights = np.where(CLASS_OPTION_IS_REAL, hydropathy_weight * CLASS_OPTION_HYDROPATHY, -np.inf)
    # subtract the largest value in each row before taking the exponential so the values can't overflow.
    weights = np.exp(weights - np.max(weights, axis=1, keepdims=True))
    return weights / np.sum(weights, axis=1, keepdims=True)


def get_class_change_hydropathy_weight(seq_array, target_hydropathy,
                                       hydropathy_tolerance=parameters.MAXIMUM_HYDRO_ERROR):
    """
    Find the hydropathy weight (see class_option_probabilities) to use so that
    sequences made by change_all_residues_within_class_vectorized have the target
    hydropathy on average.

    When every residue is changed to a random residue within its class, the
    hydropathy of the new sequence is usually different from the hydropathy of
    the starting sequence. For example, A can only be changed to I, L, M, or V,
    which all have a higher hydropathy than A. Making options with a lower (or
    higher) hydropathy more likely corrects for this.

    Parameters
    ----------
    seq_array : np.ndarray
        The starting sequence as a 1D array of integers (see sequences_to_matrices).
    target_hydropathy : float
        The mean hydropathy the new sequences should have.
    hydropathy_tolerance : float
        Acceptable difference between achieved and target hydropathy.

    Returns
    -------
    float or None
        The hydropathy weight. This is 0.0 if choosing every option with equal
        probability is already close to the target. None is returned if the target
        hydropathy can not be reached when every residue is changed.
    """
    # number of each amino acid in the sequence
    aa_counts = np.bincount(seq_array, minlength=len(AA_TO_INT))
    seq_length = len(seq_array)

    def average_hydropathy(hydropathy_weight):
        # average hydropathy of the sequences that are made using this weight
        probabilities = class_option_probabilities(hydropathy_weight)
        option_hydropathy = np.sum(probabilities * CLASS_OPTION_HYDROPATHY, axis=1)
        return np.sum(aa_counts * option_hydropathy) / seq_length

    # see if we are close enough without favoring any of the options.
    if abs(average_hydropathy(0.0) - target_hydropathy) <= hydropathy_tolerance / 2:
        return 0.0

    # make sure the target hydropathy is possible when every residue is changed.
    min_hydropathy = np.sum(aa_counts * MIN_CLASS_OPTION_HYDROPATHY) / seq_length
    max_hydropathy = np.sum(aa_counts * MAX_CLASS_OPTION_HYDROPATHY) / seq_length
    if target_hydropathy < min_hydropathy - hydropathy_tolerance or target_hydropathy > max_hydropathy + hydropathy_tolerance:
        return None

    # The average hydropathy always increases as the weight increases. This means
    # we can find the weight by repeatedly halving the range that it has to be in.
    low_weight, high_weight = -50.0, 50.0
    for _ in range(40):
        hydropathy_weight = (low_weight + high_weight) / 2
        if average_hydropathy(hydropathy_weight) < target_hydropathy:
            low_weight = hydropathy_weight
        else:
            high_weight = hydropathy_weight
    return (low_weight + high_weight) / 2


def change_all_residues_within_class_vectorized(seq_array, num_sequences, hydropathy_weight=0.0):
    """
    Make many sequences at once where every residue is changed to a different
    residue within the same class. This does the same thing as
    change_all_residues_within_class, but for many sequences at once.

    Parameters
    ----------
    seq_array : np.ndarray
        The starting sequence as a 1D array of integers (see sequences_to_matrices).
    num_sequences : int
        The number of sequences to make.
    hydropathy_weight : float
        How much the choice of the new residues depends on their hydropathy
        (see class_option_probabilities and get_class_change_hydropathy_weight).
        Default is 0.0, which means every option is equally likely.

    Returns
    -------
    np.ndarray
        2D array of shape (num_sequences, sequence_length) with the new sequences as integers.
    """
    # cumulative probability of the options for the residue at each position in the sequence
    cumulative_probabilities = np.cumsum(class_option_probabilities(hydropathy_weight), axis=1)[seq_array]
    # Choose an option for every position in every sequence. The option that gets chosen is
    # the first one that has a cumulative probability greater than the random number, which
    # is the same as the number of options with a cumulative probability below the random number.
    random_numbers = np.random.random((num_sequences, len(seq_array)))
    chosen_options = np.sum(random_numbers[:, :, np.newaxis] > cumulative_probabilities[np.newaxis, :, :-1], axis=2)
    return CLASS_OPTIONS[seq_array[np.newaxis, :], chosen_options]


def check_hydropathy(variant_sequence: str,
                     target_hydropathy: float,
                     hydropathy_tolerance: float) -> bool:
    """
    Check if the hydropathy of a variant sequence is within the specified tolerance
    of the target hydropathy.

    Parameters:
    -----------
    original_hydropathy : float
        The hydropathy of the original sequence.
        
    variant_sequence : str
        The sequence to check.
        
    target_hydropathy : float
        The target hydropathy value.
        
    hydropathy_tolerance : float
        The acceptable deviation from the target hydropathy.
    Returns:
    --------
    bool
        True if the variant sequence's hydropathy is within the tolerance of the target,
        False otherwise.
    """
    return abs(Protein(variant_sequence).hydrophobicity - target_hydropathy) <= hydropathy_tolerance


# The charged residues, and the lowest and highest hydropathy of the residues that are not charged.
# These are used to check if a target hydropathy can be reached without changing the charged residues.
CHARGED_RESIDUES = ('D', 'E', 'K', 'R')
MIN_NOT_CHARGED_HYDROPATHY = min(HYDROPATHY_SCALE[index] for aa, index in AA_TO_INT.items() if aa not in CHARGED_RESIDUES)
MAX_NOT_CHARGED_HYDROPATHY = max(HYDROPATHY_SCALE[index] for aa, index in AA_TO_INT.items() if aa not in CHARGED_RESIDUES)


def hydropathy_target_is_unreachable(sequence: str,
                                     target_hydropathy: float,
                                     hydropathy_tolerance: float) -> bool:
    """
    Check if a target hydropathy can not be reached by a sequence when its charged
    residues (D, E, K, and R) are kept as they are and the other residues can
    only be changed to residues that are not charged.

    The highest hydropathy the sequence can have is when every residue that is not
    charged is the most hydrophobic residue (I), and the lowest is when every one of
    them is the least hydrophobic residue that is not charged (N or Q). If the target
    is further than the tolerance from that range, hydropathy optimization that
    preserves the charged residues can not reach it. Checking this first lets us skip
    an optimization that would use all of its iterations and still fail.

    Parameters:
    -----------
    sequence : str
        The sequence that the hydropathy would be optimized for.

    target_hydropathy : float
        The target hydropathy value.

    hydropathy_tolerance : float
        The acceptable deviation from the target hydropathy.

    Returns:
    --------
    bool
        True if the target hydropathy can not be reached. False if it is
        within the range of hydropathy values the sequence can have.
    """
    # add up the hydropathy of the charged residues and count the residues that are not charged.
    charged_hydropathy = 0.0
    num_not_charged = 0
    for aa in sequence:
        if aa in CHARGED_RESIDUES:
            charged_hydropathy += HYDROPATHY_SCALE[AA_TO_INT[aa]]
        else:
            num_not_charged += 1
    lowest_hydropathy = (charged_hydropathy + num_not_charged * MIN_NOT_CHARGED_HYDROPATHY) / len(sequence)
    highest_hydropathy = (charged_hydropathy + num_not_charged * MAX_NOT_CHARGED_HYDROPATHY) / len(sequence)
    # A very small amount is added to the tolerance so that rounding of floating point
    # numbers can never make a target that can be reached look like it can not be reached.
    allowed_difference = hydropathy_tolerance + 1e-9
    return bool(target_hydropathy > highest_hydropathy + allowed_difference
                or target_hydropathy < lowest_hydropathy - allowed_difference)


def calculate_amino_acid_class_fractions(sequence: str) -> dict:
    """
    Calculate the fraction of amino acids in each class for a given sequence.
    
    Parameters:
    -----------
    sequence : str
        Input protein sequence
        
    Returns:
    --------
    dict
        Dictionary with class names as keys and fractions as values
    """
    # Define amino acid classes
    aa_classes = {
        'aliphatic': set(['A', 'I', 'L', 'M', 'V']),
        'aromatic': set(['F', 'W', 'Y']),
        'polar': set(['S', 'T', 'N', 'Q']),
        'negative': set(['D', 'E']),
        'positive': set(['K', 'R']),
        'glycine': set(['G']),
        'cysteine': set(['C']),
        'proline': set(['P']),
        'histidine': set(['H'])
    }
    
    # Convert sequence to uppercase and get length
    sequence = sequence.upper()
    seq_length = len(sequence)
    
    if seq_length == 0:
        return {class_name: 0.0 for class_name in aa_classes.keys()}
    
    # Count amino acids in each class
    class_counts = {class_name: 0 for class_name in aa_classes.keys()}
    
    for aa in sequence:
        for class_name, class_aas in aa_classes.items():
            if aa in class_aas:
                class_counts[class_name] += 1
                break
    
    # Calculate fractions
    class_fractions = {class_name: count / seq_length 
                        for class_name, count in class_counts.items()}
    
    return class_fractions


def binarize_sequence_by_residues(sequence: str,
                       residues: list) -> np.ndarray:
    """
    Convert a sequence of amino acids into a ternary representation.
    
    Parameters:
    -----------
    sequence : str
        Input protein sequence.
        
    residues : list
        List of amino acids to include in the ternary representation.
        Residues in this list will be represented as 1, while all other residues
        will be represented as 0.
        
    Returns:
    --------
    np.ndarray
        Ternary representation of the sequence.
    """
    # Create a binary representation of the sequence
    binary_representation = np.zeros(shape=[len(sequence),], dtype=int)
    
    for i, aa in enumerate(sequence):
        if aa in residues:
            binary_representation[i] = 1
            
    return binary_representation



def get_linear_profile(sequence: str,
                       residues: list,
                       window_size: int,
                       return_binarized_seq=False) -> np.ndarray:
    """
    Get a linear profile of the sequence based on the presence of specified residues.
    The profile is calculated as a sliding window average of the binary representation.

    Parameters:
    -----------
    sequence : str
        Input protein sequence.
        
    residues : list
        List of amino acids to include in the profile.
        
    window_size : int
        Size of the sliding window for averaging.

    return_binarized_seq : bool
        If True, return the binary representation of the sequence instead of the profile.
        
    Returns:
    --------
    np.ndarray
        Linear profile of the sequence with shape (len(sequence), len(residues)).
    """
    # Check if window size is valid
    if window_size <= 0 or window_size > len(sequence):
        raise ValueError("Window size must be a positive integer less than or equal to the sequence length.")
    
    # Convert sequence to binary representation
    binary_array = binarize_sequence_by_residues(sequence, residues)
    
    # Calculate sliding window average for each position and residue type
    half_window = window_size // 2
    
    # Define window boundaries for every position at once
    positions = np.arange(len(sequence))
    starts = np.maximum(0, positions - half_window)
    ends = np.minimum(len(sequence), positions + half_window + 1)
    
    # Calculate average over the window for every position at once. The cumulative sum is
    # used to get the number of specified residues in each window, which is then divided 
    # by the size of each window. This avoids looping over every position in the sequence.
    cumulative_counts = np.concatenate(([0], np.cumsum(binary_array)))
    profile = (cumulative_counts[ends] - cumulative_counts[starts]) / (ends - starts)
    
    if return_binarized_seq:
        return profile, binary_array
    
    return profile

def decrease_res_asymmetry(sequence, residues, num_attempts=100):
    '''
    function to decrease how asymmetrrically specific residues
    are distributed in a sequence. 
    
    parameters
    -----------
    sequence : str
        The input sequence to modify.
    residues : list
        List of residues to consider for modification.
    num_attempts : int
        Number of attempts to reduce asymmetry. Default is 100.
        
    Returns
    --------
    str
        Modified sequence with reduced asymmetry in residue distribution.
    '''
    # calculate IWD of original protein. 
    starting_IWD = Protein(sequence).compute_iwd(target_residues=residues)

    # get residues in order that are in or not in residues. The sequence does
    # not change between attempts, so we only need to get these once.
    target_residues = [a for a in sequence if a in residues]
    other_residues = [a for a in sequence if a not in residues]

    for _ in range(num_attempts):
        # Convert to numpy array for easier manipulation
        # determine window size based on number of residues in sequence that are specified in residues.
        target_window_size = int(len(sequence)/len(target_residues))+1
        window_size = max(5, target_window_size)
        # make a list of window sizes that are + and - 3 from window_size
        window_sizes = [window_size + i for i in range(-3, 4) if window_size + i > 3]
        if window_sizes == []:
            window_sizes = [5]  # fallback to minimum window size if no valid sizes
        # randomly choose a window size from the list
        window_size = np.random.choice(window_sizes)
        
        # Calculate half window size
        half_window = window_size // 2
        
        # Calculate the linear NCPR for each sequence
        linear_profile, seqs_array = get_linear_profile(sequence, 
                                            residues, 
                                            window_size=window_size,
                                            return_binarized_seq=True)
        
        # sort the linear_profile by absolute value
        sorted_indices = np.argsort(linear_profile, axis=0)[::-1]

        # use np.random to get a random index from the first 10% of the sorted indices
        num_to_choose = max(1, len(sorted_indices) // 10)  # at least one position
        chosen_indices = sorted_indices[:num_to_choose]
        random_first_index = np.random.choice(chosen_indices)
        # now get from the last 10%
        last_indices = sorted_indices[-num_to_choose:]
        random_last_index = np.random.choice(last_indices)
        
        # get a charged position from the window in random_first_index. Only the positions
        # in the window need to be checked, which is faster than getting all positions that
        # are 1 in the sequence and intersecting them with the positions in the window.
        first_window_start = max(0, random_first_index - half_window)
        first_window_end = min(len(sequence), random_first_index + half_window + 1)
        first_window_positions = np.arange(first_window_start, first_window_end)
        first_window_target_positions = first_window_positions[seqs_array[first_window_start:first_window_end] == 1]
        # choose a random positon from first_window_target_positions
        if len(first_window_target_positions) > 0:
            random_first_pos = np.random.choice(first_window_target_positions)
        else:
            # If no target positions in window, return the sequence
            return sequence
        
        # get a random position in the random_last_window
        last_window_start = max(0, random_last_index - half_window)
        last_window_end = min(len(sequence), random_last_index + half_window + 1)
        last_window_positions = np.arange(last_window_start, last_window_end)
        random_last_position = np.random.choice(last_window_positions)
        
        # Move the charge from random_first_pos to random_last_position
        if random_first_pos != random_last_position:
            # Store what's currently at the target position
            displaced_value = seqs_array[random_last_position]
            # Move the charge to the target position
            charge_value = seqs_array[random_first_pos]
            seqs_array[random_last_position] = charge_value
            # Put the displaced value where the charge was
            seqs_array[random_first_pos] = displaced_value

        # Convert back to sequence using improved mapping
        # Uses the target and non-target residues from original sequence (see above)
        
        # Build the final sequence based on the modified binary array
        final_sequence = []
        target_idx = 0
        other_idx = 0
        
        # converting the array to a list first is faster than iterating over the array directly
        for position_value in seqs_array.tolist():
            if position_value == 1:
                if target_idx < len(target_residues):
                    final_sequence.append(target_residues[target_idx])
                    target_idx += 1
            else:
                if other_idx < len(other_residues):
                    final_sequence.append(other_residues[other_idx])
                    other_idx += 1

        if len(final_sequence) != len(sequence):
            raise ValueError("Final sequence length does not match original sequence length.")
    
        # Calculate the IWD of the modified sequence
        final_sequence = ''.join(final_sequence)
        final_IWD = Protein(final_sequence).compute_iwd(target_residues=residues)
    
        # If the IWD has not changed, return the original sequence
        if final_IWD < starting_IWD:
            return final_sequence

    # if we failed to reduce asymmetry after all attempts, return None
    return None

def increase_res_asymmetry(sequence, residues, num_attempts=100):
    '''
    Function to increase how asymmetrically specific residues
    are distributed in a sequence by moving them toward sequence ends.
    
    Parameters
    -----------
    sequence : str
        The input sequence to modify.
    residues : list
        List of residues to consider for modification.
    num_attempts : int
        Number of attempts to increase asymmetry. Default is 100.
        
    Returns
    --------
    str
        Modified sequence with increased asymmetry in residue distribution.
    '''
    # calculate IWD of original protein. 
    starting_IWD = Protein(sequence).compute_iwd(target_residues=residues)

    # Convert to numpy array for easier manipulation
    window_size = 5
    half_window = window_size // 2
    
    # binarize sequences
    original_array = binarize_sequence_by_residues(sequence, residues)
    seqs_array = np.copy(original_array)
    
    # Collect all target and non-target residues from original sequence
    target_residues = [aa for aa in sequence if aa in residues]
    other_residues = [aa for aa in sequence if aa not in residues]
    
    # Calculate current center of mass for target residues
    target_positions = np.where(seqs_array == 1)[0]
    if len(target_positions) == 0:
        return sequence  # No target residues to move
    
    target_center = np.mean(target_positions)
    seq_length = len(sequence)
    


    for _ in range(num_attempts):
        # Determine which end to push target residues towards
        # If center of mass is already in right half, push further right
        # If center of mass is in left half, push further left
        if target_center > seq_length / 2:
            # Push target residues further right (toward end)
            # Find leftmost target residue to move right
            leftmost_target_pos = np.min(target_positions)
            
            # Find available positions in right half that don't already have target residues
            right_half_start = seq_length // 2
            right_half_positions = np.arange(right_half_start, seq_length)
            available_mask = (seqs_array[right_half_start:] == 0) & (right_half_positions > leftmost_target_pos)
            available_right_positions = right_half_positions[available_mask]
            
            if len(available_right_positions) > 0:
                # Choose random position from available right positions
                target_pos = np.random.choice(available_right_positions)
                
                # Perform the swap
                seqs_array[target_pos] = 1
                seqs_array[leftmost_target_pos] = 0
        else:
            # Push target residues further left (toward beginning)
            # Find rightmost target residue to move left
            rightmost_target_pos = np.max(target_positions)
            
            # Find available positions in left half that don't already have target residues
            left_half_end = seq_length // 2
            left_half_positions = np.arange(left_half_end)
            available_mask = (seqs_array[:left_half_end] == 0) & (left_half_positions < rightmost_target_pos)
            available_left_positions = left_half_positions[available_mask]
            
            if len(available_left_positions) > 0:
                # Choose random position from available left positions
                target_pos = np.random.choice(available_left_positions)
                
                # Perform the swap
                seqs_array[target_pos] = 1
                seqs_array[rightmost_target_pos] = 0
        
        # Convert back to sequence using the same mapping as decrease_res_asymmetry
        final_sequence = []
        target_idx = 0
        other_idx = 0
        
        # converting the array to a list first is faster than iterating over the array directly
        for position_value in seqs_array.tolist():
            if position_value == 1:
                if target_idx < len(target_residues):
                    final_sequence.append(target_residues[target_idx])
                    target_idx += 1
            else:
                if other_idx < len(other_residues):
                    final_sequence.append(other_residues[other_idx])
                    other_idx += 1

        if len(final_sequence) != len(sequence):
            raise ValueError("Final sequence length does not match original sequence length.")
        
        # Calculate the IWD of the modified sequence
        final_sequence = ''.join(final_sequence)
        final_IWD = Protein(final_sequence).compute_iwd(target_residues=residues)
        
        # If the IWD has increased, return the modified sequence
        if final_IWD > starting_IWD:
            return final_sequence
        else:
            # If not, reset seqs_array to original state for next attempt
            seqs_array = np.copy(original_array)

    # if we failed to increase asymmetry after all attempts, return None
    return None



def find_hydro_range_constant_class(
        input_sequence: str):
    """
    Function to find the hydropathy range of a constant class variant.
    
    Parameters:
    -----------
    input_sequence : str
        The input protein sequence.
        
    Returns:
    --------
    tuple
        A tuple containing the minimum and maximum hydropathy values for the constant class variant.
    """
    # convert input sequence to
    min_hydro = sum([min_class_hydro[a] for a in input_sequence])
    min_hydro = min_hydro / len(input_sequence)
    max_hydro = sum([max_class_hydro[a] for a in input_sequence])
    max_hydro = max_hydro / len(input_sequence)
    if min_hydro < 0:
        min_hydro=0
    if max_hydro > 9:
        max_hydro=9
    return round(min_hydro,5), round(max_hydro,5)



def predict_variant_disorder_threshold(original_sequence, disorder_cutoff, metapredict_version,
                                       device=parameters.METAPREDICT_DEFAULT_DEVICE):
    """Predict the per-position reference used for relaxed variant filtering."""
    original_disorder = meta.predict_disorder([original_sequence], version=metapredict_version, device=device)
    return np.minimum(original_disorder[0][1], disorder_cutoff)


def check_variant_disorder_vectorized(
                              original_sequence,
                              sequences, 
                              strict_disorder=False,
                              disorder_cutoff=parameters.DISORDER_THRESHOLD,
                              metapredict_version=parameters.METAPREDICT_DEFAULT_VERSION,
                              return_best_sequence=False,
                              *, original_disorder_scores=None,
                              return_original_disorder_scores=False,
                              device=parameters.METAPREDICT_DEFAULT_DEVICE):
    """
    Check disorder of sequences using vectorized operations.
    This function defaults to comparing against a starting variant sequence. 
    By default, the sequence needs to either be above 0.5 or the variant value at that position
    to be disordered. It is the min of these values, so if the variant sequence (original_sequence)
    has a value below 0.5, that will be allowed. However, you can require that the sequence is
    disordered based on a cutoff value.

    Parameters
    ----------
    original_sequence : str
        The original sequence to compare against.
        This is used to determine if the sequence is disordered.
        If the sequence is the same as the original sequence, it is considered disordered.
    sequences : list, str, dict
        list, str, or dict of sequences to check for disorder
    strict_disorder : bool
        If True, all residues must be above the disorder cutoff to be considered disordered.
        default is False
    disorder_cutoff : float
        Cutoff for disorder. Above this value is considered disordered.
    metapredict_version : int
        Version of MetaPredict to use (1, 2, or 3)
        default is 3
    return_best_sequence : bool
        If True, return the sequence with the best disorder score
        default is False
    original_disorder_scores : np.ndarray or None
        Precomputed, cutoff-clipped reference for relaxed filtering, if available.
        If this is None and strict_disorder is False, the original sequence is
        predicted in the same call as the sequences that are being checked.
    return_original_disorder_scores : bool
        If True, also return the cutoff-clipped reference for the original sequence
        so that it can be reused the next time sequences are checked.
        This is None if strict_disorder is True and no reference was passed in.
        default is False
    device : str
        Device that metapredict predicts disorder on ('cpu', 'mps', 'cuda', or 'cuda:N')
        default is 'cpu'
    
    Returns
    -------
    list
        List of sequences that are disordered. None is returned if none of
        the sequences are disordered or if there were no sequences to check.
        If return_original_disorder_scores is True, a tuple of
        (list of sequences that are disordered, original_disorder_scores) is returned.
    """
    # if sequences are a numpy array, convert to list
    if isinstance(sequences, np.ndarray):
        sequences = sequences.tolist()
    # convert to list if str
    if isinstance(sequences, str):
        sequences = [sequences]
    # check if sequences is a dict
    if isinstance(sequences, dict):
        sequences = list(sequences.values())

    # if there are no sequences, there is nothing to check.
    if len(sequences) == 0:
        if return_original_disorder_scores:
            return None, original_disorder_scores
        return None

    # if strict_disorder is False, we need the disorder of the original sequence.
    # If we don't have it yet, predict it in the same call as the sequences we are
    # checking. One call with all of the sequences is faster than two separate calls.
    if not strict_disorder and original_disorder_scores is None:
        disorder_predictions = meta.predict_disorder([original_sequence] + list(sequences), version=metapredict_version, device=device)
        original_disorder_scores = np.minimum(disorder_predictions[0][1], disorder_cutoff)
        disorder_predictions = disorder_predictions[1:]
    else:
        # predict disorder for sequences
        disorder_predictions = meta.predict_disorder(sequences, version=metapredict_version, device=device)

    # separate out sequences and predictions into their own lists.
    seqs = [seq[0] for seq in disorder_predictions]
    disorder_scores = np.array([pred[1] for pred in disorder_predictions])

    # if strict_disorder is True, check if all residues are above the cutoff
    if strict_disorder:
        disorder = np.all(disorder_scores > disorder_cutoff, axis=1)

    # if strict_disorder is False, compare to the disorder of the original sequence
    else:
        # Create binary mask where True means that the values in the disorder_scores
        # are greater than original_disorder_scores
        mask = disorder_scores > original_disorder_scores

        # now get sequences that have all values above the original disorder scores
        disorder = np.all(mask, axis=1)

    # return sequences that are disordered
    disordered_seqs=[seqs[i] for i in range(len(seqs)) if disorder[i]]

    # if no disorderd sequences and return_best_sequence is True,
    # return the sequence with the highest mean disorder score
    if return_best_sequence and len(disordered_seqs) == 0:
        # return the sequence with the highest mean disorder score
        best_index = np.argmax(np.mean(disorder_scores, axis=1))
        disordered_seqs = seqs[best_index]
    
    elif disordered_seqs == []:
        # if no disordered sequences, return None
        disordered_seqs = None
    
    if return_original_disorder_scores:
        return disordered_seqs, original_disorder_scores

    # return disordered_seqs
    return disordered_seqs
