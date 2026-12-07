"""
VariantGenerator class that encapsulates all variant generation functions from variant_sequence_generation.py.
Allows setting common parameters once and reusing them across different methods.
This works as follows:
    1. The variant is attempted to be generated using the specified method.
    2. If the generated sequence does not meet the disorder criteria, it is discarded.
    3. The process is repeated for a specified number of attempts until a valid sequence is found or all attempts are exhausted.
    4. If a valid sequence is found, it is checked for disorder.
    5. If the sequence is disordered, it is returned. If not, the function tries again.

If more than one variant is requested (see VariantGenerator.generate_variants), the sequences
that are generated are checked for disorder together instead of one at a time.
"""
import math
import random
from numbers import Real
from sparrow.protein import Protein
from goose.backend import goose_tools, parameters
from goose.goose_exceptions import GooseFail, GooseInputError, GooseKappaFail
from goose.backend_sequence_generation.sequence_generation import by_properties
from goose.backend_variant_generation.helper_functions import (
    charge_compositions_support_kappa,
    check_variant_disorder_vectorized,
    count_charge_signs,
    hydropathy_range,
    needed_charged_residues,
    predict_variant_disorder_threshold,
)
from goose.backend_variant_generation import variant_sequence_generation as vsg

# Maximum number of sequences to check for disorder in a single call when more than
# one variant is requested. Checking many sequences in one call is much faster per
# sequence than checking them one at a time.
MAX_SEQUENCES_PER_DISORDER_CHECK = 32

# Maximum number of original sequences to remember the disorder of.
MAX_STORED_ORIGINAL_DISORDER = 100

# Number of kappa optimizations that are allowed to fail before we stop trying to make
# a variant, if none of the kappa optimizations for that variant have worked yet. A kappa
# optimization that fails uses all of its iterations, which can take anywhere from a second
# to a few minutes. If the kappa that is needed is not possible for the sequence, every
# attempt fails this way, so this keeps us from using all of num_attempts to find that out.
MAX_FAILED_KAPPA_OPTIMIZATIONS = 5


class VariantGenerator:
    """
    A class to generate protein sequence variants with consistent parameters.
    
    This class encapsulates all variant generation functions and allows you to set
    common parameters once, which will be used across all generation methods.
    """
    
    def __init__(self,
                 num_attempts: int = 200,
                 strict_disorder: bool = False,
                 disorder_cutoff: float = 0.5,
                 metapredict_version: int = 3,
                 hydropathy_tolerance: float = parameters.MAXIMUM_HYDRO_ERROR,
                 kappa_tolerance: float = parameters.MAXIMUM_KAPPA_ERROR,
                 device: str = parameters.METAPREDICT_DEFAULT_DEVICE):
        """
        Initialize the VariantGenerator with default parameters.
        
        Parameters
        ----------
        num_attempts : int
            Number of attempts to generate a variant.
            Default is 5
        strict_disorder : bool
            If True, all residues must be above the disorder cutoff to be considered disordered.
            Default is False
        disorder_cutoff : float
            Cutoff for disorder. Above this value is considered disordered.
            Default is 0.5
        metapredict_version : int
            Version of MetaPredict to use (1, 2, or 3)
            Default is 3
        hydropathy_tolerance : float
            Acceptable difference between achieved and target hydropathy.
            Default is parameters.MAXIMUM_HYDRO_ERROR
        kappa_tolerance : float
            Acceptable difference between achieved and target kappa.
            Default is parameters.MAXIMUM_KAPPA_ERROR
        device : str
            Device that metapredict predicts disorder on ('cpu', 'mps', 'cuda', or 'cuda:N')
            Default is 'cpu'
        """
        self.num_attempts = num_attempts
        self.strict_disorder = strict_disorder
        self.disorder_cutoff = disorder_cutoff
        self.metapredict_version = metapredict_version
        self.device = device
        self.hydropathy_tolerance = hydropathy_tolerance
        self.kappa_tolerance = kappa_tolerance
        # The disorder of the original sequences that variants have been compared to.
        # This lets us predict the disorder of an original sequence once instead of
        # every time a variant of it is checked.
        self._original_disorder_scores = {}
        # set up what is used when more than one variant is requested (see generate_variants).
        self._reset_variant_collection()
        # set up what is used to stop trying if kappa optimization keeps failing.
        self._reset_kappa_optimizations()

    def _reset_variant_collection(self, num_variants: int = 1):
        """
        Helper method to set (or reset) everything that is used to keep track of
        the variants when more than one variant is requested (see generate_variants).

        Parameters
        ----------
        num_variants : int
            The number of variants that are being generated.
            Default is 1, which means sequences are checked and returned one at a time.
        """
        # the number of variants that were requested
        self._num_variants = num_variants
        # the variants found so far (a dict is used to keep them in order without duplicates)
        self._variants = {}
        # the sequences that are waiting to be checked for disorder for each original sequence
        self._sequences_to_check = {}
        # every sequence that has been made so far
        self._seen_sequences = set()
        # the number of sequences that were checked for disorder and the number that passed
        self._num_checked = 0
        self._num_passed = 0
    
    def _check_disorder_and_return(self, input_sequence: str, variant_sequences,
                                   *, original_disorder_scores=None) -> str:
        """
        Helper method to check disorder and return the first valid sequence.

        If more than one variant was requested (see generate_variants), the sequences
        are not checked right away. They are held until there are enough of them to check
        together, and the variants are returned once enough of them have been found.
        
        Parameters
        ----------
        input_sequence : str
            The original input sequence
        variant_sequences : str or list
            The variant sequence(s) to check
        original_disorder_scores : np.ndarray or None
            Precomputed reference for relaxed disorder filtering, if available.
            
        Returns
        -------
        str, list, or None
            The first valid disordered sequence, or None if none found.
            If more than one variant was requested, a list of the variants once
            enough have been found, or None if more variants are still needed.
        """
        if self._num_variants == 1:
            disordered_sequences = self._get_disordered_sequences(
                input_sequence, variant_sequences, original_disorder_scores)
            
            if disordered_sequences is None:
                return None
            
            # Make sure we return a single sequence
            return disordered_sequences[0]

        # More than one variant was requested. Hold on to the sequences until there
        # are enough of them to check together.
        if isinstance(variant_sequences, str):
            variant_sequences = [variant_sequences]
        elif isinstance(variant_sequences, dict):
            variant_sequences = list(variant_sequences.values())
        if original_disorder_scores is not None:
            self._store_original_disorder_scores(input_sequence, original_disorder_scores)
        waiting = self._sequences_to_check.get(input_sequence, [])
        for sequence in variant_sequences:
            sequence = str(sequence)
            # only keep sequences that we have not seen yet.
            if sequence not in self._seen_sequences:
                self._seen_sequences.add(sequence)
                waiting.append(sequence)
        if len(waiting) > 0:
            self._sequences_to_check[input_sequence] = waiting

        # Not every sequence passes the disorder check. Use the fraction of sequences that
        # have passed so far to wait until we have about as many sequences as we expect to
        # need (up to the most that are checked at once). This keeps the number of separate
        # disorder checks low.
        num_needed = self._num_variants - len(self._variants)
        fraction_passed = (self._num_passed + 1) / (self._num_checked + 1)
        num_to_wait_for = min(math.ceil(num_needed / fraction_passed), MAX_SEQUENCES_PER_DISORDER_CHECK)
        num_waiting = sum(len(seqs) for seqs in self._sequences_to_check.values())
        if num_waiting < num_to_wait_for:
            return None

        self._check_waiting_sequences()
        if len(self._variants) >= self._num_variants:
            return list(self._variants)[:self._num_variants]
        return None

    def _get_disordered_sequences(self, input_sequence: str, variant_sequences,
                                  original_disorder_scores=None):
        """
        Helper method to get the sequences that pass the disorder check.

        The disorder of the original sequence is predicted the first time it is needed
        (in the same call as the sequences being checked) and is reused after that.

        Parameters
        ----------
        input_sequence : str
            The original input sequence
        variant_sequences : str or list
            The variant sequence(s) to check
        original_disorder_scores : np.ndarray or None
            Precomputed reference for relaxed disorder filtering, if available.

        Returns
        -------
        list or None
            The sequences that are disordered, or None if none are.
        """
        if original_disorder_scores is None:
            original_disorder_scores = self._original_disorder_scores.get(
                (input_sequence, self.disorder_cutoff, self.metapredict_version, self.device))

        disordered_sequences, original_disorder_scores = check_variant_disorder_vectorized(
            original_sequence=input_sequence,
            sequences=variant_sequences,
            strict_disorder=self.strict_disorder,
            disorder_cutoff=self.disorder_cutoff,
            metapredict_version=self.metapredict_version,
            return_best_sequence=False,
            original_disorder_scores=original_disorder_scores,
            return_original_disorder_scores=True,
            device=self.device,
        )
        if original_disorder_scores is not None:
            self._store_original_disorder_scores(input_sequence, original_disorder_scores)

        return disordered_sequences

    def _store_original_disorder_scores(self, input_sequence: str, original_disorder_scores):
        """
        Helper method to remember the disorder of an original sequence so that it
        does not need to be predicted again.
        """
        # don't let the number of stored sequences grow without limit.
        if len(self._original_disorder_scores) >= MAX_STORED_ORIGINAL_DISORDER:
            self._original_disorder_scores = {}
        # The device is part of the key because the scores of two devices can differ in the last digit.
        self._original_disorder_scores[
            (input_sequence, self.disorder_cutoff, self.metapredict_version, self.device)] = original_disorder_scores

    def _check_waiting_sequences(self):
        """
        Helper method to check the sequences that are waiting to be checked for disorder.
        Sequences that pass are added to the variants. This stops as soon as enough
        variants have been found, so sequences are not checked if they are not needed.
        """
        for input_sequence in list(self._sequences_to_check):
            waiting = self._sequences_to_check.pop(input_sequence)
            while len(waiting) > 0 and len(self._variants) < self._num_variants:
                # Check twice as many sequences as we still need (if that many are waiting)
                # because not every sequence passes, and checking a few more sequences
                # in the same call costs much less than making another call.
                num_to_check = max(2 * (self._num_variants - len(self._variants)), 4)
                num_to_check = min(num_to_check, MAX_SEQUENCES_PER_DISORDER_CHECK)
                disordered_sequences = self._get_disordered_sequences(input_sequence, waiting[:num_to_check])
                self._num_checked += len(waiting[:num_to_check])
                waiting = waiting[num_to_check:]
                if disordered_sequences is not None:
                    self._num_passed += len(disordered_sequences)
                    for sequence in disordered_sequences:
                        self._variants[sequence] = True

    def _reset_kappa_optimizations(self):
        """
        Helper method to start keeping track of the kappa optimizations for a new variant
        (or for a new set of variants if more than one was requested, see generate_variants).
        """
        # the number of kappa optimizations that failed before any of them worked
        self._num_failed_kappa_optimizations = 0
        # True once a sequence with the kappa that the variant needs to have has been made
        self._kappa_optimization_worked = False
        # True if we stopped trying to make the variant because kappa optimization kept failing
        self.kappa_optimization_failed = False

    def _count_failed_kappa_optimization(self) -> bool:
        """
        Helper method to keep track of the kappa optimizations that did not reach the
        kappa that a variant needs to have, and to decide if we should stop trying.

        If the first MAX_FAILED_KAPPA_OPTIMIZATIONS kappa optimizations all fail, the kappa
        is probably not possible for the sequence, so we stop instead of using all of
        num_attempts (see MAX_FAILED_KAPPA_OPTIMIZATIONS). If a sequence with the kappa
        that is needed has already been made, the kappa is possible and we keep trying.

        Returns
        -------
        bool
            True if we should stop trying to make the variant. If so,
            kappa_optimization_failed is also set to True.
        """
        if self._kappa_optimization_worked:
            return False
        self._num_failed_kappa_optimizations += 1
        if self._num_failed_kappa_optimizations >= MAX_FAILED_KAPPA_OPTIMIZATIONS:
            self.kappa_optimization_failed = True
        return self.kappa_optimization_failed

    def generate_variants(self, variant_method: str, num_variants: int, **method_kwargs) -> list:
        """
        Generate more than one variant of a sequence using any of the variant methods.

        This is much faster than calling the method once for every variant because
        the disorder of the input sequence is only predicted once and the sequences
        that are made are checked for disorder together instead of one at a time.

        Parameters
        ----------
        variant_method : str
            Name of the method to use to make the variants.
            For example, 'constant_properties_and_class'.
        num_variants : int
            Number of variants to generate. The method is used (with num_attempts
            attempts each time) until there are enough variants or until all of
            the attempts do not find any new variants.
        **method_kwargs : dict
            The arguments for the method, including input_sequence.

        Returns
        -------
        list
            List of variant sequences without duplicates. The input sequence is never
            one of the variants. If num_variants variants could not be generated, the
            list has the variants that were generated (it is empty if none were).
        """
        method = getattr(self, variant_method)
        self._reset_variant_collection(num_variants)
        # the kappa optimizations are kept track of for all of the variants together.
        self._reset_kappa_optimizations()
        # the input sequence is never returned as one of the variants.
        self._seen_sequences.add(method_kwargs.get('input_sequence'))
        try:
            while len(self._variants) < num_variants:
                num_variants_found = len(self._variants)
                variant = method(**method_kwargs)
                # some methods can return a single sequence without checking it for disorder.
                if isinstance(variant, str) and variant not in self._seen_sequences:
                    self._seen_sequences.add(variant)
                    self._variants[variant] = True
                # The method returns as soon as enough variants are found. If it ran out of
                # attempts first, there can still be sequences that are waiting to be checked.
                self._check_waiting_sequences()
                # stop if all of the attempts did not find any new variants.
                if len(self._variants) == num_variants_found:
                    break
            variants = list(self._variants)[:num_variants]
        finally:
            # go back to making one variant at a time.
            self._reset_variant_collection()

        return variants

    
    def shuffle_specific_regions(self,
                                  input_sequence: str,
                                  shuffle_regions: list) -> str:
        """
        Generate a variant sequence by shuffling specified regions of the input sequence.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        shuffle_regions : list
            List of tuples specifying regions to shuffle. Each tuple should contain
            (start_index, end_index) for the region to shuffle.
            
        Returns
        -------
        str
            A generated variant sequence with specified regions shuffled.
        """
        # validate that shuffle_regions are valid
        if not all(isinstance(region, tuple) and len(region) == 2 for region in shuffle_regions):
            raise ValueError("shuffle_regions must be a list of tuples with (start_index, end_index) pairs.")
        # validate that start_index < end_index for each region
        for region in shuffle_regions:
            if region[0] >= region[1]:
                raise ValueError("Each region's start_index must be less than end_index.")
        # validate that start_index and end_index are within the bounds of the input_sequence
        sequence_length = len(input_sequence)
        for region in shuffle_regions:
            if region[0] < 0 or region[1] > sequence_length:
                raise ValueError("Each region's start_index and end_index must be within the bounds of the input_sequence.")

        for _ in range(self.num_attempts):
            shuffle_vars = []
            for _ in range(10):
                shuffle_vars.append(vsg.shuffle_specific_regions_sequence(input_sequence, shuffle_regions))
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, shuffle_vars)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None
    
    def shuffle_except_specific_regions(self,
                                        input_sequence: str,
                                        excluded_regions: list) -> str:
        """
        Generate a variant sequence by shuffling all regions except specified ones.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        excluded_regions : list
            List of tuples specifying regions to exclude from shuffling.
            Each tuple should contain (start_index, end_index) for the region to exclude.
            
        Returns
        -------
        str
            A generated variant sequence with specified regions excluded from shuffling.
        """
        # validate that excluded_regions are valid
        if not all(isinstance(region, tuple) and len(region) == 2 for region in excluded_regions):
            raise ValueError("excluded_regions must be a list of tuples with (start_index, end_index) pairs.")
        # validate that start_index < end_index for each region
        for region in excluded_regions:
            if region[0] >= region[1]:
                raise ValueError("Each region's start_index must be less than end_index.")
        # validate that start_index and end_index are within the bounds of the input_sequence
        sequence_length = len(input_sequence)
        for region in excluded_regions:
            if region[0] < 0 or region[1] > sequence_length:
                raise ValueError("Each region's start_index and end_index must be within the bounds of the input_sequence.")


        for _ in range(self.num_attempts):
            shuffle_vars = []
            for _ in range(10):
                shuffle_vars.append(vsg.shuffle_except_specific_regions_sequence(input_sequence, excluded_regions))
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, shuffle_vars)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None
    
    def shuffle_specific_residues(self,
                                   input_sequence: str,
                                   target_residues: list) -> str:
        """
        Generate a variant sequence by shuffling residues within a specified target residues.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        target_residues : list
            List of residues to shuffle within the sequence.
            
        Returns
        -------
        str
            A generated variant sequence with specified residues shuffled.
        """
        # dict of classes that are possible to choose
        classdict={'charged':['D', 'E', 'K', 'R'], 'polar':['Q', 'N', 'S', 'T'], 'aromatic':
        ['F', 'W', 'Y'], 'aliphatic': ['I', 'V', 'L', 'A', 'M'], 'negative':['D', 'E'], 'positive':['K', 'R']}
        
        # if input is a class as a list, pull the first element
        if isinstance(target_residues, list):
            if target_residues[0] in classdict:
                target_residues=target_residues[0] 
        
        # if string is the input, see if its the classdict or amino acids. 
        if isinstance(target_residues, str):
            if target_residues in classdict:
                # if target_aas is a class, get the list of amino acids in that class
                target_residues = classdict[target_residues]
            else:
                # if target_aas is a single amino acid, convert to list
                target_residues = list(target_residues)

        # make sure that there is at least 1 target residue in the input sequence
        if not any(residue in input_sequence for residue in target_residues):
            raise ValueError("No target residues found in the input sequence. Please ensure that at least one of the target residues is present in the input sequence.")

        # get the identity of the target residues in the sequence. 
        target_residues_in_sequence = [residue for residue in target_residues if residue in input_sequence]
        # make sure not only one residue getting shuffled, this does nothing.
        if len(set(target_residues_in_sequence)) < 2:
            raise ValueError("Only one target residue found in the input sequence. This will not change the sequence. Make sure at least two targets in input sequence.")

        for _ in range(self.num_attempts):
            shuff_seqs = []
            for _ in range(10):
                shuff_seqs.append(vsg.shuffle_specific_residues_sequence(input_sequence, target_residues))
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, shuff_seqs)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None

    def shuffle_except_specific_residues(self,
                                   input_sequence: str,
                                   excluded_residues: list) -> str:
        """
        Generate a variant sequence by shuffling residues not specified in excluded_residues.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        excluded_residues : list
            List of residues to exclude from shuffling.
            
        Returns
        -------
        str
            A generated variant sequence with specified residues excluded from shuffling.
        """
        # dict of classes that are possible to choose
        classdict={'charged':['D', 'E', 'K', 'R'], 'polar':['Q', 'N', 'S', 'T'], 'aromatic':
        ['F', 'W', 'Y'], 'aliphatic': ['I', 'V', 'L', 'A', 'M'], 'negative':['D', 'E'], 'positive':['K', 'R']}

        # if input is a class as a list, pull the first element
        if isinstance(excluded_residues, list):
            if excluded_residues[0] in classdict:
                excluded_residues=excluded_residues[0] 

        if isinstance(excluded_residues, str):
            if excluded_residues in classdict:
                # if target_aas is a class, get the list of amino acids in that class
                excluded_residues = classdict[excluded_residues]
            else:
                # if target_aas is a single amino acid, convert to list
                excluded_residues = list(excluded_residues) 

        # get all residues to be excluded from the input sequence
        excluded_residues_in_sequence = [residue for residue in excluded_residues if residue in input_sequence]
        # make sure not all residues are excluded, this does nothing.
        if len(set(excluded_residues_in_sequence)) == len(set(input_sequence)):
            raise ValueError("All residues in the input sequence are excluded. This will not change the sequence. Make sure at least one residue is not in excluded_residues.")

        for _ in range(self.num_attempts):
            shuff_seqs = []
            for _ in range(10):
                shuff_seqs.append(vsg.shuffle_except_specific_residues_sequence(
                    input_sequence, 
                    excluded_residues=excluded_residues
                ))
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, shuff_seqs)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None


    def weighted_shuffle_specific_residues(self,
                                     input_sequence: str,
                                    target_residues: list,
                                    shuffle_weight: float) -> str:
        """
        Generate a variant sequence by shuffling residues with a specified weight.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        target_residues : list
            List of residues to shuffle within the sequence.
        shuffle_weight : float
            Weight for the shuffling process.
            
        Returns
        -------
        str
            A generated variant sequence with specified residues shuffled.
        """


        # dict of classes that are possible to choose
        classdict={'charged':['D', 'E', 'K', 'R'], 'polar':['Q', 'N', 'S', 'T'], 'aromatic':
        ['F', 'W', 'Y'], 'aliphatic': ['I', 'V', 'L', 'A', 'M'], 'negative':['D', 'E'], 'positive':['K', 'R']}

        # if input is a class as a list, pull the first element
        if isinstance(target_residues, list):
            if target_residues[0] in classdict:
                target_residues=target_residues[0] 

        if isinstance(target_residues, str):
            if target_residues in classdict:
                # if target_aas is a class, get the list of amino acids in that class
                target_residues = classdict[target_residues]
            else:
                # if target_aas is a single amino acid, convert to list
                target_residues = list(target_residues)


        # make sure that there is at least 1 target residue in the input sequence
        if not any(residue in input_sequence for residue in target_residues):
            raise ValueError("No target residues found in the input sequence. Please ensure that at least one of the target residues is present in the input sequence.")

        # get the identity of the target residues in the sequence. 
        target_residues_in_sequence = [residue for residue in target_residues if residue in input_sequence]
        # make sure not only one residue getting shuffled, this does nothing.
        if len(set(target_residues_in_sequence)) < 2:
            raise ValueError("Only one target residue found in the input sequence. This will not change the sequence. Make sure at least two targets in input sequence.")


        for _ in range(self.num_attempts):
            variant_sequence = vsg.weighted_shuffle_specific_residues_sequence(
                input_sequence,
                target_aas=target_residues,
                shuffle_weight=shuffle_weight
            )
            if variant_sequence is None:
                continue
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None

    def targeted_reposition_specific_residues(self,
                                        input_sequence: str,
                                        target_residues: list) -> str:
        """
        Generate a variant sequence by repositioning specified target residues.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        target_residues : list
            List of residues to reposition within the sequence.
            
        Returns
        -------
        str
            A generated variant sequence with specified residues repositioned.
        """
        # Define amino acid classes
        amino_acid_classes = {
            'charged': ['D', 'E', 'K', 'R'], 
            'polar': ['Q', 'N', 'S', 'T'], 
            'aromatic': ['F', 'W', 'Y'], 
            'aliphatic': ['I', 'V', 'L', 'A', 'M'], 
            'negative': ['D', 'E'], 
            'positive': ['K', 'R']
        }

        # if input is a class as a list, pull the first element
        if isinstance(target_residues, list):
            if target_residues[0] in amino_acid_classes:
                target_residues = target_residues[0]

        # Process target_residues input
        if isinstance(target_residues, str):
            if target_residues in amino_acid_classes:
                target_residues = amino_acid_classes[target_residues]
            else:
                # Convert single amino acid string to list
                target_residues = list(target_residues.upper())   

        # make sure that there is at least 1 target residue in the input sequence
        if not any(residue in input_sequence for residue in target_residues):
            raise ValueError("No target residues found in the input sequence. Please ensure that at least one of the target residues is present in the input sequence.")
 

        for _ in range(self.num_attempts):
            variant_sequence = vsg.targeted_reposition_specific_residues_sequence(
                input_sequence,
                target_residues=target_residues
            )
            if variant_sequence is None:
                continue
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None


    def change_residue_asymmetry(self,
                            input_sequence: str,
                            target_residues: list,
                            num_changes: int = 1,
                            increase_or_decrease: str = 'increase') -> str:
        """
        Generate a variant sequence by introducing asymmetry in specified residues.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        target_residues : list
            List of residues to introduce asymmetry in.
        num_changes : int
            Number of residues to change to make the sequence asymmetric.
            Default is 1
        increase_or_decrease : str
            Whether to increase or decrease the asymmetry.
            Default is 'increase'
            
        Returns
        -------
        str
            A generated variant sequence with specified residues made asymmetric.
        """
        # dict of classes that are possible to choose
        classdict={'charged':['D', 'E', 'K', 'R'], 'polar':['Q', 'N', 'S', 'T'], 'aromatic':
        ['F', 'W', 'Y'], 'aliphatic': ['I', 'V', 'L', 'A', 'M'], 'negative':['D', 'E'], 'positive':['K', 'R']}

        if isinstance(target_residues, list):
            if target_residues[0] in classdict:
                target_residues = classdict[target_residues[0]]

        if isinstance(target_residues, str):
            if target_residues in classdict:
                # if target_aas is a class, get the list of amino acids in that class
                target_residues = classdict[target_residues]
            else:
                # if target_aas is a single amino acid, convert to list
                target_residues = list(target_residues)

        # make sure that there is at least 1 target residue in the input sequence
        if not any(residue in input_sequence for residue in target_residues):
            raise ValueError("No target residues found in the input sequence. Please ensure that at least one of the target residues is present in the input sequence.")

        if isinstance(target_residues, str):
            target_residues = list(target_residues)
        
        for _ in range(self.num_attempts):
            variant_sequence = vsg.change_residue_asymmetry_sequence(
                input_sequence,
                target_residues=target_residues,
                num_changes=num_changes,
                increase_or_decrease=increase_or_decrease
            )
            if variant_sequence is None:
                continue
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None
    
    
    def constant_properties(self,
                       input_sequence: str,
                       exclude_residues: list = None) -> str:
        """
        Generate a new variant where the sequence is constrained by hydropathy, 
        NCPR, FCR, and kappa values.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        exclude_residues : list
            List of residues to exclude from the variant generation.
            If None, no residues are excluded.
            
        Returns
        -------
        str
            A generated variant sequence that meets the disorder criteria.
        """
        protein = Protein(input_sequence)
        original_hydropathy = protein.hydrophobicity
        original_kappa = protein.kappa
        original_FCR = protein.FCR
        original_NCPR = protein.NCPR
        length = len(input_sequence)
        
        for _ in range(self.num_attempts):
            seq = by_properties(
                length, 
                fcr=original_FCR, 
                ncpr=original_NCPR, 
                hydropathy=original_hydropathy, 
                kappa=original_kappa, 
                exclude_residues=exclude_residues,
                num_attempts=5000,
                hydropathy_tolerance=self.hydropathy_tolerance,
                kappa_tolerance=self.kappa_tolerance,
                metapredict_version=self.metapredict_version,
                return_all_sequences=True,
                check_sequence_disorder=False,
                batch_size=200,
                device=self.device
            )
            if seq is None:
                continue
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, seq)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None
    

    def constant_residues_and_properties(self,
                                   input_sequence: str,
                                   constant_residues: list) -> str:
        """
        Generate a variant sequence by keeping specified residues constant.
        Hydropathy, kappa, ncpr and fcr are also held constant.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        constant_residues : list
            List of residues to keep constant in the variant sequence.
            
        Returns
        -------
        str
            A generated variant sequence that meets the disorder criteria.
        """
        # make sure that there is at least 1 target residue in the input sequence
        if not any(residue in input_sequence for residue in constant_residues):
            raise ValueError("No constant residues found in the input sequence. Please ensure that at least one of the constant residues is present in the input sequence.")


        for _ in range(self.num_attempts):
            variant_sequence = vsg.constant_residues_and_properties_sequence(
                input_sequence,
                constant_residues=constant_residues,
                hydropathy_tolerance=self.hydropathy_tolerance
            )
            if variant_sequence is None:
                continue
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None
    

    def constant_properties_and_class(self, input_sequence: str) -> str:
        """
        Generate a new variant sequence by constant class mutation.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
            
        Returns
        -------
        str
            A generated variant sequence that meets the disorder criteria.
        """
        
        for _ in range(self.num_attempts):
            # if more than one variant was requested, use all of the sequences that get made.
            variant_sequence = vsg.constant_properties_and_class_sequence(
                input_sequence,
                kappa_tolerance=self.kappa_tolerance,
                hydropathy_tolerance=self.hydropathy_tolerance,
                return_all_sequences=self._num_variants > 1
            )
            if variant_sequence is None:
                continue
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None

    def constant_properties_and_class_by_order(self, input_sequence: str) -> str:
        """
        Generate a constant class variant of the input sequence.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
            
        Returns
        -------
        str
            A generated variant sequence that meets the disorder criteria.
        """
        # sequences that have already been checked for disorder
        checked_sequences = set()

        # First try making many sequences at once where every residue is changed to a different
        # residue in its class, and check them for disorder together. This is much faster than
        # making and checking one sequence at a time. Only a few sequences are checked at first
        # because most of the time at least one of them is disordered. Up to num_attempts
        # sequences are checked this way for each variant that is needed.
        num_to_check = 4
        max_to_check = self.num_attempts * (self._num_variants - len(self._variants))
        while len(checked_sequences) < max_to_check:
            # if more than one variant was requested, make enough sequences for the ones we still need.
            num_needed = self._num_variants - len(self._variants)
            variant_sequences = vsg.constant_properties_and_class_by_order_sequences(
                input_sequence,
                num_sequences=max(num_to_check, 2 * num_needed),
                hydropathy_tolerance=self.hydropathy_tolerance
            )
            variant_sequences = [seq for seq in variant_sequences if seq not in checked_sequences]
            # if there are no new sequences, use the approach below instead.
            if len(variant_sequences) == 0:
                break
            checked_sequences.update(variant_sequences)

            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequences)
            if disordered_sequence is not None:
                return disordered_sequence
            # check more sequences at once if none of the first ones were disordered.
            num_to_check = min(4 * num_to_check, MAX_SEQUENCES_PER_DISORDER_CHECK)

        # If that did not work, make one sequence at a time (up to num_attempts times). This
        # approach can keep some of the original residues, which is needed when the hydropathy
        # can not be matched if every residue is changed.
        for _ in range(self.num_attempts):
            variant_sequence = vsg.constant_properties_and_class_by_order_sequence(
                input_sequence,
                hydropathy_tolerance=self.hydropathy_tolerance
            )
            if variant_sequence is None or variant_sequence in checked_sequences:
                continue
            checked_sequences.add(variant_sequence)
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None


    def change_hydropathy_constant_class(self,
                                   input_sequence: str,
                                   target_hydropathy: float) -> str:
        """
        Generate a hydropathy class variant of the input sequence.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        target_hydropathy : float
            Target mean hydropathy value to achieve.
            
        Returns
        -------
        str
            A generated variant sequence that meets the disorder criteria.
        """
        # determine the possible hydropathy range
        prot_object = Protein(input_sequence)
        min_hydropathy, max_hydropathy = hydropathy_range(
            len(input_sequence),
            prot_object.FCR,
            prot_object.NCPR
        )

        # check if target hydropathy is within the range
        if target_hydropathy < min_hydropathy or target_hydropathy > max_hydropathy:
            raise ValueError(f"Target hydropathy {target_hydropathy} is out of bounds based on required FCR and NCPR values for input sequence."
                             f"Valid range is [{min_hydropathy}, {max_hydropathy}].")

        for _ in range(self.num_attempts):
            variant_sequence = vsg.change_hydropathy_constant_class_sequence(
                input_sequence,
                target_hydropathy=target_hydropathy,
                hydropathy_tolerance=self.hydropathy_tolerance
            )
            if variant_sequence is None:
                continue
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None
    
    def change_fcr_minimize_class_changes(self,
                            input_sequence: str,
                            target_FCR: float) -> str:
        """
        Generate a FCR class variant of the input sequence.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        target_FCR : float
            Target FCR value to achieve.
            
        Returns
        -------
        str
            A generated variant sequence that meets the disorder criteria.
        """
        # if one variant was requested, start keeping track of the kappa optimizations again.
        if self._num_variants == 1:
            self._reset_kappa_optimizations()

        for _ in range(self.num_attempts):
            try:
                variant_sequence = vsg.change_fcr_minimize_class_changes_sequence(
                    input_sequence,
                    target_FCR=target_FCR,
                    hydropathy_tolerance=self.hydropathy_tolerance,
                    kappa_tolerance=self.kappa_tolerance,
                    raise_if_kappa_fails=True
                )
            except GooseKappaFail:
                # stop trying if kappa optimization keeps failing.
                if self._count_failed_kappa_optimization():
                    return None
                continue
            if variant_sequence is None:
                continue
            self._kappa_optimization_worked = True
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None
    
    def change_ncpr_constant_class(
        self,
        input_sequence: str,
        target_NCPR: float,
        *,
        max_kappa_iterations: int = None,
        min_kappa_fcr: float = parameters.NCPR_VARIANT_MIN_KAPPA_FCR,
        min_kappa_charge_balance: float = parameters.NCPR_VARIANT_MIN_KAPPA_CHARGE_BALANCE,
        preserve_kappa: bool = True,
    ) -> str:
        """
        Generate a NCPR class variant of the input sequence.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        target_NCPR : float
            Target NCPR value to achieve.
        max_kappa_iterations : int or None
            Maximum kappa optimization iterations per candidate. None uses the default.
        min_kappa_fcr : float
            Minimum FCR in both the input and the variant to preserve kappa.
        min_kappa_charge_balance : float
            Minimum FCR - abs(NCPR) in both the input and the variant to preserve kappa.
        preserve_kappa : bool
            Apply kappa preservation when both charge compositions are eligible.
            
        Returns
        -------
        str
            A generated variant sequence that meets the disorder criteria.
        """
        if not isinstance(preserve_kappa, bool):
            raise GooseInputError('preserve_kappa must be a boolean.')
        goose_tools.check_property_optimization_iterations(max_kappa_iterations=max_kappa_iterations)
        if max_kappa_iterations is None:
            max_kappa_iterations = parameters.NCPR_VARIANT_KAPPA_ITERATIONS

        for name, value in (('min_kappa_fcr', min_kappa_fcr),
                            ('min_kappa_charge_balance', min_kappa_charge_balance)):
            if not isinstance(value, Real) or isinstance(value, bool) or not 0 <= value <= 1:
                raise GooseInputError(f'{name} must be a number between 0 and 1.')

        protein = Protein(input_sequence)
        length = len(input_sequence)
        original_counts = count_charge_signs(input_sequence)
        fcr = sum(original_counts) / length
        if not isinstance(target_NCPR, Real) or isinstance(target_NCPR, bool):
            raise GooseInputError('target_NCPR must be a finite number.')
        # FCR is also reported as the sum of two fractions, which can differ by one ULP.
        limit = max(fcr, protein.FCR)
        if not -limit <= target_NCPR <= limit:
            raise GooseInputError(f'target_NCPR must be between {-fcr:g} and {fcr:g} for this sequence (±FCR).')

        counts = needed_charged_residues(length, protein.FCR, target_NCPR)
        variant_counts = counts['positive'], counts['negative']
        attempts = range(self.num_attempts)
        if not attempts:
            return None
        if variant_counts == original_counts:
            if self.strict_disorder:
                return self._check_disorder_and_return(input_sequence, input_sequence)
            return input_sequence

        if preserve_kappa and charge_compositions_support_kappa(
            length, original_counts, variant_counts, min_kappa_fcr, min_kappa_charge_balance,
        ) and not vsg.ncpr_variant_kappa_is_possible(
            length, *variant_counts, protein.kappa, self.kappa_tolerance,
        ):
            raise GooseFail('The target NCPR requires charge counts that cannot preserve the original '
                            'kappa within kappa_tolerance. Adjust target_NCPR or kappa_tolerance.')

        checked_sequences = set()
        reference_disorder = None
        for _ in attempts:
            variant_sequence = vsg.change_ncpr_constant_class_sequence(
                input_sequence,
                target_NCPR=target_NCPR,
                hydropathy_tolerance=self.hydropathy_tolerance,
                kappa_tolerance=self.kappa_tolerance,
                max_kappa_iterations=max_kappa_iterations,
                min_kappa_fcr=min_kappa_fcr,
                min_kappa_charge_balance=min_kappa_charge_balance,
                preserve_kappa=preserve_kappa,
            )
            if variant_sequence is None or variant_sequence in checked_sequences:
                continue
            checked_sequences.add(variant_sequence)
            if not self.strict_disorder and reference_disorder is None:
                reference_disorder = predict_variant_disorder_threshold(
                    input_sequence, self.disorder_cutoff, self.metapredict_version,
                    device=self.device,
                )
            disordered_sequence = self._check_disorder_and_return(
                input_sequence, variant_sequence, original_disorder_scores=reference_disorder,
            )
            if disordered_sequence is not None:
                return disordered_sequence

        return None
    
    def change_kappa(self,
                        input_sequence: str,
                        target_kappa: float) -> str:
        """
        Generate a kappa class variant of the input sequence.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        target_kappa : float
            Target kappa value to achieve.
            
        Returns
        -------
        str
            A generated variant sequence that meets the kappa criteria.
        """
        # make a copy of the input sequence so we can go back to it if we need to
        original_sequence = input_sequence
        # number of times the disorder check failed
        num_failed_checks = 0
        # if one variant was requested, start keeping track of the kappa optimizations again.
        if self._num_variants == 1:
            self._reset_kappa_optimizations()
        # iterate.
        for _ in range(self.num_attempts):
            # if more than one variant was requested, use all of the sequences that get made.
            try:
                variant_sequence = vsg.change_kappa_sequence(
                    input_sequence,
                    target_kappa=target_kappa,
                    kappa_tolerance=self.kappa_tolerance,
                    return_all_sequences=self._num_variants > 1,
                    raise_if_kappa_fails=True
                )
            except GooseKappaFail:
                # stop trying if kappa optimization keeps failing.
                if self._count_failed_kappa_optimization():
                    return None
                continue
            if variant_sequence is None:
                continue
            self._kappa_optimization_worked = True
            
            num_passed = self._num_passed
            # the variant is always compared to the original sequence, even if it
            # was made from a shuffled version of the original sequence (see below).
            disordered_sequence = self._check_disorder_and_return(original_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
            elif len(self._sequences_to_check) > 0 or self._num_passed > num_passed:
                # More than one variant was requested (see generate_variants) and the sequence
                # is waiting to be checked for disorder, or sequences were just checked and
                # some of them passed. Either way, we don't need to change the input sequence.
                continue
            else:
                # some times sequences get hung on not being disordered enough and the function gets kappa
                # before it changes the sequence significantly. This can get around that. 
                # only shuffle every other time the disorder check fails
                if num_failed_checks % 2 == 0:
                    input_sequence = list(input_sequence)
                    random.shuffle(input_sequence)
                    input_sequence = ''.join(input_sequence)
                else:
                    # go back to the original sequence
                    input_sequence = original_sequence
                num_failed_checks += 1
        
        return None

    
    def change_properties_minimze_differences(self,
                           input_sequence: str,
                           target_hydropathy: float = None,
                           target_kappa: float = None,
                           target_FCR: float = None,
                           target_NCPR: float = None) -> str:
        """
        Generate a minimal variant of the input sequence.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        target_hydropathy : float
            Target mean hydropathy value to achieve.
            If None, hydropathy optimization is not performed.
        target_kappa : float
            Target kappa value to achieve.
            If None, kappa optimization is not performed.
        target_FCR : float
            Target FCR value to achieve.
            If None, FCR optimization is not performed.
        target_NCPR : float
            Target NCPR value to achieve.
            If None, NCPR optimization is not performed.
            
        Returns
        -------
        str
            A generated variant sequence that meets the disorder criteria.
        """
        # if one variant was requested, start keeping track of the kappa optimizations again.
        if self._num_variants == 1:
            self._reset_kappa_optimizations()

        for _ in range(self.num_attempts):
            try:
                variant_sequence = vsg.change_properties_minimize_differences_sequence(
                    input_sequence,
                    target_hydropathy=target_hydropathy,
                    target_kappa=target_kappa,
                    target_FCR=target_FCR,
                    target_NCPR=target_NCPR,
                    hydropathy_tolerance=self.hydropathy_tolerance,
                    kappa_tolerance=self.kappa_tolerance,
                    raise_if_kappa_fails=True
                )
            except GooseKappaFail:
                # stop trying if kappa optimization keeps failing.
                if self._count_failed_kappa_optimization():
                    return None
                continue
            if variant_sequence is None:
                continue
            self._kappa_optimization_worked = True
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None


    def change_any_properties(self,
                                  input_sequence: str,
                                  target_FCR: float=None,
                                  target_NCPR: float=None,
                                  target_kappa: float=None,
                                  target_hydropathy: float=None) -> str:
        """
        Generate a variant sequence by constraining FCR, NCPR, kappa, and hydropathy.
        
        Parameters
        ----------
        input_sequence : str
            The input sequence to generate a variant from.
        target_FCR : float
            Target FCR value to achieve.
        target_NCPR : float
            Target NCPR value to achieve.
        target_kappa : float
            Target kappa value to achieve.
        target_hydropathy : float
            Target hydropathy value to achieve.
            
        Returns
        -------
        str
            A generated variant sequence that meets the disorder criteria.
        """
        # if one variant was requested, start keeping track of the kappa optimizations again.
        if self._num_variants == 1:
            self._reset_kappa_optimizations()

        for _ in range(self.num_attempts):
            try:
                variant_sequence = vsg.change_any_properties_sequence(
                    input_sequence,
                    target_FCR=target_FCR,
                    target_NCPR=target_NCPR,
                    target_kappa=target_kappa,
                    target_hydropathy=target_hydropathy,
                    hydropathy_tolerance=self.hydropathy_tolerance,
                    kappa_tolerance=self.kappa_tolerance,
                    # if more than one variant was requested, use all of the sequences that get made.
                    return_all_sequences=self._num_variants > 1,
                    raise_if_kappa_fails=True
                )
            except GooseKappaFail:
                # stop trying if kappa optimization keeps failing.
                if self._count_failed_kappa_optimization():
                    return None
                continue
            if variant_sequence is None:
                continue
            self._kappa_optimization_worked = True
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None


    def change_dimensions(self,
                          input_sequence: str,
                          increase_or_decrease: str,
                          rg_or_re: str,
                          num_dim_attempts: int=5,
                          allowed_error = parameters.MAXIMUM_RG_RE_ERROR,
                          reduce_pos_charged: bool = False,
                          exclude_aas=None
                          ) -> str:
        """
        Generate a variant sequence by constraining radius of gyration (Rg) and end-to-end distance (Re).

        Parameters
        ----------
        sequence : str
            The input amino acid sequence to modify
        increase_or_decrease : {'increase', 'decrease'}
            Whether to increase or decrease the Rg
        rg_or_re : {'rg', 're'}
            Whether to optimize for radius of gyration (Rg) or radius of elongation (Re)
        allowed_error : float, optional
            If specified, the maximum allowed error for the generated Rg or Re compared to the original value
        reduce_pos_charged : bool, default=False
            Whether to reduce positively charged residues (K, R) in the sequence.
        exclude_aas : list, optional
            A list of amino acids to exclude from the optimization process.

        Returns
        -------
        str or list of str
        The generated variant(s) of the input sequence
        """ 
        if isinstance(rg_or_re, str):
            rg_or_re = rg_or_re.lower()
        else:
            raise ValueError("rg_or_re must be a string, either 'rg' or 're'.")
        
        if rg_or_re not in ['rg', 're']:
            raise ValueError("rg_or_re must be either 'rg' or 're'.")

        # iterate
        for _ in range(self.num_attempts):
            variant_sequence = vsg.change_dimensions_sequence(
                input_sequence,
                increase_or_decrease=increase_or_decrease,
                rg_or_re=rg_or_re,
                num_attempts=num_dim_attempts,
                allowed_error=allowed_error,
                reduce_pos_charged=reduce_pos_charged,
                exclude_aas=exclude_aas
            )
            if variant_sequence is None:
                continue
            
            disordered_sequence = self._check_disorder_and_return(input_sequence, variant_sequence)
            if disordered_sequence is not None:
                return disordered_sequence
        
        return None
