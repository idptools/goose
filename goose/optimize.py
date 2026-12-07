# before adding in the normalization recalcualton
"""
SequenceOptimizer rewrite. Trying to make it work better
for properties that have variable ranges of values. 
"""

import copy
import logging
import math
import random
import time
from collections import deque
from typing import Any, Dict, Generator, Iterable, List, Optional, Tuple, Union
import numpy as np
import sparrow
from tqdm.auto import tqdm

from goose.backend import optimizer_guidance
from goose.backend import optimizer_many_runs
from goose.backend import optimizer_properties
from goose.backend.fast_mutations import (
    cython_make_point_mutation as make_point_mutation,
    cython_make_multi_mutations as make_multi_mutations,
)
from goose.backend.fast_mutations import cython_shuffle_sequence as shuffle_sequence

from goose.backend.optimizer_properties import ProteinProperty
from goose.data import amino_acids

# The number of single mutations that are used to estimate how much one mutation changes each
# property. This is only done for properties that were added without a tolerance.
MUTANTS_FOR_PROPERTY_STEP = 50

# A change of a property between two sequences that is smaller than this fraction of the largest change
# is a rounding difference, not a change of the property. Two sequences with the same value of a
# property can get values that differ in the last digits, because the numbers are added up in another
# order (for example when a property is calculated for many sequences at once).
ROUNDING_ERROR_FRACTION = 1e-9

# The normalized error of a property when its raw error is as large as its scale (for example, when
# it is exactly at its tolerance). Normalized errors are multiples of this, so they do not depend
# on the units of the property. The value keeps them in the range that the adaptive scaling was
# made for (it is the same as the default high_error_threshold).
NORMALIZED_ERROR_AT_SCALE = 0.05

# When several sequences are made at the same time, a run that ended with the sequence of another
# run is made again with new random numbers. This is how often that is tried before it is an error.
ATTEMPTS_FOR_DIFFERENT_SEQUENCES = 3


# ==============================================================================
# UTILITY FUNCTIONS
# ==============================================================================

def build_random_sequence(target_length: int, *, rng=random) -> str:
    """Build a random amino acid sequence"""
    return ''.join(rng.choices(
        list(amino_acids.amino_acid_dat.keys()), 
        k=target_length
    ))


def build_diverse_initial_sequences(target_length: int, num_sequences: int = 5, *, rng=random) -> List[str]:
    """Build multiple diverse initial sequences to find the best starting point.
    
    Generates candidates until either ``num_sequences`` unique sequences exist
    or a hard cap of ``5*num_sequences`` attempts is reached. The result is
    de-duplicated but ordering of the first random seed is preserved.
    """
    base_aas = ['G', 'P', 'S', 'T', 'Q', 'N']
    biased_lists = [
        ['A', 'V', 'I', 'L', 'M'],
        ['F', 'W', 'Y'],
        ['D', 'E'],
        ['K', 'R'],
        ['D', 'E', 'K', 'R'],
        ['C'],
        ['H'],
        ['T', 'S', 'N', 'Q', 'P', 'G'],
        ['G', 'P'],
        ['A', 'V', 'I', 'L', 'M', 'E', 'D'],
        ['A', 'V', 'I', 'L', 'M', 'K', 'R'],
        ['F', 'W', 'Y', 'E', 'D'],
        ['F', 'W', 'Y', 'K', 'R'],
    ]
    seen: set = set()
    sequences: List[str] = []
    
    def _add(seq: str) -> None:
        if seq not in seen:
            seen.add(seq)
            sequences.append(seq)
    
    _add(build_random_sequence(target_length, rng=rng))
    max_attempts = max(num_sequences * 5, num_sequences + 10)
    attempts = 0
    while len(sequences) < num_sequences and attempts < max_attempts:
        if len(sequences) % 2 == 0:
            _add(build_random_sequence(target_length, rng=rng))
        else:
            disorder_aas = base_aas + rng.choice(biased_lists)
            _add(''.join(rng.choices(disorder_aas, k=target_length)))
        attempts += 1
    return sequences




# ==============================================================================
# SEQUENCE OPTIMIZER
# ==============================================================================

class SequenceOptimizer:
    """
    Sequence optimizer that combines the original version [which Jeff crushed] and an attempted rewrite
    that worked better but was over 2,000 lines of code and became unsustainable.
    """
    
    def __init__(
        self,
        target_length: int,
        max_iterations: int = 1000,
        verbose: bool = True, # progress bar and logging
        enable_adaptive_scaling: bool = True,
        enable_shuffling: bool = True,
        shuffle_frequency: int = 50,  # More frequent shuffling for diversity
        stagnation_threshold: int = 25,  # Detect and respond to stagnation sooner
        convergence_tolerance: float = 1e-4,  # Less strict convergence criterion
        convergence_window: int = 20,
        enable_early_convergence: bool = False,
        convergence_patience: int = 20,  # Reduced patience for faster adaptation
        # Error tolerance parameters
        error_tolerance: Optional[float] = 1e-6,  # Tolerance for properties added without their own tolerance
        enable_error_tolerance: bool = True,  # Enable error tolerance early stopping
        # Mutation parameters
        num_candidates: int = 5,  # Significantly more candidates for better exploration
        num_starting_candidates: int = 100,  # allow setting different number of starting candidates to explore more seq space.
        num_swap_candidates: int = 1,  # extra candidates per iteration that swap the residues at two positions
        enable_guided_candidates: bool = True,  # choose two candidates per iteration with a model of the properties
        min_mutations: int = 1,
        max_mutations: int = 15,  # Allow more aggressive mutations
        mutation_ratio: int = 10,  # More mutations per sequence (length/10 vs length/20)
        # Shuffling parameters
        global_shuffle_probability: float = 0.4,  # More global shuffling for diversity
        shuffle_window_size: int = 15,  # Larger shuffle windows
        # History tracking parameters
        improvement_history_size: int = 20,
        error_history_size: int = 50,
        # Adaptive scaling parameters
        min_trend_samples: int = 5,  # React faster to trends
        max_distance_factor: float = 3.0,  # Allow higher scaling for distant targets
        distance_offset: float = 0.2,  # Lower offset for more sensitive distance calculation
        stagnation_multiplier: float = 1.0,  # Stronger stagnation response
        low_contribution_threshold: float = 0.15,  # More sensitive to low contribution
        high_error_threshold: float = 0.05,  # Lower threshold for high error detection
        boost_factor: float = 2.0,  # Stronger boost for underperforming properties
        scale_momentum: float = 0.5,  # Less momentum for faster adaptation
        scale_learning_rate: float = 0.5,  # Faster learning
        min_scale: float = 0.1,
        max_scale: float = 8.0,  # Allow higher maximum scaling
        # Stagnation parameters
        stagnation_improvement_threshold: float = 0.005,  # More sensitive to stagnation
        improvement_trend_threshold: float = -0.0001,  # Relative trend above which a property counts as not improving
        stagnation_boost_factor: float = 2.0,  # Stronger boost when stagnant
        # --- Multi-objective behavior controls ---
        enforce_raw_monotonicity: bool = False,  # If True, candidates must not
                                                 # increase the unsatisfied raw
                                                 # error sum. Off by default to
                                                 # allow proper multi-objective
                                                 # trade-offs.
        raw_monotonicity_slack: float = 0.0,  # Allowed relative slack when
                                              # enforce_raw_monotonicity is True
                                              # (e.g. 0.05 = 5% leeway).
        scale_freeze_window: int = 0,  # If >0, after stagnation recovery freeze
                                       # adaptive scaling for this many
                                       # iterations so the boost can take
                                       # effect. 0 = use stagnation_threshold.
        max_norm_boost: float = 100.0,  # Cap on the recovery-only norm-boost
                                        # multiplier (separate from clipped
                                        # normalization_factors).
        norm_boost_decay: float = 0.95,  # Per-iteration decay applied to the
                                         # recovery norm-boost (1.0 = no decay).
        recompute_norm_on_emergency: bool = True,  # Blend new normalization
                                                   # factors after emergency
                                                   # diversity injection.
        seed: Optional[int] = None,  # Optional seed for the optimizer's local RNG.
        max_cache_size: int = 1000,  # Maximum sequences kept in the property
                                     # evaluation cache (oldest removed first). The
                                     # sequence-id map shares this bound.
        # --- Elite pool / population diversity (Round 5, #13) ---
        elite_pool_size: int = 1,  # K elite sequences kept as parents. Default
                                   # 1 reproduces single-best behavior. K>1
                                   # explores neighborhoods of multiple strong
                                   # seeds without adding evaluations.
        parent_selection: str = "weighted",  # "weighted" (rank-weighted),
                                              # "uniform", or "best" (always
                                              # use top of pool). Only matters
                                              # when elite_pool_size > 1.
        aa_fraction_ranges: Optional[Dict[Any, Union[float, Tuple[float, float], List[float]]]] = None,
        # Optional amino-acid fraction ranges. Keys may be single residues
        # (e.g. ``'A'``) or residue groups (e.g. ``('W', 'F', 'Y')`` or
        # ``'WFY'``). Values may be either a single target fraction (e.g.
        # ``0.10``) or an explicit ``(low, high)`` bound. When provided,
        # candidate generation (initial seeds, point mutations, and
        # multi-mutations) is constrained so each configured per-AA or
        # grouped fraction stays within the derived count bounds.
        # Residues not listed in a per-AA entry are implicitly bounded
        # ``(0.0, 1.0)``. Shuffling already preserves composition so it is
        # unaffected.
        fixed_positions: Optional[Union[Dict[int, str], Iterable[int]]] = None,
        # Optional positions that must never change during optimization.
        # See docs for more info with respect to indexing, etc. 0-indexed.
        debugging: bool = False,  # Enable extra logging for debugging
        update_interval: int = 1  # Update progress bar every N iterations
    ):
        """
        Initialize the improved optimizer.
        
        Parameters
        ----------
        target_length : int
            Target sequence length
        max_iterations : int
            Maximum optimization iterations
        verbose : bool
            Enable progress reporting
        enable_adaptive_scaling : bool
            Enable adaptive property scaling
        enable_shuffling : bool
            Enable sequence shuffling for diversity
        shuffle_frequency : int
            How often to shuffle (every N iterations) - DEFAULT: 50 for better diversity
        stagnation_threshold : int
            Iterations before considering property stagnant - DEFAULT: 25 for faster response
        convergence_tolerance : float
            Convergence criterion for early stopping - DEFAULT: 1e-4 (less strict than before)
        convergence_window : int
            Number of recent iterations to check for convergence
        enable_early_convergence : bool
            Enable early stopping when convergence is detected
        convergence_patience : int
            Number of iterations to wait after convergence before stopping - DEFAULT: 20
        error_tolerance : float, optional
            Tolerance for properties that were added without their own ``tolerance``.
            Optimization stops when every property is within its tolerance, and a property
            without its own tolerance has to have a raw error at or below this value.
            If None, those properties have to match their target exactly. This does not
            turn early stopping off (use ``enable_error_tolerance=False`` for that).
        enable_error_tolerance : bool
            Enable error tolerance early stopping - DEFAULT: True
        num_candidates : int
            Number of candidate sequences to generate per iteration - DEFAULT: 5 to keep things fast. 
            Must be at least 2 because the first candidate is always the current sequence.
        num_starting_candidates : int
            Number of diverse starting sequences to evaluate - DEFAULT: 100. The best of them is the
            sequence that optimization starts from. Most runs need fewer evaluations to optimize the
            sequence than it takes to evaluate 1000 starting sequences, so 100 is several times faster
            for them. A better start saves iterations on hard problems: in tests on 25 problems, 100
            starting sequences solved slightly fewer runs within 1000 iterations than 1000 starting
            sequences (1431 against 1453 of 1500), and as many with ``max_iterations=1180``, which is
            still fewer evaluations. Not used if a starting sequence is set with ``set_initial_sequence``.
        num_swap_candidates : int
            Number of candidate sequences per iteration that are made by swapping the residues at two
            positions - DEFAULT: 1. These are made in addition to ``num_candidates``. A swap does not
            change the composition of the sequence, so it changes properties that depend on the order
            of the residues (for example kappa, SCD, SHD or a linear profile) without changing properties
            that only depend on the composition (for example FCR, NCPR or hydrophobicity). In tests on
            25 problems, 1 solved more runs than 0 (1431 against 1323 of 1500) in fewer iterations. 2
            solved more of the hardest problems (1459 runs) and evaluated about 15% more sequences.
            Use 0 to not make these candidates. They are not made if ``aa_fraction_ranges`` fixes the
            composition completely, because every mutation is a swap then.
        enable_guided_candidates : bool
            Choose two of the candidates of an iteration with a model of the properties instead of at
            random - DEFAULT: True. The model is a linear fit of the value of each property against the
            number of each amino acid in the sequence, fitted to the sequences that were already
            evaluated in the run (no extra sequences are evaluated for it). It predicts how every
            substitution changes every property. One candidate gets a substitution that is predicted
            to bring the sequence closer to the targets, and one gets several. They take the place of
            one point mutation and one multi-mutation, so the number of candidates stays the same. The
            model only uses the numbers that the properties return, so it works for any property. A
            property that does not follow from the composition (for example kappa) is not predicted,
            and if no substitution is predicted to help, the two candidates are swaps of two positions.
            In tests on 29 problems this lowered the number of iterations for 21 of them (for most of
            those to between a half and a thirtieth) and raised it for none, and more runs reached
            their tolerances (1730 against 1671 of 1740). Two things to know about it. It adds 0.03 to
            0.15 ms to an iteration (more with more properties), so a run that uses all of its
            iterations with properties that are quick to calculate takes longer: about a quarter
            longer with four such properties, and between 4% and 48% longer in tests. If numba is
            installed, the substitutions are chosen with compiled code, which gives the same
            sequences and takes back a tenth to a half of that extra time. And a sequence
            needs fewer mutations to reach the targets, so it stays closer to the sequence that the
            run started from: the sequences of different runs use somewhat fewer different amino
            acids (14.9 against 16.0 on average in those tests), and runs that start from the same
            starting sequence are more alike. Use False to make every candidate at random. Not used
            if ``aa_fraction_ranges`` fixes the composition completely.
        min_mutations : int
            Minimum number of mutations for multi-mutation candidates
        max_mutations : int
            Maximum number of mutations for multi-mutation candidates - DEFAULT: 15
        mutation_ratio : int
            Sequence length divisor for calculating maximum mutations - DEFAULT: 10 for more mutations
        global_shuffle_probability : float
            Probability of performing global vs local shuffling - DEFAULT: 0.4 for more diversity
        shuffle_window_size : int
            Size of window for local shuffling - DEFAULT: 15 for larger shuffle regions
        improvement_history_size : int
            Number of recent improvements to track per property
        error_history_size : int
            Number of recent error values to store
        min_trend_samples : int
            Minimum samples required for trend calculation
        max_distance_factor : float
            Maximum scaling factor based on distance from target
        distance_offset : float
            Offset added to raw error for distance calculation
        stagnation_multiplier : float
            Multiplier for stagnation score in adaptive scaling
        low_contribution_threshold : float
            Threshold for identifying low-contributing properties
        high_error_threshold : float
            Threshold for identifying high-error properties
        boost_factor : float
            Factor to boost underperforming properties
        scale_momentum : float
            Momentum factor for scale smoothing (0-1)
        scale_learning_rate : float
            Learning rate for scale updates (0-1)
        min_scale : float
            Minimum allowed property scale
        max_scale : float
            Maximum allowed property scale
        stagnation_improvement_threshold : float
            Minimum improvement threshold to avoid stagnation detection. This is
            not used by the optimizer at the moment (stagnation is detected by
            counting iterations without an improvement, see ``stagnation_threshold``).
        improvement_trend_threshold : float
            Threshold for detecting property improvement trends. During stagnation
            recovery, a property whose relative error trend is at or above this value
            (not improving) can be boosted. The trend is the change of the error of the
            property per iteration since the optimizer last improved, relative to the
            error at that time - DEFAULT: -0.0001
        stagnation_boost_factor : float
            Factor to boost properties during stagnation recovery
        enforce_raw_monotonicity : bool
            If True, only accept candidate sequences whose unsatisfied raw-error
            sum does not exceed the current best (with optional slack). Off by
            default since it can prevent legitimate multi-objective trade-offs.
        raw_monotonicity_slack : float
            When enforce_raw_monotonicity is True, allow a fractional slack
            (e.g. 0.05 means up to 5%% worse raw error is acceptable).
        scale_freeze_window : int
            After stagnation recovery, freeze adaptive scaling updates for this
            many iterations so recovery boosts have time to take effect. 0
            falls back to ``stagnation_threshold``.
        max_norm_boost : float
            Maximum value for the recovery-only normalization boost multiplier.
        norm_boost_decay : float
            Per-iteration decay applied to recovery norm boosts (1.0 disables).
        recompute_norm_on_emergency : bool
            If True, blend recomputed normalization factors with the existing
            ones after a successful emergency diversity injection.
        seed : int, optional
            Seed for the optimizer's own random number generator, which is used for
            every random choice the optimizer makes (the global ``random`` and
            ``numpy.random`` generators are not seeded). If no seed is given, the
            global ``random`` generator is used instead. Two optimizers with
            the same ``seed`` and identical inputs will produce the same trajectory and
            output sequence (assuming external libraries used by properties
            also respect or ignore RNG state).
        max_cache_size : int
            Maximum number of sequences retained in the property-evaluation
            cache. Both the cache and the sequence-id map share this bound.
            When the cache is full, the sequences that were added first are
            removed first.
        elite_pool_size : int
            Number of elite sequences (ranked by the sum of the errors of the
            properties that are not within tolerance, on the scale of each
            property) kept as parents for mutation. Default 1
            reproduces the original single-best behavior. Larger pools
            divide the iterations between several parents, and the members of
            the pool tend to be within a few mutations of each other. In tests
            on 25 problems, pools of 3 and 5 made optimization slower, so 1 is
            recommended. No extra property evaluations
            are performed; the pool is updated from the candidates already
            evaluated each iteration.
        parent_selection : str
            Strategy for picking a parent from the elite pool when
            ``elite_pool_size > 1``: ``"weighted"`` (inverse-rank weighted),
            ``"uniform"`` (uniform random), or ``"best"`` (always top of
            pool). Ignored when ``elite_pool_size <= 1``.
        aa_fraction_ranges : dict, optional
            Mapping of amino-acid keys to either a single target fraction or
            ``(low, high)`` fractional bounds (each in ``[0, 1]``,
            inclusive). Keys may be:

            * a single-letter string -- per-AA target/bound, e.g.
              ``'A': 0.10`` or ``'A': (0.05, 0.15)``
            * a multi-letter string, tuple, set, or frozenset of single
              letters -- target/bound on the SUM of those AAs' fractions,
              e.g. ``('W', 'F', 'Y'): 0.05`` or
              ``'WFY': (0.05, 0.15)``.

            When provided, all generated candidates -- initial seeds, point
            mutations, multi-mutations, and emergency-injection seeds -- are
            constrained so each per-AA and per-group fraction stays in its
            configured range. Per-AA bounds for unlisted residues are
            unconstrained. Shuffling preserves composition and is unaffected.
            Bounds are enforced as integer counts derived from
            ``target_length``. A ``(low, high)`` range allows the counts
            that keep the fraction inside of the range. Scalar targets are
            treated as ``(value, value)`` before count conversion, so when
            ``value * target_length`` is non-integral they become the
            tightest feasible count window around that target (the same is
            done for a range that no count fits inside of).
        fixed_positions : dict or iterable of int, optional
            Sequence positions that must be held constant for the entire
            run. Two forms are accepted:

            * ``{index: residue}`` -- e.g. ``{0: 'M', 10: 'W', -1: 'K'}``.
              Fully self-contained: the residues are specified explicitly so
              no starting sequence is required. If a starting sequence *is*
              provided and disagrees at one of these indices, the mapping
              wins and the starting sequence is stamped accordingly.
            * an iterable of indices -- e.g. ``[0, 10, 24]`` or
              ``range(10, 21)``. The residues are taken from the sequence
              passed to :meth:`set_initial_sequence`, which therefore
              becomes required.

            Indices are 0-based and may be negative (counted from the end,
            so ``-1`` is the last residue). At least one position must
            remain free.

            Every candidate-producing path honors these positions: initial
            seed generation, point and multi mutations, shuffling,
            composition-preserving swaps, the normalization reference
            sequence, and emergency diversity injection. The optimizer
            therefore explores only the free positions, and the returned
            sequence is guaranteed to carry the fixed residues.

            Combines with ``aa_fraction_ranges``: the fixed residues count
            toward the configured composition bounds, and the combination is
            checked for feasibility up front.

            Note that enabling ``fixed_positions`` routes mutation through
            pure-Python primitives rather than the Cython ones, so runs are
            somewhat slower. Both honor ``seed``.
        debugging : bool
            Enable extra logging for debugging
        update_interval : int
            Update progress bar every N iterations
        """
        # Check values that would otherwise make the optimizer fail, or do nothing, during a run.
        if num_candidates < 2:
            raise ValueError(
                f"num_candidates must be at least 2, got {num_candidates}. The first candidate is always "
                f"the current sequence, so at least one more is needed to change the sequence."
            )
        if num_swap_candidates < 0:
            raise ValueError(
                f"num_swap_candidates can not be below 0, got {num_swap_candidates}. "
                f"Use 0 to not make candidates that swap the residues at two positions."
            )
        if shuffle_frequency < 1:
            raise ValueError(
                f"shuffle_frequency must be at least 1, got {shuffle_frequency}. "
                f"Use enable_shuffling=False to turn shuffling off."
            )
        if mutation_ratio < 1:
            raise ValueError(f"mutation_ratio must be at least 1, got {mutation_ratio}.")

        self.target_length = target_length
        self.max_iterations = max_iterations
        self.verbose = verbose
        self.enable_adaptive_scaling = enable_adaptive_scaling
        self.enable_shuffling = enable_shuffling
        self.shuffle_frequency = shuffle_frequency
        self.stagnation_threshold = stagnation_threshold
        self.convergence_tolerance = convergence_tolerance
        self.convergence_window = convergence_window
        self.enable_early_convergence = enable_early_convergence
        self.convergence_patience = convergence_patience
        
        # Error tolerance parameters
        self.error_tolerance = error_tolerance
        self.enable_error_tolerance = enable_error_tolerance
        
        # Mutation parameters
        self.num_candidates = num_candidates
        self.num_starting_candidates = num_starting_candidates
        self.num_swap_candidates = num_swap_candidates
        self.enable_guided_candidates = enable_guided_candidates
        self.min_mutations = min_mutations
        self.max_mutations = max_mutations
        self.mutation_ratio = mutation_ratio
        
        # Shuffling parameters
        self.global_shuffle_probability = global_shuffle_probability
        self.shuffle_window_size = shuffle_window_size
        
        # History tracking parameters
        self.improvement_history_size = improvement_history_size
        self.error_history_size = error_history_size
        
        # Adaptive scaling parameters
        self.min_trend_samples = min_trend_samples
        self.max_distance_factor = max_distance_factor
        self.distance_offset = distance_offset
        self.stagnation_multiplier = stagnation_multiplier
        self.low_contribution_threshold = low_contribution_threshold
        self.high_error_threshold = high_error_threshold
        self.boost_factor = boost_factor
        self.scale_momentum = scale_momentum
        self.scale_learning_rate = scale_learning_rate
        self.min_scale = min_scale
        self.max_scale = max_scale
        
        # Stagnation parameters
        self.stagnation_improvement_threshold = stagnation_improvement_threshold
        self.improvement_trend_threshold = improvement_trend_threshold
        self.stagnation_boost_factor = stagnation_boost_factor
        
        # Multi-objective behavior controls
        self.enforce_raw_monotonicity = enforce_raw_monotonicity
        self.raw_monotonicity_slack = raw_monotonicity_slack
        self.scale_freeze_window = scale_freeze_window
        self.max_norm_boost = max_norm_boost
        self.norm_boost_decay = norm_boost_decay
        self.recompute_norm_on_emergency = recompute_norm_on_emergency
        self.seed = seed
        self._rng = random if seed is None else random.Random(seed)
        
        # Cache size bound (#15/#24)
        self.max_cache_size = max(int(max_cache_size), 16)
        
        # Elite pool config (#13). Pool entries are (raw_error_unsatisfied,
        # weighted_error, sequence) tuples. The first field is the sort key
        # and is scale-invariant so adaptive scaling does not invalidate the
        # pool ordering.
        self.elite_pool_size = max(int(elite_pool_size), 1)
        if parent_selection not in ("weighted", "uniform", "best"):
            raise ValueError(
                f"parent_selection must be 'weighted', 'uniform', or 'best'; got {parent_selection!r}"
            )
        self.parent_selection = parent_selection
        self._elite_pool: List[Tuple[float, float, str]] = []
        # Iteration index up to which adaptive scaling is frozen.
        self._scale_freeze_until: int = -1
        # Per-property recovery-only normalization boost multipliers (decayed
        # back toward 1.0 every iteration so they fade once progress resumes).
        self.norm_boost_factors: Dict[str, float] = {}
        
        # Properties and state
        self.properties: List[ProteinProperty] = []
        self.property_scales: Dict[str, float] = {}
        self.property_improvements: Dict[str, deque] = {}
        self.best_error_history: deque = deque(maxlen=self.error_history_size)
        # Raw-error history (sum of raw_error over unsatisfied properties) is
        # used by stagnation/convergence checks because it is invariant to
        # changes in property_scales / normalization_factors during a run.
        self.best_raw_error_history: deque = deque(maxlen=self.error_history_size)
        
        # Normalization of the property errors, so that properties with different units can be compared.
        # The scale of a property is its tolerance, or how much one mutation changes it if it has no tolerance.
        self.initial_property_errors: Dict[str, float] = {}
        self.property_error_scales: Dict[str, float] = {}
        self.normalization_factors: Dict[str, float] = {}
        # Whether _calculate_initial_normalization has populated
        # normalization_factors yet. Reset whenever the property set or seed
        # changes so that run() can decide whether to (re)compute.
        self._normalization_initialized: bool = False
        # Whether the normalization factors were calculated by run() (and not set
        # some other way). Those are calculated again if run() is used again.
        self._normalization_from_run: bool = False
        # Whether run() was already used. If it is used again, everything that
        # changed during the previous run is reset first (see _reset_run_state).
        self._has_run: bool = False
        
        # Optimization state
        self.best_sequence: str = ""
        self.best_error: float = float('inf')
        self.iteration: int = 0
        self.convergence_counter: int = 0
        self.starting_sequence: str = None
        # Track consecutive stagnation recoveries without improvement.
        # Used to trigger emergency diversity injection.
        self._consecutive_stagnation_recoveries: int = 0
        # The raw error of each property when the optimizer last improved (or last
        # recovered from stagnation). Stagnation recovery compares the current errors
        # to these to find the properties that are not improving.
        self._stagnation_start_errors: Dict[str, float] = {}
        
        # Global-best tracking: the absolute best sequence seen during the
        # entire run. Meeting every stopping tolerance takes priority over
        # total weighted raw error, which breaks ties without adaptive scaling.
        self._global_best_sequence: Optional[str] = None
        self._global_best_raw_error: float = float('inf')
        self._global_best_rank: Tuple[bool, float] = (True, float('inf'))
        
        # Tabu set for sideways acceptance: prevents cycling when accepting
        # equal-error candidates during stagnation. Holds recently visited
        # sequences (bounded deque).
        self._sideways_tabu: deque = deque(maxlen=20)
        
        # Evaluation cache for performance optimization
        # Replace hash-based cache with ID-based cache
        self._raw_property_cache: Dict[int, Dict[str, Dict[str, Any]]] = {}
        self._sequence_id_map: Dict[str, int] = {}  # sequence -> unique ID
        self._next_sequence_id: int = 0
        self._cache_hits: int = 0
        self._cache_misses: int = 0
        
        # Current best sequence property info cache (updated when best_sequence changes)
        self._best_sequence_property_info: Optional[Dict[str, Dict[str, float]]] = None

        # The worker processes that calculate properties during a run with num_processes above 1
        # (see run and _calculate_raw_values). None when a run does not use worker processes.
        self._property_workers: Optional[optimizer_many_runs.PropertyWorkers] = None

        # The model of the properties that the guided candidates are chosen with (see
        # _guided_candidates). It is made by run(), and is None when guided candidates are not made.
        self._guided_model: Optional[optimizer_guidance.CompositionModel] = None
        # for every property, where the number that the model uses is found in the raw values of a sequence
        self._guided_value_keys: List[Tuple[str, str]] = []
        self._guided_tolerances: List[float] = []
        # the sequence that the candidates of this iteration were made from, with its numbers for the model
        self._guided_parent: Optional[Tuple[str, List[float]]] = None
        # the candidates of this iteration
        self._candidates_of_iteration: set = set()

        # debugging flag
        self.debugging = debugging

        self.update_interval = update_interval

        # store aa list for faster mutation functions (single source of truth:
        # the amino_acids data module)
        self.aa_list = list(amino_acids.amino_acid_dat.keys())
        # the position of each amino acid in aa_list
        self._aa_index: Dict[str, int] = {aa: i for i, aa in enumerate(self.aa_list)}
        self.aa_list_without: Dict[str, List[str]] = {}  # Cache filtered AA lists
        for aa in self.aa_list:
            self.aa_list_without[aa] = [x for x in self.aa_list if x != aa]

        # Per-AA fraction range constraints. When ``aa_fraction_ranges`` is
        # set we precompute integer count bounds (min_count, max_count) for
        # every AA in ``self.aa_list`` and any group (multi-AA) constraints,
        # so constrained mutation/initial generation can run in pure-Python
        # without recomputing on each call.
        self.aa_fraction_ranges = aa_fraction_ranges
        self._aa_count_bounds: Optional[Dict[str, Tuple[int, int]]] = None
        self._aa_group_bounds: Optional[List[Tuple[Tuple[str, ...], int, int]]] = None
        self._aa_to_group_indices: Dict[str, List[int]] = {aa: [] for aa in self.aa_list}
        if aa_fraction_ranges is not None:
            self._aa_count_bounds, self._aa_group_bounds = self._compute_aa_count_bounds(
                aa_fraction_ranges, self.target_length
            )
            for gi, (members, _gmin, _gmax) in enumerate(self._aa_group_bounds):
                for m in members:
                    self._aa_to_group_indices[m].append(gi)

        # Detect whether per-AA bounds are "tight" (min==max for all AAs).
        # When tight, standard constrained mutations cannot change composition
        # so we must rely on composition-preserving swap mutations instead.
        self._composition_fully_constrained: bool = False
        if self._aa_count_bounds is not None:
            self._composition_fully_constrained = all(
                lo == hi for lo, hi in self._aa_count_bounds.values()
            )

        # Fixed-position constraints. ``_fixed_map`` maps a 0-based index to
        # the residue that must occupy it; ``_free_indices`` is the ordered
        # list of positions mutation is allowed to touch. When the user gives
        # bare indices instead of a mapping we cannot resolve the residues
        # until a starting sequence exists, so resolution is deferred to
        # ``set_initial_sequence()`` / ``run()`` and flagged by
        # ``_fixed_needs_sequence``.
        self._fixed_positions_spec: Optional[Union[Dict[int, str], Iterable[int]]] = None
        self._fixed_map: Optional[Dict[int, str]] = None
        self._fixed_indices: frozenset = frozenset()
        self._free_indices: List[int] = []
        self._fixed_needs_sequence: bool = False
        # Assigned through the property setter below, which parses and
        # validates the spec (and does the same for post-construction
        # assignment, so `optimizer.fixed_positions = {...}` works too).
        self.fixed_positions = fixed_positions

        # track property names
        self._property_names: List[str] = []

        # Configure logging
        self._configure_logging()

    def _evict_cache_to_size(self) -> None:
        """Centralized eviction for both the sequence-id map and the
        raw property cache. Evicts oldest entries (the ones that were added
        first) until both are under the configured ``max_cache_size``.
        """
        target = self.max_cache_size
        # Evict from the id map first; cascade to the raw cache.
        while len(self._sequence_id_map) > target:
            oldest_seq = next(iter(self._sequence_id_map))
            old_id = self._sequence_id_map.pop(oldest_seq)
            self._raw_property_cache.pop(old_id, None)
        # If for any reason the cache still exceeds target (orphans), trim it.
        while len(self._raw_property_cache) > target:
            oldest_id = next(iter(self._raw_property_cache))
            del self._raw_property_cache[oldest_id]
    
    def _get_sequence_id(self, sequence: str) -> int:
        """
        Get or create a unique integer ID for a sequence.
        
        Uses a simple counter to assign IDs. Much faster than hashing
        because we only need to hash once per unique sequence seen.
        """
        # Check if we've seen this sequence before
        if sequence in self._sequence_id_map:
            return self._sequence_id_map[sequence]
        
        # Assign new ID
        seq_id = self._next_sequence_id
        self._next_sequence_id += 1
        self._sequence_id_map[sequence] = seq_id
        
        # Bound memory using the unified LRU helper.
        if len(self._sequence_id_map) > self.max_cache_size:
            self._evict_cache_to_size()
        
        return seq_id


    def set_initial_sequence(self, sequence: str) -> None:
        """Set the initial sequence for optimization.
        
        The sequence is validated and stored. Normalization factors are
        computed at the start of ``run()`` from the scale of each property
        (its tolerance, or how much a mutation of this sequence changes it).
        They do not depend on how close this sequence already is to each
        target, so a property that starts near its target is not over-protected.

        When ``fixed_positions`` was given as bare indices, the residues at
        those indices are read from this sequence. When it was given as a
        ``{index: residue}`` mapping, the mapping takes precedence and this
        sequence is stamped to match it.
        """
        if not isinstance(sequence, str) or any(aa not in self.aa_list_without for aa in sequence):
            raise ValueError('Initial sequence contains an invalid amino acid or is not a string.')
        if len(sequence) != self.target_length:
            raise ValueError(f"Initial sequence length {len(sequence)} does not match target length {self.target_length}")

        # An explicit mapping takes precedence, so stamp it in first. This
        # does not touch the fixed map itself, and it has to happen before
        # the composition check below so that check sees the sequence as it
        # will actually be used.
        if self._fixed_map and not self._fixed_needs_sequence:
            conflicts = {
                i: (sequence[i], aa)
                for i, aa in self._fixed_map.items()
                if sequence[i] != aa
            }
            if conflicts:
                stamped = self._apply_fixed(sequence)
                if self.verbose:
                    detail = ', '.join(
                        f"{i}: {have!r}->{want!r}"
                        for i, (have, want) in sorted(conflicts.items())[:5]
                    )
                    more = '' if len(conflicts) <= 5 else f" (+{len(conflicts) - 5} more)"
                    self.logger.warning(
                        f"Starting sequence disagreed with fixed_positions at "
                        f"{len(conflicts)} position(s); applying fixed_positions "
                        f"[{detail}{more}]."
                    )
                sequence = stamped

        # If per-AA fraction ranges are configured, the starting sequence
        # must satisfy them -- otherwise constrained mutation would be
        # unable to repair it without first violating bounds.
        if self._aa_count_bounds is not None:
            counts: Dict[str, int] = {}
            for c in sequence:
                counts[c] = counts.get(c, 0) + 1
            for aa, (lo, hi) in self._aa_count_bounds.items():
                c = counts.get(aa, 0)
                if c < lo or c > hi:
                    frac = c / len(sequence)
                    raise ValueError(
                        f"Starting sequence violates aa_fraction_ranges for {aa!r}: "
                        f"count={c} (fraction={frac:.3f}), required count in [{lo}, {hi}]."
                    )
            for members, gmin, gmax in (self._aa_group_bounds or []):
                gc = sum(counts.get(a, 0) for a in members)
                if gc < gmin or gc > gmax:
                    frac = gc / len(sequence)
                    raise ValueError(
                        f"Starting sequence violates aa_fraction_ranges group {members}: "
                        f"count={gc} (fraction={frac:.3f}), required count in [{gmin}, {gmax}]."
                    )

        # Resolve the index-only form last, from the now fully validated
        # sequence. Doing it here means a rejected sequence cannot leave the
        # fixed map resolved against residues we never accepted.
        if self._fixed_needs_sequence:
            self._set_fixed_map({i: sequence[i] for i in sorted(self._fixed_indices)})

        self.starting_sequence = sequence

        if self.debugging:
            self.logger.info(f"Initial sequence set (length={len(sequence)}). "
                           f"Normalization will be computed from diverse references at run time.")
    
    def _configure_logging(self) -> None:
        """Configure a per-instance logger.
        
        Avoids mutating the root logger (#23). When ``verbose`` is on we attach
        a stream handler with our compact format directly to ``self.logger``.
        """
        self.logger = logging.getLogger(f"{__name__}.SequenceOptimizer.{id(self)}")
        # Don't propagate to root so we don't double-print if root is also
        # configured by an embedding application.
        self.logger.propagate = False
        # Idempotent: clear any handlers we previously attached on this logger
        # in case the same instance reconfigures.
        for h in list(self.logger.handlers):
            self.logger.removeHandler(h)
        if self.verbose:
            handler = logging.StreamHandler()
            handler.setFormatter(logging.Formatter('%(message)s'))
            self.logger.addHandler(handler)
            self.logger.setLevel(logging.INFO)
        else:
            self.logger.addHandler(logging.NullHandler())
            self.logger.setLevel(logging.WARNING)
    
    def add_property(self, property_class: type, *args: Any, tolerance: float = 0.0, **kwargs: Any) -> None:
        """
        Add a property to optimize
        
        Parameters
        ----------
        property_class : type
            The property class to instantiate
        *args : Any
            Positional arguments for the property constructor
        tolerance : float, optional
            Error tolerance for this property, in the units of the property (an
            absolute error, not a percentage). If raw_error <= tolerance, 
            the property is considered satisfied and won't contribute to total error.
            The tolerance is also the scale that the error of this property is
            measured on when it is compared to other properties: being two
            tolerances away from the target counts the same for every property.
            A property without a tolerance uses how much one mutation typically
            changes it as its scale.
            Default: 0.0. NOTE: with the default ``tolerance=0.0``, a property
            is only considered "satisfied" when ``|raw_error| < 1e-8`` (a tiny
            numerical epsilon). For floating-point property values this is
            effectively unsatisfiable, so set a small positive tolerance for
            real-valued targets such as hydropathy or Rg.
        **kwargs : Any
            Keyword arguments for the property constructor

        Notes
        -----
        The same property class can be added more than once (unless the class sets
        ``multi_target = False``). For example, FCR can be added with
        ``constraint_type='minimum'`` and again with ``constraint_type='maximum'``
        to keep FCR in a range. Each additional property of the same class is
        tracked with a number added to its name (``FCR``, ``FCR_2``, ...).
        """
        prop = property_class(*args, **kwargs)
        
        # Safety net: if the user supplied ``weight=`` as a kwarg but the
        # subclass __init__ swallowed/ignored it (a common footgun in
        # ``CustomProperty`` subclasses that pass arguments positionally to
        # super().__init__), enforce the user-provided weight on the
        # instance. The ``weight`` setter in ``ProteinProperty`` validates the
        # value, so this is the same as if the constructor had honored it.
        if 'weight' in kwargs and getattr(prop, 'weight', 1.0) != kwargs['weight']:
            if self.verbose:
                self.logger.warning(
                    f"{property_class.__name__}.__init__ did not propagate weight="
                    f"{kwargs['weight']} to the instance (current weight={prop.weight}). "
                    f"Forcing weight={kwargs['weight']}. Check your subclass's "
                    f"super().__init__(...) call -- pass weight as a keyword argument."
                )
            prop.weight = kwargs['weight']
        
        # Set the per-property tolerance
        prop._tolerance = tolerance
        
        # Set sequence length hint for length-dependent calculations
        prop._set_sequence_length_hint(self.target_length)
        
        self.properties.append(prop)
        
        prop_name = prop.tracking_property_name
        if prop_name in self._property_names:
            if prop.multi_target==False:
                # this property can only be added once, so don't keep the one we just added.
                self.properties.pop()
                raise ValueError(f"Property {prop_name} already added.")
            else:
                # count number of properties with this name
                count = sum(1 for p in self.properties if prop_name in p.__class__.__name__)
                # add a number to the name
                prop_name = f"{prop_name}_{count}"
                prop.tracking_property_name = prop_name
        self._property_names.append(prop_name)
        self.property_scales[prop_name] = 1.0
        self.property_improvements[prop_name] = deque(maxlen=self.improvement_history_size)
        
        # Clear cache when new properties are added since cached values may not include the new property
        self._clear_evaluation_cache()
        # the model of the properties of a previous run does not have the new property (run() makes a new one)
        self._guided_model = None
        # Adding a property invalidates any previously computed normalization.
        self._normalization_initialized = False
        
        if self.verbose:
            tolerance_info = f", tolerance: ±{tolerance}" if tolerance > 0 else ""
            target_description = (f"{prop.constraint_type} profile" if prop.calculate_as_linear_profile
                                  else str(prop.target_value))
            self.logger.info(f"Added property: {prop_name} (target: {target_description}, weight: {prop.weight}{tolerance_info})")
    
    def _assemble_property_info(self, cached_raw_values: Dict[str, Dict[str, Any]]) -> Tuple[float, Dict[str, Dict[str, float]]]:
        """
        Assemble property info from cached raw values with current scaling/normalization.
        Extracted to avoid code duplication between single and batch evaluation.
        """
        property_info = {}
        weighted_errors = []
        # Bind frequently-accessed dicts/methods to locals to avoid repeated
        # attribute lookups in the per-property loop (#25). The previous
        # implementation rebuilt two intermediate dicts per call.
        norm_factors = self.normalization_factors
        scales = self.property_scales
        norm_boosts = self.norm_boost_factors
        
        for prop, prop_name in zip(self.properties, self._property_names):
            
            raw_data = cached_raw_values[prop.tracking_property_name]
            raw_value = raw_data['raw_value']
            raw_error = raw_data['raw_error']
            tolerance = raw_data['tolerance']
            
            within_tolerance = (tolerance == 0.0 and np.abs(raw_error) < 1e-8) or (raw_error <= tolerance)
            
            normalization_factor = norm_factors.get(prop_name, 1.0)
            # Apply optional recovery-only boost on top of the clipped
            # normalization factor (lets repeated stagnation recovery escalate
            # beyond the [0.1, 10.0] clip without polluting the base value).
            boost = norm_boosts.get(prop_name, 1.0)
            effective_norm = normalization_factor * boost
            normalized_error = raw_error * effective_norm
            
            scale = scales.get(prop_name, 1.0)
            weighted_error = normalized_error * prop.weight * scale
            
            effective_weighted_error = 0.0 if within_tolerance else weighted_error
            
            property_info[prop.tracking_property_name] = {
                'raw_value': raw_value,
                'target_value': raw_data['target_value'],
                'raw_error': raw_error,
                'normalized_error': normalized_error,
                'normalization_factor': normalization_factor,
                'norm_boost': boost,
                'effective_normalization': effective_norm,
                'weighted_error': weighted_error,
                'effective_weighted_error': effective_weighted_error,
                'scale': scale,
                'tolerance': tolerance,
                'within_tolerance': within_tolerance,
                'constraint_type': prop.constraint_type,
                'weight': prop.weight,
                'calculate_as_linear_profile': prop.calculate_as_linear_profile,
            }
            
            weighted_errors.append(effective_weighted_error)
        
        total_error = sum(weighted_errors)
        return total_error, property_info

    def _evaluate_sequence(self, sequence: Union[str, List[str]], use_cache: bool = True,
                           precalculated: Optional[List[Dict[str, Dict[str, Any]]]] = None) -> Union[Tuple[float, Dict[str, Dict[str, float]]], List[Tuple[float, Dict[str, Dict[str, float]]]]]:
        """
        Evaluate sequence(s) and return error and property info.

        ``precalculated`` is only used for a list of sequences (see _evaluate_sequences_batch).
        """
        if isinstance(sequence, list):
            return self._evaluate_sequences_batch(sequence, use_cache=use_cache, precalculated=precalculated)
        
        raw_cache_key = self._get_sequence_id(sequence)
        
        if use_cache and raw_cache_key in self._raw_property_cache:
            cached_raw_values = self._raw_property_cache[raw_cache_key]
            self._cache_hits += 1
        else:
            protein = sparrow.Protein(sequence)
            cached_raw_values = {}
            
            for prop in self.properties:
                prop_name = prop.tracking_property_name
                if prop.calculate_in_batch:
                    # the same calculation as for a list of sequences, so that the values of a
                    # sequence do not depend on whether it was evaluated alone or in a list.
                    raw_value, raw_error = prop.calculate_batch([protein])[0]
                else:
                    raw_value, raw_error = prop.calculate(protein)
                cached_raw_values[prop_name] = {
                    'raw_value': raw_value,
                    'raw_error': raw_error,
                    'target_value': prop.target_value,
                    'tolerance': getattr(prop, '_tolerance', 0.0)
                }
            
            if use_cache:
                self._raw_property_cache[raw_cache_key] = cached_raw_values
                if len(self._raw_property_cache) > self.max_cache_size:
                    self._evict_cache_to_size()
            
            self._cache_misses += 1
        
        # Use shared assembly function
        return self._assemble_property_info(cached_raw_values)

    def _evaluate_sequences_batch(self, sequences: List[str], use_cache: bool = True,
                                  precalculated: Optional[List[Dict[str, Dict[str, Any]]]] = None) -> List[Tuple[float, Dict[str, Dict[str, float]]]]:
        """
        Evaluate multiple sequences in batch for improved performance.

        ``precalculated`` is used when several sequences are made at the same time (see run).
        It holds the raw values of the sequences that are not in the cache, in the order of
        _uncached_sequences, so that they are not calculated here.
        """
        if not sequences:
            return []
        
        sequence_ids = [self._get_sequence_id(seq) for seq in sequences]
        
        # ... existing cache lookup code ...
        cached_results = {}
        uncached_sequences = []
        uncached_indices = []

        for i, seq_id in enumerate(sequence_ids):
            if use_cache and seq_id in self._raw_property_cache:
                cached_results[i] = self._raw_property_cache[seq_id]
                self._cache_hits += 1
            else:
                uncached_sequences.append(sequences[i])
                uncached_indices.append(i)
                self._cache_misses += 1
        
        # the raw values of the sequences that are not in the cache
        uncached_raw_values = {}
        if uncached_sequences:
            if precalculated is None:
                precalculated = self._calculate_raw_values(uncached_sequences)
            elif len(precalculated) != len(uncached_sequences):
                raise RuntimeError(f"Got the values of {len(precalculated)} sequences for {len(uncached_sequences)} sequences that are not in the cache.")
            uncached_raw_values = dict(zip(uncached_indices, precalculated))

            if use_cache:
                for i, seq_idx in enumerate(uncached_indices):
                    seq_id = sequence_ids[seq_idx]
                    self._raw_property_cache[seq_id] = uncached_raw_values[seq_idx]
                if len(self._raw_property_cache) > self.max_cache_size:
                    self._evict_cache_to_size()
                # the sequences that were calculated are used for the model that the guided candidates are chosen with
                if self._guided_model is not None:
                    self._queue_for_guided_model(
                        uncached_sequences, [uncached_raw_values[seq_idx] for seq_idx in uncached_indices]
                    )

        results = []
        for i in range(len(sequences)):
            if i in cached_results:
                cached_raw_values = cached_results[i]
            else:
                cached_raw_values = uncached_raw_values[i]
            
            total_error, property_info = self._assemble_property_info(cached_raw_values)
            results.append((total_error, property_info))
        
        return results
    
    def _uncached_sequences(self, sequences: List[str]) -> List[str]:
        """
        The sequences that _evaluate_sequences_batch would calculate, because they are not
        in the cache (in the same order, and more than once if a sequence is there more than once).
        """
        sequence_ids = [self._get_sequence_id(seq) for seq in sequences]
        return [seq for seq, seq_id in zip(sequences, sequence_ids) if seq_id not in self._raw_property_cache]

    def _calculate_raw_values(self, sequences: List[str]) -> List[Dict[str, Dict[str, Any]]]:
        """
        Calculate every property for each sequence, without using the cache.

        Parameters
        ----------
        sequences : list of str
            The sequences

        Returns
        -------
        list of dict
            For each sequence, the raw value, raw error, target value and tolerance of
            every property (by its tracking name), as they are kept in the evaluation cache
        """
        proteins = [sparrow.Protein(seq) for seq in sequences]
        results_of_properties = [None] * len(self.properties)
        # The worker processes of a run (see run) can calculate the properties that are calculated
        # one sequence at a time. They get the sequences first, so that they calculate while this
        # process calculates the other properties.
        workers = self._property_workers
        sent_to_workers = workers is not None and workers.send(sequences)
        for index, prop in enumerate(self.properties):
            if prop.calculate_in_batch:
                results_of_properties[index] = prop.calculate_batch(proteins)
            elif workers is None:
                results_of_properties[index] = [prop.calculate(protein) for protein in proteins]
        if workers is not None:
            one_at_a_time = [index for index, prop in enumerate(self.properties) if not prop.calculate_in_batch]
            if sent_to_workers:
                results_of_workers = workers.receive()
            else:
                # the worker processes do not calculate this step (they are not ready, or would not make it faster)
                results_of_workers = workers.calculate_here([self.properties[index] for index in one_at_a_time], proteins)
            for index, property_results in zip(one_at_a_time, results_of_workers):
                results_of_properties[index] = property_results

        raw_values = [{} for _ in sequences]
        for prop, property_results in zip(self.properties, results_of_properties):
            prop_name = prop.tracking_property_name
            target_value = prop.target_value
            tolerance = getattr(prop, '_tolerance', 0.0)
            for sequence_values, (raw_value, raw_error) in zip(raw_values, property_results):
                sequence_values[prop_name] = {
                    'raw_value': raw_value,
                    'raw_error': raw_error,
                    'target_value': target_value,
                    'tolerance': tolerance
                }
        return raw_values

    def _get_best_sequence_property_info(self) -> Dict[str, Dict[str, float]]:
        """
        Get property info for the current best sequence (cached).
        Now caches by sequence ID to avoid re-evaluation.

        The info is assembled again after the scales or the normalization changed.
        ``best_error`` is updated at the same time, because it is the weighted error
        of the same sequence and depends on the same scales.
        """
        # Get sequence ID (consistent for same sequence content)
        current_seq_id = self._get_sequence_id(self.best_sequence)
        
        # Check if we've already cached info for this sequence
        if (self._best_sequence_property_info is not None and 
            hasattr(self, '_best_sequence_property_info_cache_id') and
            self._best_sequence_property_info_cache_id == current_seq_id):
            return self._best_sequence_property_info
        
        # Evaluate and cache
        self.best_error, self._best_sequence_property_info = self._evaluate_sequence(self.best_sequence)
        self._best_sequence_property_info_cache_id = current_seq_id
        return self._best_sequence_property_info

    def _update_best_sequence(self, new_sequence: str, new_error: float) -> None:
        """Update the best sequence and invalidate cached property info.
        
        Also updates the global-best checkpoint, prioritizing solutions that
        meet every stopping tolerance, then lower total weighted raw error.
        This ensures that ALL code paths (normal acceptance, relaxed
        acceptance, emergency injection, etc.) are captured by the checkpoint.
        """
        self.best_sequence = new_sequence
        self.best_error = new_error
        # Invalidate cached property info
        self._best_sequence_property_info = None
        if hasattr(self, '_best_sequence_property_info_cache_id'):
            delattr(self, '_best_sequence_property_info_cache_id')
        
        # Cached values make this inexpensive for a just-evaluated sequence.
        # Skip before run() initializes its checkpoint.
        if self._global_best_sequence is not None:
            _, prop_info = self._evaluate_sequence(new_sequence)
            self._record_global_best(new_sequence, prop_info)
    
    def _estimate_mutation_steps(self, sequence: str) -> Dict[str, float]:
        """
        Estimate how much a single mutation changes each property.

        The sequence is mutated at one position MUTANTS_FOR_PROPERTY_STEP times, using the same
        kind of mutation that is used during optimization. The step of a property is the median
        change over the mutants that changed the property (rounding differences are not changes).

        Parameters
        ----------
        sequence : str
            The sequence to mutate

        Returns
        -------
        dict
            The step of each property (by its tracking name). The step is 0.0 for a
            property that none of the mutations changed.
        """
        if self._composition_fully_constrained:
            mutants = [self._swap_positions_mutation(sequence, 1) for _ in range(MUTANTS_FOR_PROPERTY_STEP)]
        elif self._aa_count_bounds is not None:
            mutants = [self._constrained_point_mutation(sequence) for _ in range(MUTANTS_FOR_PROPERTY_STEP)]
        elif self._fixed_map:
            mutants = [self._fixed_point_mutation(sequence) for _ in range(MUTANTS_FOR_PROPERTY_STEP)]
        else:
            mutants = [make_point_mutation(sequence, seed=self._rng.getrandbits(64)) for _ in range(MUTANTS_FOR_PROPERTY_STEP)]

        _, sequence_info = self._evaluate_sequence(sequence)
        mutant_results = self._evaluate_sequence(mutants)
        steps = {}
        for prop_name in self._property_names:
            changes = []
            for _, mutant_info in mutant_results:
                # the value of a linear profile is its mean, which can stay the same when the profile changes.
                change = max(abs(mutant_info[prop_name]['raw_value'] - sequence_info[prop_name]['raw_value']),
                             abs(mutant_info[prop_name]['raw_error'] - sequence_info[prop_name]['raw_error']))
                if change > 0:
                    changes.append(change)
            # A mutation that does not change a property can still change the last digits of its
            # value (see ROUNDING_ERROR_FRACTION). Without this, the step of a property that most
            # mutations do not change would be the size of a rounding difference.
            if changes:
                largest_change = max(changes)
                changes = [change for change in changes if change > largest_change * ROUNDING_ERROR_FRACTION]
            steps[prop_name] = float(np.median(changes)) if changes else 0.0
        return steps

    def _calculate_property_error_scales(self, sequence: str) -> Dict[str, float]:
        """
        Calculate the scale of the error of each property, which is what its raw error
        is divided by so that properties with different units can be compared.

        The scale of a property is its tolerance. A property that was added without a
        tolerance uses how much one mutation of the sequence typically changes it (see
        _estimate_mutation_steps). If no mutation changed the property, how far the
        sequence is from the target of the property is used.

        Parameters
        ----------
        sequence : str
            The sequence that is mutated to estimate the scale of properties without a tolerance

        Returns
        -------
        dict
            The scale of each property (by its tracking name)
        """
        # mutation steps are only needed for properties without a tolerance
        if any(getattr(prop, '_tolerance', 0.0) <= 0 for prop in self.properties):
            mutation_steps = self._estimate_mutation_steps(sequence)
            _, sequence_info = self._evaluate_sequence(sequence)
        else:
            mutation_steps = {}
            sequence_info = {}

        scales = {}
        for prop in self.properties:
            prop_name = prop.tracking_property_name
            scale = getattr(prop, '_tolerance', 0.0)
            if scale <= 0:
                scale = mutation_steps.get(prop_name, 0.0)
            if scale <= 0:
                # no mutation changed the property (use small minimum to avoid division by zero)
                scale = max(sequence_info[prop_name]['raw_error'], 1e-6)
            scales[prop_name] = scale
        return scales

    @staticmethod
    def _normalization_factors_from_scales(scales: Dict[str, float]) -> Dict[str, float]:
        """
        Calculate the normalization factor of each property from the scales of the properties.

        The normalized error of a property (its raw error multiplied by its factor) is
        NORMALIZED_ERROR_AT_SCALE when the raw error is as large as the scale of the
        property. Properties with a larger scale get smaller factors (scaled down), and
        properties with a smaller scale get larger factors. The factor of a property only
        depends on its own scale, so it does not change if another property is measured
        in different units.
        """
        return {prop_name: NORMALIZED_ERROR_AT_SCALE / scale for prop_name, scale in scales.items()}

    def _calculate_initial_normalization(self, initial_sequence: str) -> None:
        """
        Calculate the normalization factors that let properties with different units be compared.

        Every property is given a scale (see _calculate_property_error_scales), and its
        error is divided by that scale. The factors do not depend on how far the initial
        sequence is from each target, so a property that happens to start close to its
        target does not get a large factor.
        """
        protein = sparrow.Protein(initial_sequence)
        initial_errors = []
        
        # Calculate initial errors for all properties
        for prop in self.properties:
            prop_name = prop.tracking_property_name
            raw_value, raw_error = prop.calculate(protein)
            
            # Store initial error (use small minimum to avoid division by zero)
            initial_error = max(raw_error, 1e-6)
            self.initial_property_errors[prop_name] = initial_error
            initial_errors.append(initial_error)
        
        # Calculate normalization factors
        if len(initial_errors) > 1:
            self.property_error_scales = self._calculate_property_error_scales(initial_sequence)
            normalization_factors = self._normalization_factors_from_scales(self.property_error_scales)
            
            for prop in self.properties:
                prop_name = prop.tracking_property_name
                normalization_factor = normalization_factors[prop_name]
                
                self.normalization_factors[prop_name] = normalization_factor
                
                if self.debugging:
                    self.logger.info(f"  {prop_name}: initial_error={self.initial_property_errors[prop_name]:.4f}, "
                                   f"scale={self.property_error_scales[prop_name]:.4g}, norm_factor={normalization_factor:.3f}")
        else:
            # Single property - no normalization needed
            for prop in self.properties:
                prop_name = prop.tracking_property_name
                self.normalization_factors[prop_name] = 1.0
        
        self._normalization_initialized = True

    def _blend_normalization_with_current_sequence(self, blend: float = 0.5) -> None:
        """Recompute normalization on the current best_sequence and blend it
        with the existing factors.
        
        Used after emergency diversity injection so that normalization adapts
        to the new sequence regime (#12). The scale of a property with a
        tolerance does not depend on the sequence, so only the factors of
        properties without a tolerance can change.
        
        Parameters
        ----------
        blend : float
            Weight on the freshly computed factors. ``new = blend*fresh + (1-blend)*old``.
        """
        if len(self.properties) <= 1:
            return
        fresh_factors = self._normalization_factors_from_scales(
            self._calculate_property_error_scales(self.best_sequence))
        for prop in self.properties:
            name = prop.tracking_property_name
            old_factor = self.normalization_factors.get(name, 1.0)
            self.normalization_factors[name] = float(blend * fresh_factors[name] + (1.0 - blend) * old_factor)
        # Invalidate any cached weighted property info since normalization changed.
        self._best_sequence_property_info = None
        if hasattr(self, '_best_sequence_property_info_cache_id'):
            delattr(self, '_best_sequence_property_info_cache_id')
        # The checkpoint was ranked with the old factors, so rank it again with the
        # new ones. Otherwise it could not be compared to the sequences that come next.
        if self._global_best_sequence is not None:
            _, global_best_info = self._evaluate_sequence(self._global_best_sequence)
            self._global_best_rank = self._checkpoint_rank(global_best_info)
            self._global_best_raw_error = self._global_best_rank[1]
        if self.debugging:
            self.logger.info(
                "   🔁 Blended normalization with new emergency seed: "
                + ", ".join(f"{n}={self.normalization_factors[n]:.3f}" for n in fresh_factors)
            )
    
    def _update_property_scaling(self, property_info: Dict[str, Dict[str, float]]) -> None:
        """Update adaptive scaling based on property performance"""
        if not self.enable_adaptive_scaling or len(self.properties) <= 1:
            return
        # Honor recovery freeze: skip updates while a stagnation-recovery boost
        # is meant to be in effect (#8).
        if self.iteration < self._scale_freeze_until:
            return
        
        # Calculate relative error contributions using effective_weighted_error so
        # already-satisfied properties (within tolerance) do not deflate the
        # contribution share of unsatisfied properties.
        total_error = sum(
            info.get('effective_weighted_error', info['weighted_error'])
            for info in property_info.values()
        )
        if total_error <= 0:
            return
        
        for prop_name, info in property_info.items():
            # Track improvement history using normalized errors for fair comparison
            self.property_improvements[prop_name].append(info['normalized_error'])
            
            # Calculate stagnation score
            improvements = list(self.property_improvements[prop_name])
            if len(improvements) >= self.min_trend_samples:
                # Closed-form least-squares slope (avoids np.polyfit's SVD
                # call in the per-iteration hot path; ~10-50x faster for
                # short windows).
                _y = np.asarray(improvements, dtype=float)
                _n = _y.shape[0]
                _x = np.arange(_n, dtype=float)
                _xm = (_n - 1) * 0.5
                _ym = float(_y.mean())
                _dx = _x - _xm
                _denom = float((_dx * _dx).sum())
                recent_trend = float((_dx * (_y - _ym)).sum()) / _denom if _denom > 0 else 0.0
                # Normalize slope by the window's mean magnitude so properties
                # at very different scales are comparable (#10).
                window_mean = max(abs(_ym), 1e-8)
                relative_trend = recent_trend / window_mean
                # A positive slope means that the error is going up. A property that is
                # improving (negative slope) does not get a higher scale.
                stagnation_score = max(0, relative_trend)
            else:
                stagnation_score = 1.0
            
            # Calculate relative contribution (effective error so satisfied props
            # contribute 0 and unsatisfied props share the full denominator)
            contribution = info.get('effective_weighted_error', info['weighted_error']) / total_error
            
            # Simple adaptive scaling formula
            current_scale = self.property_scales[prop_name]
            
            # Boost properties that are:
            # 1. Far from target (high normalized error)
            # 2. Stagnant (not improving)
            # 3. Contributing little to total error despite high normalized error
            
            # Use normalized error for fair comparison across property types
            distance_factor = min(self.max_distance_factor, info['normalized_error'] + self.distance_offset)
            stagnation_factor = 1.0 + stagnation_score * self.stagnation_multiplier
            
            # If property has low contribution but high normalized error, boost it
            if contribution < self.low_contribution_threshold and info['normalized_error'] > self.high_error_threshold:
                boost_factor = self.boost_factor
            else:
                boost_factor = 1.0
            
            # Calculate new scale with momentum (smooth changes)
            target_scale = distance_factor * stagnation_factor * boost_factor
            new_scale = self.scale_momentum * current_scale + self.scale_learning_rate * target_scale
            
            # Apply bounds
            self.property_scales[prop_name] = np.clip(new_scale, self.min_scale, self.max_scale)

        # Scaling changed -> any cached property info for the current best
        # sequence is now stale (weighted_error / scale fields). Invalidate so
        # the next consumer (stagnation recovery, progress display) recomputes.
        self._best_sequence_property_info = None
        if hasattr(self, '_best_sequence_property_info_cache_id'):
            delattr(self, '_best_sequence_property_info_cache_id')

    # ------------------------------------------------------------------
    # Elite pool helpers (#13)
    # ------------------------------------------------------------------
    @staticmethod
    def _weighted_raw_sum(property_info: Dict[str, Dict[str, Any]],
                          unsatisfied_only: bool = True) -> float:
        """Sum of ``raw_error * weight`` across properties.
        
        This is used wherever we need a scale-invariant priority signal that
        still respects user-provided ``weight`` values. ``raw_error`` is
        independent of the adaptive ``property_scales`` and
        ``normalization_factors`` (so it is stable across a run), but
        weighting by ``prop.weight`` ensures user priorities drive seed
        selection, elite-pool ranking, and stagnation contribution math
        instead of being silently averaged away.
        """
        if unsatisfied_only:
            return sum(
                info['raw_error'] * info.get('weight', 1.0)
                for info in property_info.values()
                if not info.get('within_tolerance', False)
            )
        return sum(
            info['raw_error'] * info.get('weight', 1.0)
            for info in property_info.values()
        )

    def _weighted_scaled_sum(self, property_info: Dict[str, Dict[str, Any]],
                             unsatisfied_only: bool = True) -> float:
        """Sum of ``raw_error * weight`` across properties, with every raw error on the scale of its property.

        The raw errors of properties with different units (FCR, SCD, radius of gyration, ...)
        can not be added up as they are, because the property with the largest numbers would
        decide the sum. Each raw error is multiplied by the normalization factor of its
        property first (see _calculate_initial_normalization). The current factors are used,
        not the ones in ``property_info``, so the sums of sequences that were evaluated at
        different times can be compared. The adaptive ``property_scales`` are not used.
        """
        factors = self.normalization_factors
        if unsatisfied_only:
            return sum(
                info['raw_error'] * info.get('weight', 1.0) * factors.get(prop_name, 1.0)
                for prop_name, info in property_info.items()
                if not info.get('within_tolerance', False)
            )
        return sum(
            info['raw_error'] * info.get('weight', 1.0) * factors.get(prop_name, 1.0)
            for prop_name, info in property_info.items()
        )

    def _candidate_closest_to_targets_by_rank(self, results: List[Tuple[float, Dict[str, Dict[str, Any]]]]) -> int:
        """
        Find the sequence that is closest to the targets without adding up the errors of
        different properties, which can not be done before the properties have a scale.

        The sequences are ranked by their raw error for each property (0 for the lowest
        error), and the sequence with the lowest sum of ranks is chosen. A rank does not
        depend on the units of the property.

        Parameters
        ----------
        results : list of tuples
            The (weighted error, property info) of each sequence, as returned by _evaluate_sequence

        Returns
        -------
        int
            The index of the sequence that was chosen
        """
        if len(results) == 1:
            return 0
        rank_sums = [0] * len(results)
        for prop_name in self._property_names:
            order = sorted(range(len(results)), key=lambda i: results[i][1][prop_name]['raw_error'])
            for rank, i in enumerate(order):
                rank_sums[i] += rank
        return min(range(len(results)), key=lambda i: rank_sums[i])

    def _checkpoint_rank(self, property_info: Dict[str, Dict[str, Any]]) -> Tuple[bool, float]:
        """Prefer meeting all tolerances, then minimize total weighted error (on the scale of each property)."""
        return (
            not self._all_properties_within_tolerance(property_info),
            self._weighted_scaled_sum(property_info, unsatisfied_only=False),
        )

    def _record_global_best(self, sequence: str, property_info: Dict[str, Dict[str, Any]]) -> None:
        rank = self._checkpoint_rank(property_info)
        if self._global_best_sequence is None or rank < self._global_best_rank:
            self._global_best_sequence = sequence
            self._global_best_rank = rank
            self._global_best_raw_error = rank[1]

    def _maybe_add_to_pool(self, sequence: str, raw_unsat: float, weighted: float) -> None:
        """Insert a sequence into the elite pool if it qualifies.
        
        The pool is ranked ascending by ``raw_unsat`` (sum of raw_error over
        unsatisfied properties). This metric is scale-invariant so the pool
        ordering does not become stale when adaptive scaling updates.
        Duplicates are skipped. O(K) per call, K small.
        """
        if self.elite_pool_size <= 1:
            return
        # Skip if the sequence is already present.
        for _, _, s in self._elite_pool:
            if s == sequence:
                return
        if len(self._elite_pool) < self.elite_pool_size:
            self._elite_pool.append((raw_unsat, weighted, sequence))
            self._elite_pool.sort(key=lambda x: x[0])
            return
        # Replace the worst entry if this candidate beats it.
        if raw_unsat < self._elite_pool[-1][0]:
            self._elite_pool[-1] = (raw_unsat, weighted, sequence)
            self._elite_pool.sort(key=lambda x: x[0])
    
    def _select_parent_from_pool(self) -> str:
        """Pick a parent sequence for the next round of mutations.
        
        Always falls back to ``self.best_sequence`` if the pool is empty or
        ``elite_pool_size <= 1`` (the default), preserving the original
        single-best mutation strategy.
        """
        if self.elite_pool_size <= 1 or not self._elite_pool:
            return self.best_sequence
        if self.parent_selection == "best":
            return self._elite_pool[0][2]
        if self.parent_selection == "uniform":
            return self._rng.choice(self._elite_pool)[2]
        # rank-weighted: 1, 1/2, 1/3, ... favors better seeds but still
        # samples weaker ones for diversity.
        n = len(self._elite_pool)
        weights = [1.0 / (i + 1) for i in range(n)]
        return self._rng.choices(
            [entry[2] for entry in self._elite_pool],
            weights=weights,
            k=1,
        )[0]

    # ------------------------------------------------------------------
    # Fixed-position constraints
    # ------------------------------------------------------------------

    @property
    def fixed_positions(self) -> Optional[Union[Dict[int, str], Iterable[int]]]:
        """The configured fixed-position specification, or None.

        Assigning re-parses and re-validates immediately, so setting this
        after construction behaves exactly like passing it to ``__init__``.
        Use :meth:`get_fixed_positions` to read back the resolved
        ``{index: residue}`` map.
        """
        return self._fixed_positions_spec

    @fixed_positions.setter
    def fixed_positions(
        self, value: Optional[Union[Dict[int, str], Iterable[int]]]
    ) -> None:
        # Snapshot so a rejected assignment leaves the optimizer exactly as
        # it was. Without this, catching the ValueError would leave the spec
        # pointing at an invalid value with no constraint actually enforced.
        previous = (
            self._fixed_positions_spec,
            self._fixed_map,
            self._fixed_indices,
            self._free_indices,
            self._fixed_needs_sequence,
            self.starting_sequence,
        )
        self._fixed_positions_spec = value
        self._fixed_map = None
        self._fixed_indices = frozenset()
        self._free_indices = []
        self._fixed_needs_sequence = False
        if value is None:
            return
        try:
            self._parse_fixed_positions(value)
            if self.starting_sequence is not None:
                if self._fixed_needs_sequence:
                    # Resolve the index-only form right away rather than
                    # waiting for run().
                    self._resolve_fixed_positions()
                else:
                    # Re-run the starting-sequence path so an explicit mapping
                    # is stamped in now and the result is re-checked against
                    # aa_fraction_ranges, rather than silently breaking those
                    # bounds when run() stamps it later.
                    self.set_initial_sequence(self.starting_sequence)
        except Exception:
            (
                self._fixed_positions_spec,
                self._fixed_map,
                self._fixed_indices,
                self._free_indices,
                self._fixed_needs_sequence,
                self.starting_sequence,
            ) = previous
            raise

    def _normalize_fixed_index(self, index: Any) -> int:
        """Validate one fixed-position index and resolve negatives.

        Negative indices are Python-style (``-1`` is the last residue).
        """
        if isinstance(index, bool) or not isinstance(index, (int, np.integer)):
            raise ValueError(
                f"fixed_positions index {index!r} must be an integer, "
                f"got {type(index).__name__}."
            )
        idx = int(index)
        if idx < 0:
            idx += self.target_length
        if not (0 <= idx < self.target_length):
            raise ValueError(
                f"fixed_positions index {index!r} is out of range for a "
                f"sequence of length {self.target_length} "
                f"(valid: 0..{self.target_length - 1}, or -1..-{self.target_length})."
            )
        return idx

    def _parse_fixed_positions(
        self, fixed_positions: Union[Dict[int, str], Iterable[int]]
    ) -> None:
        """Parse ``fixed_positions`` into internal state.

        A ``{index: residue}`` mapping is fully resolvable here. A bare
        iterable of indices needs a starting sequence to supply the residues,
        so it only records the index set and sets
        ``_fixed_needs_sequence``.
        """
        if isinstance(fixed_positions, dict):
            resolved: Dict[int, str] = {}
            for raw_index, residue in fixed_positions.items():
                idx = self._normalize_fixed_index(raw_index)
                if not isinstance(residue, str) or len(residue) != 1:
                    raise ValueError(
                        f"fixed_positions[{raw_index!r}]={residue!r} must be a "
                        f"single-letter amino acid string."
                    )
                aa = residue.upper()
                if aa not in self.aa_list:
                    raise ValueError(
                        f"fixed_positions[{raw_index!r}]={residue!r} is not a valid "
                        f"amino acid; must be one of {sorted(self.aa_list)}."
                    )
                if idx in resolved and resolved[idx] != aa:
                    raise ValueError(
                        f"fixed_positions specifies conflicting residues for "
                        f"position {idx} ({resolved[idx]!r} and {aa!r}); this "
                        f"usually means a negative index collided with a "
                        f"positive one."
                    )
                resolved[idx] = aa
            if not resolved:
                raise ValueError("fixed_positions is empty; pass None to disable it.")
            self._fixed_needs_sequence = False
            self._set_fixed_map(resolved)
            return

        # Iterable-of-indices form.
        try:
            raw_indices = list(fixed_positions)
        except TypeError:
            raise ValueError(
                f"fixed_positions must be a dict of {{index: residue}} or an "
                f"iterable of integer indices, got {type(fixed_positions).__name__}."
            ) from None
        if not raw_indices:
            raise ValueError("fixed_positions is empty; pass None to disable it.")
        if any(isinstance(i, str) for i in raw_indices):
            raise ValueError(
                "fixed_positions given as an iterable must contain integer "
                "indices. To pin specific residues without a starting "
                "sequence, use the mapping form, e.g. {0: 'M', 10: 'W'}."
            )
        indices = {self._normalize_fixed_index(i) for i in raw_indices}
        if len(indices) >= self.target_length:
            raise ValueError(
                f"fixed_positions pins all {self.target_length} positions; at "
                f"least one position must remain free to optimize."
            )
        self._fixed_indices = frozenset(indices)
        self._free_indices = [
            i for i in range(self.target_length) if i not in self._fixed_indices
        ]
        self._fixed_needs_sequence = True

    def _set_fixed_map(self, fixed_map: Dict[int, str]) -> None:
        """Install a resolved index->residue map and derive dependent state."""
        if len(fixed_map) >= self.target_length:
            raise ValueError(
                f"fixed_positions pins all {self.target_length} positions; at "
                f"least one position must remain free to optimize."
            )
        # The mapping form validates residues while parsing, but the
        # index-only form reads them straight out of the starting sequence,
        # which may hold non-standard or lowercase characters. Reject those
        # here with a clear message rather than letting them propagate into
        # generated sequences (or surface as a bare KeyError downstream).
        valid = set(self.aa_list)
        invalid = {i: aa for i, aa in fixed_map.items() if aa not in valid}
        if invalid:
            detail = ', '.join(f"{i}: {aa!r}" for i, aa in sorted(invalid.items()))
            raise ValueError(
                f"fixed_positions resolved to invalid amino acid(s) at "
                f"[{detail}]. Fixed positions must hold standard uppercase "
                f"amino acids ({''.join(sorted(valid))}); check the residues "
                f"at those indices in the starting sequence."
            )
        # Build and validate into locals, committing only once everything
        # passes, so a rejected map cannot leave the optimizer half-updated.
        new_map = dict(fixed_map)
        new_indices = frozenset(new_map)
        new_free = [i for i in range(self.target_length) if i not in new_indices]
        self._validate_fixed_against_aa_bounds(new_map, new_free)
        self._fixed_map = new_map
        self._fixed_indices = new_indices
        self._free_indices = new_free

    def _resolve_fixed_positions(self) -> None:
        """Resolve deferred (index-only) fixed positions from the starting sequence.

        Idempotent, and safe to call when ``fixed_positions`` was never set.
        Re-resolves on every call for the index-only form so that a second
        ``set_initial_sequence()`` picks up the new residues.
        """
        if self.fixed_positions is None or not self._fixed_needs_sequence:
            return
        if self.starting_sequence is None:
            raise ValueError(
                "fixed_positions was given as an iterable of indices, which "
                "takes its residues from the starting sequence, but no "
                "starting sequence was set. Either call "
                "set_initial_sequence(...) before run(), or specify residues "
                "explicitly with the mapping form, e.g. "
                "fixed_positions={0: 'M', 10: 'W'}."
            )
        self._set_fixed_map(
            {i: self.starting_sequence[i] for i in sorted(self._fixed_indices)}
        )

    def _validate_fixed_against_aa_bounds(
        self, fixed_map: Dict[int, str], free_indices: List[int]
    ) -> None:
        """Check fixed residues against ``aa_fraction_ranges``, if configured.

        Fixed residues occupy real sequence positions, so they count toward
        every composition bound. This catches the cases where the two
        constraints cannot be satisfied simultaneously, up front rather than
        as a silent failure to converge.

        Takes the candidate map/free list as arguments rather than reading
        ``self`` so it can be called before those are committed.
        """
        if self._aa_count_bounds is None or fixed_map is None:
            return
        per_aa = self._aa_count_bounds
        fixed_counts: Dict[str, int] = {aa: 0 for aa in self.aa_list}
        for aa in fixed_map.values():
            fixed_counts[aa] += 1
        n_free = len(free_indices)

        # A fixed residue can push an AA past its maximum on its own.
        for aa, (lo, hi) in per_aa.items():
            if fixed_counts[aa] > hi:
                raise ValueError(
                    f"fixed_positions conflicts with aa_fraction_ranges: "
                    f"{fixed_counts[aa]} fixed position(s) hold {aa!r} but its "
                    f"maximum allowed count is {hi}."
                )

        # The free positions must still be able to satisfy every AA minimum.
        required_extra = sum(
            max(0, lo - fixed_counts[aa]) for aa, (lo, _hi) in per_aa.items()
        )
        if required_extra > n_free:
            raise ValueError(
                f"fixed_positions conflicts with aa_fraction_ranges: the "
                f"minimum counts still unmet by the fixed residues require "
                f"{required_extra} free position(s), but only {n_free} "
                f"position(s) are free."
            )

        for members, gmin, gmax in (self._aa_group_bounds or []):
            group_fixed = sum(fixed_counts[a] for a in members)
            if group_fixed > gmax:
                raise ValueError(
                    f"fixed_positions conflicts with aa_fraction_ranges group "
                    f"{members}: {group_fixed} fixed position(s) hold members of "
                    f"this group but its maximum allowed count is {gmax}."
                )
            headroom = sum(max(0, per_aa[a][1] - fixed_counts[a]) for a in members)
            max_reachable = group_fixed + min(n_free, headroom)
            if max_reachable < gmin:
                raise ValueError(
                    f"fixed_positions conflicts with aa_fraction_ranges group "
                    f"{members}: the group minimum count is {gmin} but at most "
                    f"{max_reachable} can be reached given the fixed residues "
                    f"and {n_free} free position(s)."
                )
        if self._aa_group_bounds:
            self._solve_group_counts(self.target_length, fixed_counts)

    def _apply_fixed(self, sequence: str) -> str:
        """Stamp the fixed residues onto an externally generated sequence.

        Used for sequences produced by generators that are unaware of the
        constraint (diverse initial seeds, normalization references,
        emergency-injection seeds).

        Do not use this to stamp a *newly generated* sequence when
        ``aa_fraction_ranges`` is also set -- stamping would silently break
        the composition bounds. Those paths build fixed-aware sequences
        natively via ``_build_constrained_random_sequence`` instead. Calling
        it on ``starting_sequence`` is always safe: that sequence is already
        reconciled with the fixed map by ``set_initial_sequence``, so the
        call is a no-op there.
        """
        if not self._fixed_map:
            return sequence
        seq_list = list(sequence)
        for idx, aa in self._fixed_map.items():
            seq_list[idx] = aa
        return ''.join(seq_list)

    def get_fixed_positions(self) -> Optional[Dict[int, str]]:
        """Return the resolved ``{index: residue}`` map, or None if unset.

        Returns None when ``fixed_positions`` was not configured. When it was
        given as bare indices, the map is only available after a starting
        sequence has been set.
        """
        if self._fixed_map is None:
            return None
        return dict(self._fixed_map)

    def _fixed_point_mutation(self, sequence: str) -> str:
        """Single point mutation restricted to non-fixed positions."""
        return self._fixed_multi_mutations(sequence, 1)

    def _fixed_multi_mutations(self, sequence: str, n: int) -> str:
        """Apply ``n`` point mutations, never touching a fixed position.

        Mirrors the semantics of the Cython mutators (distinct positions,
        each mutation actually changes the residue) but samples only from
        ``_free_indices``. Uses Python's ``random`` so it honors ``seed``.
        """
        free = self._free_indices
        if n <= 0 or not free:
            return sequence
        n = min(n, len(free))
        seq_list = list(sequence)
        for pos in self._rng.sample(free, n):
            old_aa = seq_list[pos]
            choices = self.aa_list_without.get(old_aa, self.aa_list)
            if choices:
                seq_list[pos] = self._rng.choice(choices)
        return ''.join(seq_list)

    def _fixed_aware_shuffle(self, sequence: str) -> str:
        """Shuffle only the free positions, leaving fixed residues in place.

        Composition-preserving over the free positions, mirroring
        ``cython_shuffle_sequence``: a global shuffle with probability
        ``global_shuffle_probability``, otherwise a windowed shuffle. The
        window is taken in free-position space so it stays local among the
        residues that are actually allowed to move.
        """
        free = self._free_indices
        if len(free) < 2:
            return sequence
        seq_list = list(sequence)
        free_chars = [seq_list[i] for i in free]
        n_free = len(free_chars)
        window = self.shuffle_window_size
        if self._rng.random() < self.global_shuffle_probability or n_free <= window:
            self._rng.shuffle(free_chars)
        else:
            start = self._rng.randrange(n_free - window + 1)
            block = free_chars[start:start + window]
            self._rng.shuffle(block)
            free_chars[start:start + window] = block
        for pos, char in zip(free, free_chars):
            seq_list[pos] = char
        return ''.join(seq_list)

    # ------------------------------------------------------------------
    # AA fraction-range constraints
    # ------------------------------------------------------------------

    def _compute_aa_count_bounds(
        self,
        aa_fraction_ranges: Dict[Any, Union[float, Tuple[float, float], List[float]]],
        target_length: int,
    ) -> Tuple[Dict[str, Tuple[int, int]], List[Tuple[Tuple[str, ...], int, int]]]:
        """Validate ``aa_fraction_ranges`` and convert to integer count bounds.
        
        Keys may be:
          * a single-letter string (per-AA target/bound), e.g.
            ``'A': 0.10`` or ``'A': (0.05, 0.15)``
          * a multi-letter string, tuple, frozenset, or set of single letters
            (group target/bound on the SUM of those AAs), e.g.
            ``('W','F','Y'): 0.05`` or ``'WFY': (0.05, 0.15)``.
        
        AAs not constrained per-letter get ``(0, target_length)``. For a
        ``(low, high)`` range, min counts are ``ceil(low*L)`` and max counts
        are ``floor(high*L)``, so the fraction stays inside of the range.
        Scalar targets are treated as ``(value, value)`` before integer
        conversion. If no count is inside of the range (as for a scalar target
        that is not a whole number of residues), the tightest feasible count
        window around it is used: ``floor(low*L)`` to ``ceil(high*L)``. Raises
        if the per-AA totals or any group is structurally infeasible.
        
        Returns
        -------
        (per_aa_bounds, group_bounds) where ``group_bounds`` is a list of
        ``(members_tuple, min_count, max_count)``.
        """
        per_aa: Dict[str, Tuple[int, int]] = {}
        group_bounds: List[Tuple[Tuple[str, ...], int, int]] = []
        L = int(target_length)
        valid = set(self.aa_list)
        for key, rng in aa_fraction_ranges.items():
            # Resolve key to an ordered tuple of AAs.
            if isinstance(key, str):
                members = tuple(key)
            elif isinstance(key, (tuple, list, set, frozenset)):
                members = tuple(key)
            else:
                raise ValueError(
                    f"aa_fraction_ranges key {key!r} must be a string, tuple, "
                    f"list, set, or frozenset of single-letter amino acids."
                )
            if not members:
                raise ValueError(f"aa_fraction_ranges key {key!r} is empty.")
            for m in members:
                if m not in valid:
                    raise ValueError(
                        f"aa_fraction_ranges key {key!r} contains invalid "
                        f"amino acid {m!r}; must be one of {sorted(valid)}"
                    )
            if len(set(members)) != len(members):
                raise ValueError(
                    f"aa_fraction_ranges key {key!r} contains duplicate amino acids."
                )
            if isinstance(rng, (int, float, np.integer, np.floating)) and not isinstance(rng, bool):
                low = high = float(rng)
            elif isinstance(rng, (tuple, list)) and len(rng) == 1:
                low = high = float(rng[0])
            elif isinstance(rng, (tuple, list)) and len(rng) == 2:
                low, high = float(rng[0]), float(rng[1])
            else:
                raise ValueError(
                    f"aa_fraction_ranges[{key!r}] must be either a single fraction "
                    f"or a (low, high) pair, got {rng!r}"
                )
            if not (0.0 <= low <= high <= 1.0):
                raise ValueError(
                    f"aa_fraction_ranges[{key!r}]=({low}, {high}) must satisfy "
                    f"0 <= low <= high <= 1"
                )
            # Convert the fractions to numbers of residues. The products are rounded to 9
            # decimal places first so that floating point error does not change the counts
            # (0.07 * 100 is 7.000000000000001, which would give a maximum count of 8).
            low_count = round(low * L, 9)
            high_count = round(high * L, 9)
            # Use the counts that keep the fraction inside of the range.
            min_count = int(math.ceil(low_count))
            max_count = min(int(math.floor(high_count)), L)
            if min_count > max_count:
                # No count is inside of the range. This is always the case for a single
                # target fraction that is not a whole number of residues. Use the
                # tightest count window around the range.
                min_count = int(math.floor(low_count))
                max_count = min(int(math.ceil(high_count)), L)
            if len(members) == 1:
                aa = members[0]
                if aa in per_aa:
                    raise ValueError(
                        f"aa_fraction_ranges has duplicate per-AA entry for {aa!r}"
                    )
                per_aa[aa] = (min_count, max_count)
            else:
                group_bounds.append((members, min_count, max_count))
        for aa in self.aa_list:
            if aa not in per_aa:
                per_aa[aa] = (0, L)
        # Per-AA feasibility.
        total_min = sum(b[0] for b in per_aa.values())
        total_max = sum(b[1] for b in per_aa.values())
        if total_min > L:
            raise ValueError(
                f"aa_fraction_ranges infeasible: sum of minimum counts "
                f"({total_min}) exceeds target_length ({L})."
            )
        if total_max < L:
            raise ValueError(
                f"aa_fraction_ranges infeasible: sum of maximum counts "
                f"({total_max}) is less than target_length ({L})."
            )
        # Group feasibility against per-AA caps/floors.
        for members, gmin, gmax in group_bounds:
            max_from_members = sum(per_aa[a][1] for a in members)
            min_from_members = sum(per_aa[a][0] for a in members)
            if gmin > max_from_members:
                raise ValueError(
                    f"aa_fraction_ranges group {members} infeasible: group min "
                    f"count {gmin} exceeds the sum of member per-AA maximums "
                    f"({max_from_members})."
                )
            if gmax < min_from_members:
                raise ValueError(
                    f"aa_fraction_ranges group {members} infeasible: group max "
                    f"count {gmax} is less than the sum of member per-AA "
                    f"minimums ({min_from_members})."
                )
            if gmin > L:
                raise ValueError(
                    f"aa_fraction_ranges group {members} infeasible: group min "
                    f"count {gmin} exceeds target_length ({L})."
                )
        return per_aa, group_bounds

    def _solve_group_counts(self, length: int, fixed_counts: Dict[str, int]) -> Dict[str, int]:
        """Find a jointly feasible integer composition when greedy filling stalls."""
        from scipy.optimize import Bounds, LinearConstraint, milp

        aa_bounds = self._aa_count_bounds
        lower = [max(aa_bounds[aa][0], fixed_counts.get(aa, 0)) for aa in self.aa_list]
        upper = [aa_bounds[aa][1] for aa in self.aa_list]
        groups = self._aa_group_bounds
        rows = [[1] * len(self.aa_list)]
        rows.extend([int(aa in members) for aa in self.aa_list] for members, _, _ in groups)
        group_min = [length] + [lo for _, lo, _ in groups]
        group_max = [length] + [hi for _, _, hi in groups]

        result = milp(
            np.zeros(len(self.aa_list)), integrality=np.ones(len(self.aa_list)),
            bounds=Bounds(lower, upper), constraints=LinearConstraint(rows, group_min, group_max),
        )
        if result.status == 2:
            raise ValueError('aa_fraction_ranges and fixed_positions have no jointly feasible composition.')
        if not result.success:
            raise RuntimeError(f'Could not solve the amino-acid composition constraints: {result.message}')
        counts = {aa: round(value) for aa, value in zip(self.aa_list, result.x)}
        if (sum(counts.values()) != length
                or any(not lo <= counts[aa] <= hi for aa, lo, hi in zip(self.aa_list, lower, upper))
                or any(not lo <= sum(counts[aa] for aa in members) <= hi for members, lo, hi in groups)):
            raise RuntimeError('The composition solver returned a sequence that violates the count bounds.')
        return counts

    def _build_constrained_random_sequence(self, target_length: int) -> str:
        """Build a random sequence whose AA counts respect both per-AA and
        group bounds in ``_aa_count_bounds`` / ``_aa_group_bounds``.

        When ``fixed_positions`` is also configured, the fixed residues are
        seeded into the counts (so they count toward the bounds) and placed
        at their required indices; only the free positions receive the
        randomly drawn remainder.
        """
        per_aa = self._aa_count_bounds
        groups = self._aa_group_bounds or []
        aa_to_groups = self._aa_to_group_indices
        fixed_map = self._fixed_map
        fixed_counts: Optional[Dict[str, int]] = None
        if fixed_map:
            fixed_counts = {aa: 0 for aa in self.aa_list}
            for aa in fixed_map.values():
                fixed_counts[aa] += 1
            # Start each AA at the larger of its floor and what the fixed
            # positions already commit to. Feasibility of this was checked in
            # _validate_fixed_against_aa_bounds.
            counts = {aa: max(per_aa[aa][0], fixed_counts[aa]) for aa in self.aa_list}
        else:
            counts = {aa: per_aa[aa][0] for aa in self.aa_list}
        group_counts = [sum(counts[a] for a in members) for members, _gmin, _gmax in groups]
        remainder = target_length - sum(counts.values())
        aa_pool = list(self.aa_list)
        while remainder > 0:
            # First satisfy any group still below its minimum -- only members
            # of those groups can take this slot.
            underfill = [
                gi for gi, (_m, gmin, _gmax) in enumerate(groups)
                if group_counts[gi] < gmin
            ]
            if underfill:
                gi = self._rng.choice(underfill)
                members = groups[gi][0]
                pool = list(members)
                self._rng.shuffle(pool)
            else:
                self._rng.shuffle(aa_pool)
                pool = aa_pool
            chosen = None
            for aa in pool:
                if counts[aa] >= per_aa[aa][1]:
                    continue
                # Reject if any containing group is already at its max.
                bad = False
                for gi in aa_to_groups[aa]:
                    if group_counts[gi] >= groups[gi][2]:
                        bad = True
                        break
                if bad:
                    continue
                chosen = aa
                break
            if chosen is None:
                break
            counts[chosen] += 1
            for gi in aa_to_groups[chosen]:
                group_counts[gi] += 1
            remainder -= 1

        # Overlapping groups can consume each other's available positions. A
        # full-length greedy result may still miss a group minimum.
        if remainder or any(count < lo for count, (_, lo, _) in zip(group_counts, groups)):
            counts = self._solve_group_counts(target_length, fixed_counts or {})

        if fixed_map:
            # Only the surplus over what the fixed positions already provide
            # gets scattered across the free positions.
            free_chars: List[str] = []
            for aa, c in counts.items():
                extra = c - fixed_counts[aa]
                if extra > 0:
                    free_chars.extend([aa] * extra)
            if len(free_chars) != len(self._free_indices):
                raise RuntimeError(
                    f"Failed to build a constrained sequence honoring "
                    f"fixed_positions: produced {len(free_chars)} residue(s) for "
                    f"{len(self._free_indices)} free position(s). Check that "
                    f"aa_fraction_ranges and fixed_positions are jointly "
                    f"satisfiable."
                )
            self._rng.shuffle(free_chars)
            seq_list: List[str] = [''] * target_length
            for idx, aa in fixed_map.items():
                seq_list[idx] = aa
            for pos, char in zip(self._free_indices, free_chars):
                seq_list[pos] = char
            return ''.join(seq_list)

        chars: List[str] = []
        for aa, c in counts.items():
            if c:
                chars.extend([aa] * c)
        self._rng.shuffle(chars)
        return ''.join(chars)

    def _constrained_point_mutation(self, sequence: str) -> str:
        """Single point mutation that keeps every AA fraction in range."""
        return self._constrained_multi_mutations(sequence, 1)

    def _constrained_multi_mutations(self, sequence: str, n: int) -> str:
        """Apply up to ``n`` point mutations while respecting per-AA and
        group bounds.
        
        Maintains running ``counts`` and per-AA position lists so each
        mutation is O(20 * G) where G is the number of group constraints.
        If at any point no legal swap exists, returns the partially-mutated
        sequence.

        When ``fixed_positions`` is configured, fixed residues still count
        toward the composition bounds (they are part of the sequence) but
        are excluded from the per-AA position lists, so they are never
        selected as a mutation site.
        """
        if n <= 0:
            return sequence
        per_aa = self._aa_count_bounds
        groups = self._aa_group_bounds or []
        aa_to_groups = self._aa_to_group_indices
        aa_list = self.aa_list
        seq_list = list(sequence)
        counts: Dict[str, int] = {aa: 0 for aa in aa_list}
        aa_positions: Dict[str, List[int]] = {aa: [] for aa in aa_list}
        # counts covers every position; aa_positions only the mutable ones.
        for i, c in enumerate(seq_list):
            counts[c] = counts.get(c, 0) + 1
        if self._fixed_map:
            for i in self._free_indices:
                aa_positions.setdefault(seq_list[i], []).append(i)
        else:
            for i, c in enumerate(seq_list):
                aa_positions.setdefault(c, []).append(i)
        group_counts = [sum(counts[a] for a in members) for members, _gmin, _gmax in groups]

        def _pair_legal(old_aa: str, new_aa: str) -> bool:
            old_g = aa_to_groups[old_aa]
            new_g = aa_to_groups[new_aa]
            if not old_g and not new_g:
                return True
            old_set = set(old_g)
            new_set = set(new_g)
            for gi in old_set | new_set:
                delta = (1 if gi in new_set else 0) - (1 if gi in old_set else 0)
                if delta == 0:
                    continue
                gc = group_counts[gi] + delta
                gmin = groups[gi][1]
                gmax = groups[gi][2]
                if gc < gmin or gc > gmax:
                    return False
            return True

        for _ in range(n):
            # Per-AA-feasible donors. Group-level legality is checked per pair.
            removable = [
                aa for aa in aa_list
                if counts[aa] > per_aa[aa][0] and aa_positions[aa]
            ]
            if not removable:
                break
            chosen_pair: Optional[Tuple[str, str]] = None
            while removable:
                # Choose the residue to replace in proportion to how many positions have
                # it, so that every position that can be mutated is as likely to be chosen
                # as any other (as it is without constraints). Choosing between residues
                # with equal chance would mutate a position that has a rare residue much
                # more often than a position that has a common one.
                old_aa = self._rng.choices(removable, weights=[len(aa_positions[aa]) for aa in removable])[0]
                # Per-AA-feasible acceptors.
                acceptors = [
                    a for a in aa_list
                    if a != old_aa and counts[a] < per_aa[a][1]
                    and _pair_legal(old_aa, a)
                ]
                if acceptors:
                    chosen_pair = (old_aa, self._rng.choice(acceptors))
                    break
                # nothing can replace this residue, so choose between the other residues
                removable.remove(old_aa)
            if chosen_pair is None:
                break
            old_aa, new_aa = chosen_pair
            positions = aa_positions[old_aa]
            idx = self._rng.randrange(len(positions))
            pos = positions[idx]
            # O(1) removal: swap-pop.
            positions[idx] = positions[-1]
            positions.pop()
            seq_list[pos] = new_aa
            counts[old_aa] -= 1
            counts[new_aa] += 1
            aa_positions[new_aa].append(pos)
            # Update group counts incrementally.
            old_set = set(aa_to_groups[old_aa])
            new_set = set(aa_to_groups[new_aa])
            for gi in old_set - new_set:
                group_counts[gi] -= 1
            for gi in new_set - old_set:
                group_counts[gi] += 1
        return ''.join(seq_list)

    def _swap_positions_mutation(self, sequence: str, n: int) -> str:
        """Composition-preserving mutation: swap positions of different AAs.

        Picks ``n`` random pairs of positions whose amino acids differ and
        exchanges them.  All amino-acid counts remain unchanged, so this
        is always legal regardless of how tight the ``aa_fraction_ranges``
        bounds are.

        When ``fixed_positions`` is configured, both ends of every swap are
        drawn from the free positions, so fixed residues never move.

        Parameters
        ----------
        sequence : str
            Input amino-acid sequence.
        n : int
            Number of position swaps to perform.

        Returns
        -------
        str
            Mutated sequence with the same composition.
        """
        if n <= 0:
            return sequence
        seq_list = list(sequence)
        seq_len = len(seq_list)
        if seq_len < 2:
            return sequence

        # Draw swap endpoints from the mutable positions only.
        swappable = self._free_indices if self._fixed_map else None
        n_swappable = len(swappable) if swappable is not None else seq_len
        if n_swappable < 2:
            return sequence

        for _ in range(n):
            # Pick a random first position.
            i = swappable[self._rng.randrange(n_swappable)] if swappable is not None else self._rng.randrange(seq_len)
            # Find a second position with a different AA (up to 10 attempts
            # to keep this O(1) average-case).
            for _ in range(10):
                j = swappable[self._rng.randrange(n_swappable)] if swappable is not None else self._rng.randrange(seq_len)
                if seq_list[i] != seq_list[j]:
                    seq_list[i], seq_list[j] = seq_list[j], seq_list[i]
                    break
        return ''.join(seq_list)

    def _generate_candidates(self, sequence: str, iteration: int, stagnation_counter: int = 0) -> List[str]:
        """Generate candidate sequences with improved diversity.
        
        When ``stagnation_counter`` is provided (passed from the main loop),
        the multi-mutation size distribution adapts to favor larger mutations
        as stagnation deepens. This widens the search radius without changing
        acceptance criteria, so it cannot degrade convergence.

        The first ``num_candidates`` candidates are the current sequence, point
        mutations, multi-mutations and (on shuffle iterations) shuffled sequences.
        They are followed by ``num_swap_candidates`` candidates that swap the
        residues at two positions.

        With ``enable_guided_candidates``, one of the point mutations and one of the
        multi-mutations are chosen with the model of the properties instead of at
        random (see _guided_candidates), once enough sequences were evaluated.
        """
        # Guard against mutating while fixed positions are still unresolved
        # (index-only form, no starting sequence yet). run() resolves before
        # it gets here, but a direct call would otherwise silently produce
        # candidates that violate the constraint.
        if self._fixed_needs_sequence and self._fixed_map is None:
            self._resolve_fixed_positions()

        candidates = []

        # Always include current sequence
        candidates.append(sequence)
        
        # Calculate how many candidates for each type
        remaining = self.num_candidates - 1
        
        # Distribute candidates more strategically
        if self.enable_shuffling and iteration % self.shuffle_frequency == 0:
            # When shuffling, allocate more candidates to shuffled variants
            shuffle_count = remaining // 3  # 1/3 for shuffling
            # make sure there is a shuffled candidate even if there are only a few candidates.
            if shuffle_count == 0 and remaining > 0:
                shuffle_count = 1
            multi_mut_count = remaining // 3  # 1/3 for multi-mutations
            single_mut_count = remaining - shuffle_count - multi_mut_count  # remainder for single
        else:
            # Normal distribution
            shuffle_count = 0
            multi_mut_count = remaining // 2  # 1/2 for multi-mutations
            single_mut_count = remaining - multi_mut_count  # remainder for single
        
        seq_length = len(sequence)

        # Choose mutation primitives. When per-AA fraction ranges or fixed
        # positions are set we need pure-Python mutators that respect those
        # constraints; otherwise we use the much faster Cython
        # implementations.
        # When composition is fully constrained (all min==max), standard
        # constrained mutations are no-ops since no AA can be added or
        # removed. Use composition-preserving swap mutations instead.
        # The constrained mutators already exclude fixed positions
        # internally, so they cover the combined case too.
        if self._composition_fully_constrained:
            point_mut = lambda seq: self._swap_positions_mutation(seq, 1)
            multi_mut = self._swap_positions_mutation
        elif self._aa_count_bounds is not None:
            point_mut = self._constrained_point_mutation
            multi_mut = self._constrained_multi_mutations
        elif self._fixed_map:
            point_mut = self._fixed_point_mutation
            multi_mut = self._fixed_multi_mutations
        else:
            point_mut = lambda seq: make_point_mutation(seq, seed=self._rng.getrandbits(64))
            multi_mut = lambda seq, n: make_multi_mutations(seq, n, seed=self._rng.getrandbits(64))

        # the most mutations of a multi-mutation
        max_muts = max(
            self.min_mutations,
            min(self.max_mutations, seq_length // self.mutation_ratio),
        )

        # Candidates that are chosen with the model of the properties instead of at random (see
        # _guided_candidates): one substitution takes the place of a point mutation, and a series
        # of substitutions takes the place of a multi-mutation. One point mutation always stays
        # random, because the model learns from the mutations that it did not choose itself.
        guided_candidates = []
        self._guided_parent = None
        if self._guided_model is not None and self._guided_model.is_ready():
            wants_single = single_mut_count >= 2
            wants_series = multi_mut_count >= 1
            single, series = None, None
            if wants_single or wants_series:
                single, series = self._guided_candidates(sequence, min(optimizer_guidance.GUIDED_MAX_SUBSTITUTIONS, max_muts))
            for wanted, candidate, replaces_point_mutation in ((wants_single, single, True), (wants_series, series, False)):
                if not wanted:
                    continue
                if candidate is None or candidate == sequence or candidate in guided_candidates:
                    # The model has no substitution for this candidate, so what is left to improve
                    # does not follow from the composition. A swap changes the order of the residues
                    # and keeps the composition. If swap candidates are turned off, the candidate
                    # is the random mutation that it would have been.
                    if self.num_swap_candidates == 0:
                        continue
                    candidate = self._swap_positions_mutation(sequence, 1)
                guided_candidates.append(candidate)
                if replaces_point_mutation:
                    single_mut_count -= 1
                else:
                    multi_mut_count -= 1

        # Generate single point mutations
        for _ in range(single_mut_count):
            candidates.append(point_mut(sequence))
        candidates.extend(guided_candidates)

        # Generate multiple mutations with varied mutation counts.
        # Adapt mutation intensity based on stagnation level.
        # As stagnation deepens, shift from small mutations (exploitation)
        # toward larger mutations (exploration). This widens the search
        # radius to escape local minima without affecting acceptance rules.
        stagnation_ratio = stagnation_counter / max(self.stagnation_threshold, 1)
        
        for _ in range(multi_mut_count):
            if max_muts > self.min_mutations:
                mut_range = range(self.min_mutations, max_muts + 1)
                if stagnation_ratio > 0.5:
                    # Deep stagnation: favor larger mutations (inverse exponential)
                    weights = [2 ** i for i in range(max_muts - self.min_mutations + 1)]
                elif stagnation_ratio > 0.3:
                    # Moderate stagnation: flat distribution
                    weights = [1] * (max_muts - self.min_mutations + 1)
                else:
                    # Normal: exponential favoring small mutations (original behavior)
                    weights = [2 ** (max_muts - i) for i in mut_range]
                num_muts = self._rng.choices(list(mut_range), weights=weights)[0]
            else:
                num_muts = self.min_mutations
            
            # Single function call instead of loop over make_point_mutation
            candidates.append(multi_mut(sequence, num_muts))

        # Add shuffled variants if enabled (already efficient). With fixed
        # positions we shuffle only the free positions so the pinned
        # residues stay put; otherwise use the Cython shuffler.
        if self.enable_shuffling and iteration % self.shuffle_frequency == 0:
            # A window can only be shuffled if the sequence is longer than the window. A
            # sequence that is not longer than the window is always shuffled as a whole,
            # because otherwise the Cython shuffler returns the sequence unchanged.
            if seq_length > self.shuffle_window_size:
                global_shuffle_probability = self.global_shuffle_probability
            else:
                global_shuffle_probability = 1.0
            for _ in range(shuffle_count):
                if self._fixed_map:
                    candidates.append(self._fixed_aware_shuffle(sequence))
                else:
                    candidates.append(
                        shuffle_sequence(
                        sequence,
                        window_size=self.shuffle_window_size,
                        global_shuffle_probability=global_shuffle_probability,
                        seed=self._rng.getrandbits(64),
                    )
                )

        candidates = candidates[:self.num_candidates]

        # Add candidates that swap the residues at two positions. A swap keeps the composition,
        # so it changes the properties that depend on the order of the residues (kappa, SCD, SHD,
        # profiles) without changing the properties that only depend on the composition. A point
        # mutation can not do that, because it always changes the composition. When the
        # composition is fully constrained, every mutation above is already a swap.
        if not self._composition_fully_constrained:
            for _ in range(self.num_swap_candidates):
                candidates.append(self._swap_positions_mutation(sequence, 1))

        # When these candidates are evaluated, how they differ from the current sequence is
        # compared to what the model predicts for them (see _queue_for_guided_model).
        if self._guided_parent is not None:
            self._candidates_of_iteration = set(candidates)

        return candidates

    def _start_guided_model(self) -> None:
        """
        Make the model that the guided candidates of a run are chosen with (see
        _guided_candidates). The model starts without any sequences, so nothing from
        a previous run is used.

        The model is not made if ``enable_guided_candidates`` is False, or if the
        composition can not change (``aa_fraction_ranges`` that fix it completely),
        because every guided candidate changes the composition.
        """
        self._guided_model = None
        self._guided_parent = None
        self._candidates_of_iteration = set()
        self._guided_value_keys = []
        self._guided_tolerances = []
        if not self.enable_guided_candidates or self._composition_fully_constrained or not self.properties:
            return
        constraints, targets = [], []
        for prop in self.properties:
            # The model predicts one number for every property. For most properties, that is
            # the value of the property, and the error follows from the value, the target and
            # the kind of constraint. That is not so for a linear profile, for a property that
            # already uses the constraint in its value, or for a class that calculates its error
            # in its own way. For those, the error is the number that is predicted: it is used
            # as a value that must not be above 0.
            error_follows_from_value = (
                not prop.calculate_as_linear_profile
                and not prop.constraint_applied_to_raw_value
                and type(prop).calculate is ProteinProperty.calculate
                and type(prop).calculate_batch is ProteinProperty.calculate_batch
                and type(prop).calculate_error is ProteinProperty.calculate_error
                and type(prop).calculate_error_batch is ProteinProperty.calculate_error_batch
                and isinstance(prop.target_value, (int, float))
            )
            if error_follows_from_value:
                constraints.append(str(prop.constraint_type))
                targets.append(float(prop.target_value))
                self._guided_value_keys.append((prop.tracking_property_name, 'raw_value'))
            else:
                constraints.append('maximum')
                targets.append(0.0)
                self._guided_value_keys.append((prop.tracking_property_name, 'raw_error'))
            self._guided_tolerances.append(float(getattr(prop, '_tolerance', 0.0)))
        self._guided_model = optimizer_guidance.CompositionModel(self.aa_list, self.target_length, constraints, targets)

    def _queue_for_guided_model(self, sequences: List[str], raw_values: List[Dict[str, Dict[str, Any]]]) -> None:
        """
        Hand sequences that were just evaluated over to the model of the properties.

        Parameters
        ----------
        sequences : list of str
            The sequences
        raw_values : list of dict
            The raw values of each sequence, as they are kept in the evaluation cache
        """
        try:
            values = [[float(raw[name][key]) for name, key in self._guided_value_keys] for raw in raw_values]
        except (TypeError, ValueError):
            # a property returned something that is not a number, so its values can not be modelled
            self._guided_model = None
            self._guided_parent = None
            return
        # If these are the candidates of this iteration, the model also gets the sequence that
        # they were made from, so that it can check what it predicted for them.
        if self._guided_parent is not None and sequences[0] in self._candidates_of_iteration:
            parent, parent_values = self._guided_parent
            self._guided_model.queue_sequences(sequences, values, parent=parent, parent_values=parent_values)
        else:
            self._guided_model.queue_sequences(sequences, values)

    def _substitution_is_allowed(self, counts: List[int], replaced: int, replacement: int) -> bool:
        """
        Whether ``aa_fraction_ranges`` allows one residue to be replaced by another amino acid.

        Parameters
        ----------
        counts : list of int
            The number of each amino acid in the sequence (in the order of ``self.aa_list``)
        replaced : int
            Position in ``self.aa_list`` of the amino acid that is replaced
        replacement : int
            Position in ``self.aa_list`` of the amino acid that replaces it

        Returns
        -------
        bool
            True if every amino acid and every group of amino acids is still within its range
        """
        replaced_aa, replacement_aa = self.aa_list[replaced], self.aa_list[replacement]
        if counts[replaced] - 1 < self._aa_count_bounds[replaced_aa][0]:
            return False
        if counts[replacement] + 1 > self._aa_count_bounds[replacement_aa][1]:
            return False
        for members, lowest, highest in (self._aa_group_bounds or []):
            change = (replacement_aa in members) - (replaced_aa in members)
            if change:
                number = sum(counts[self._aa_index[aa]] for aa in members) + change
                if number < lowest or number > highest:
                    return False
        return True

    def _guided_candidates(self, sequence: str, max_substitutions: int) -> Tuple[Optional[str], Optional[str]]:
        """
        Make candidates with substitutions that the model of the properties predicts to
        bring the sequence closer to the targets.

        The model (see goose.backend.optimizer_guidance) is fitted to the sequences that
        were evaluated in this run. It predicts how each property changes when one amino
        acid is replaced by another, and from that the weighted error of the sequence after
        a substitution. The model chooses which amino acid is replaced by which. The
        position is chosen at random here, between the positions that can be changed.

        Parameters
        ----------
        sequence : str
            The sequence that the candidates are made from. It has to be in the evaluation cache.
        max_substitutions : int
            The most substitutions in the candidate with several substitutions

        Returns
        -------
        tuple
            (candidate with one substitution, candidate with a series of substitutions).
            A candidate is None if the model does not predict any substitution to help.
        """
        raw_values = self._raw_property_cache.get(self._sequence_id_map.get(sequence))
        if raw_values is None:
            return None, None
        try:
            values = [float(raw_values[name][key]) for name, key in self._guided_value_keys]
        except (TypeError, ValueError):
            self._guided_model = None
            return None, None
        self._guided_parent = (sequence, values)

        # what the error of each property is multiplied by in the weighted error (see _assemble_property_info)
        factors = [
            self.normalization_factors.get(prop_name, 1.0) * self.norm_boost_factors.get(prop_name, 1.0)
            * prop.weight * self.property_scales.get(prop_name, 1.0)
            for prop, prop_name in zip(self.properties, self._property_names)
        ]
        aa_list = self.aa_list
        counts = [sequence.count(aa) for aa in aa_list]
        # the number of positions with each amino acid that can be changed
        fixed_indices = self._fixed_indices if self._fixed_map else ()
        if fixed_indices:
            available = list(counts)
            for i in fixed_indices:
                available[self._aa_index[sequence[i]]] -= 1
        else:
            available = counts
        single_substitutions, series = self._guided_model.choose_substitutions(
            counts, values, factors, self._guided_tolerances, available, max_substitutions, self._rng,
            is_allowed=self._substitution_is_allowed if self._aa_count_bounds is not None else None,
        )
        if not single_substitutions and not series:
            return None, None

        # the positions of an amino acid that can be changed are looked up when a substitution needs them
        positions: Dict[str, List[int]] = {}

        def positions_with(aa):
            if aa not in positions:
                where = []
                i = sequence.find(aa)
                while i != -1:
                    if i not in fixed_indices:
                        where.append(i)
                    i = sequence.find(aa, i + 1)
                positions[aa] = where
            return positions[aa]

        single = None
        if single_substitutions:
            replaced, replacement = single_substitutions[self._rng.randrange(len(single_substitutions))]
            where = positions_with(aa_list[replaced])
            position = where[self._rng.randrange(len(where))]
            single = sequence[:position] + aa_list[replacement] + sequence[position + 1:]
        several = None
        if series:
            residues = list(sequence)
            for replaced, replacement in series:
                # every position is changed once
                where = positions_with(aa_list[replaced])
                residues[where.pop(self._rng.randrange(len(where)))] = aa_list[replacement]
            several = ''.join(residues)
        return single, several

    def _compute_convergence_state(self) -> Tuple[bool, float]:
        """
        Compute convergence state without mutating any optimizer state.
        
        Uses the *raw* error history when available (preferred, since raw
        error is invariant to changes in property scaling/normalization);
        falls back to the weighted error history otherwise.
        
        Returns
        -------
        (is_under_tolerance, current_std) :
            is_under_tolerance is True when the recent error history's std is
            below the configured tolerance (history must have at least
            convergence_window entries).
        """
        history = (
            self.best_raw_error_history
            if len(self.best_raw_error_history) >= self.convergence_window
            else self.best_error_history
        )
        if len(history) < self.convergence_window:
            return False, float('inf')
        recent_errors = list(history)[-self.convergence_window:]
        current_std = float(np.std(recent_errors))
        return current_std < self.convergence_tolerance, current_std

    def _check_convergence(self) -> bool:
        """
        Check if optimization has converged based on configurable criteria.
        
        Returns
        -------
        bool
            True if optimization has converged
        """
        if not self.enable_early_convergence:
            return False
        
        is_under_tolerance, _ = self._compute_convergence_state()
        if is_under_tolerance:
            self.convergence_counter += 1
            # Only consider converged after patience period
            return self.convergence_counter >= self.convergence_patience
        else:
            self.convergence_counter = 0  # Reset counter if not converged
            return False
    
    def _check_error_tolerance(self) -> bool:
        """
        Check if optimization should stop due to error tolerance being reached.
        
        For properties with per-property tolerances, uses their individual tolerance.
        For properties without per-property tolerances, uses the global error_tolerance.
        
        Returns
        -------
        bool
            True if error tolerance criterion is met (all properties satisfied)
        """
        if not self.enable_error_tolerance or not self.properties:
            return False
        return self._all_properties_within_tolerance(self._get_best_sequence_property_info())

    def _all_properties_within_tolerance(self, property_info: Dict[str, Dict[str, Any]]) -> bool:
        """Shared stopping and checkpoint criterion, independent of early stopping."""
        if not property_info:
            # Defense-in-depth: an empty property set should not be reported
            # as "tolerance reached".
            return False

        for prop_name, info in property_info.items():
            per_property_tolerance = info.get('tolerance', 0.0)
            
            # If property has per-property tolerance, check against that
            if per_property_tolerance > 0.0:
                if not info.get('within_tolerance', False):
                    return False
            # Otherwise, check against global tolerance (if set)
            elif self.error_tolerance is not None:
                if info['raw_error'] > self.error_tolerance:
                    return False
            # If no tolerance set for this property, it must be exact (can't be satisfied)
            else:
                if info['raw_error'] > 1e-10:  # Allow for floating point precision
                    return False
        
        return True
    
    def _detect_stagnation(self) -> bool:
        """Detect if optimization is stagnant (raw-error-based).
        
        Uses best_raw_error_history rather than the weighted error history
        because adaptive scaling/normalization can shift weighted error
        independently of true progress.
        """
        if len(self.best_raw_error_history) < self.stagnation_threshold:
            return False
        
        initial_error = self.best_raw_error_history[-self.stagnation_threshold]
        final_error = self.best_raw_error_history[-1]

        if initial_error < 1e-10:
            return final_error < 1e-10  # Already at perfect score

        improvement = (initial_error - final_error) / initial_error
        
        return improvement < self.stagnation_improvement_threshold
    
    def _apply_stagnation_recovery(self) -> None:
        """Apply recovery measures when stagnant"""
        if self.debugging:
            self.logger.info("🔄 Applying stagnation recovery...")
        
        # Get current property info to check raw errors and normalization factors
        current_property_info = self._get_best_sequence_property_info()
        
        worst_props = []
        normalization_fixes = []
        
        # Calculate total raw error (weighted, on the scale of each property) for
        # unsatisfied properties. Using weight here ensures the contribution math
        # respects user priorities -- a property with weight=3000 will dominate the
        # contribution share even if its raw_error is small in absolute terms.
        total_raw_error = self._weighted_scaled_sum(current_property_info, unsatisfied_only=True)
        
        property_priorities = []
        contributions = {}
        
        for prop_name in self.property_scales:
            prop_info = current_property_info.get(prop_name, {})
            raw_error = prop_info.get('raw_error', 0)
            weighted_error = prop_info.get('weighted_error', 0)
            norm_factor = prop_info.get('normalization_factor', 1.0)
            within_tolerance = prop_info.get('within_tolerance', False)
            
            # Skip properties that are already satisfied (within tolerance)
            if within_tolerance:
                if self.debugging:
                    tolerance = prop_info.get('tolerance', 0.0)
                    self.logger.info(f"   ✅ {prop_name} satisfied: error {raw_error:.4f} <= tolerance {tolerance:.4f}")
                continue
            
            # Calculate contribution (weight * raw_error / total_weighted_raw, with
            # the raw errors on the scale of each property) so user weights drive
            # priority while staying scale-invariant.
            weight = prop_info.get('weight', 1.0)
            contribution = (raw_error * weight * norm_factor) / total_raw_error if total_raw_error > 0 else 0
            contributions[prop_name] = contribution
            
            # Find properties that haven't improved recently (trend-based stagnation).
            # The error now is compared to the error when the optimizer last improved (or
            # last recovered), which is the stretch that the optimizer has been stagnant
            # for. The change is per iteration and relative to the error at the start.
            trend_stagnant = False
            trend_score = 0.0
            start_error = self._stagnation_start_errors.get(prop_name)
            if start_error is not None:
                relative_trend = (raw_error - start_error) / (max(abs(start_error), 1e-8) * max(self.stagnation_threshold, 1))
                # Use a stricter threshold: only boost if relative trend is
                # positive (getting worse) or very flat.
                if relative_trend >= self.improvement_trend_threshold:
                    trend_stagnant = True
                    trend_score = relative_trend  # Higher score = worse trend
            
            # Check for normalization-based stagnation (the property has most of the error).
            # The share of the error is used and not the raw error or the normalization
            # factor, which both depend on the units of the property.
            normalization_stagnant = contribution > 0.8
            
            # Calculate priority score (higher = more need for boost)
            priority_score = 0.0
            if trend_stagnant:
                priority_score += contribution * 2.0 + trend_score * 10.0  # Weight by contribution and trend
            if normalization_stagnant:
                priority_score += contribution * 5.0  # Weight by the share of the error
                
            if trend_stagnant or normalization_stagnant:
                property_priorities.append((prop_name, priority_score, trend_stagnant, normalization_stagnant, raw_error, norm_factor, contribution))
        
        # Sort by priority score (highest first) and only boost high-contribution properties
        property_priorities.sort(key=lambda x: x[1], reverse=True)
        
        # Only boost properties contributing >25% to total error (selective but not too restrictive)
        contribution_threshold = 0.25
        
        boosted_count = 0
        for prop_name, priority_score, trend_stagnant, normalization_stagnant, raw_error, norm_factor, contribution in property_priorities:
            # Only boost if contribution exceeds threshold
            if contribution < contribution_threshold:
                if self.debugging:
                    self.logger.info(f"   ⏭️  Skipping {prop_name}: contribution {contribution*100:.1f}% < {contribution_threshold*100:.0f}% threshold")
                continue
                
            boosted_count += 1
            
            if trend_stagnant:
                worst_props.append(prop_name)
            
            # Check if property needs normalization fix (it has most of the error)
            needs_norm_fix = normalization_stagnant
            
            if needs_norm_fix:
                normalization_fixes.append(prop_name)
                if self.debugging:
                    self.logger.info(f"   🔧 Boosting {prop_name}: {contribution*100:.1f}% contribution "
                                   f"(normalization issue, raw_error: {raw_error:.3f}, norm_factor: {norm_factor:.3f})")
        
        # Fallback: if no properties meet threshold, boost the top contributor to avoid total stagnation
        if boosted_count == 0 and property_priorities:
            prop_name, priority_score, trend_stagnant, normalization_stagnant, raw_error, norm_factor, contribution = property_priorities[0]
            if self.debugging:
                self.logger.info(f"   🚨 Fallback: No properties >{contribution_threshold*100:.0f}% contribution, boosting top contributor {prop_name} ({contribution*100:.1f}%)")
            
            if trend_stagnant:
                worst_props.append(prop_name)
            
            # Apply same normalization fix logic as main loop
            needs_norm_fix = normalization_stagnant
            if needs_norm_fix:
                normalization_fixes.append(prop_name)
                if self.debugging:
                    self.logger.info(f"   🔧 Fallback normalization fix for {prop_name}: normalization issue "
                                   f"(raw_error: {raw_error:.3f}, norm_factor: {norm_factor:.3f})")
        
        # Boost scaling for trend-stagnant properties
        for prop_name in worst_props:
            self.property_scales[prop_name] *= self.stagnation_boost_factor
            self.property_scales[prop_name] = min(self.property_scales[prop_name], self.max_scale)
        
        # Apply normalization fixes for under-normalized properties using the
        # *recovery boost* layer rather than mutating the clipped
        # normalization_factors directly. This lets repeated recoveries keep
        # escalating without hitting the [0.1, 10.0] clip ceiling (#9).
        for prop_name in normalization_fixes:
            # Get current property info to determine appropriate fix
            prop_info = current_property_info.get(prop_name, {})
            raw_error = prop_info.get('raw_error', 0)
            old_boost = self.norm_boost_factors.get(prop_name, 1.0)

            # Be more aggressive with boost based on the share of the error
            contribution = contributions.get(prop_name, 0.0)
            if contribution > 0.8:
                new_boost = min(self.max_norm_boost, max(old_boost * 3.0, 5.0))
            elif contribution > 0.5:
                new_boost = min(self.max_norm_boost, old_boost * 2.5)
            else:
                new_boost = min(self.max_norm_boost, old_boost * 1.5)

            self.norm_boost_factors[prop_name] = new_boost

            if self.debugging:
                base_norm = self.normalization_factors.get(prop_name, 1.0)
                self.logger.info(
                    f"   🔧 Fixed {prop_name} norm boost: {old_boost:.3f} → {new_boost:.3f} "
                    f"(base_norm: {base_norm:.3f}, raw_error: {raw_error:.3f})"
                )

            # Also boost scaling
            self.property_scales[prop_name] *= self.stagnation_boost_factor
            self.property_scales[prop_name] = min(self.property_scales[prop_name], self.max_scale)
        
        all_boosted = worst_props + normalization_fixes
        if self.debugging and all_boosted:
            norm_factors_per_prop=''
            for prop in all_boosted:
                norm_factors_per_prop += f"   - {prop}: norm_factor={self.normalization_factors.get(prop, 1.0):.3f}, scale={self.property_scales.get(prop, 1.0):.3f}\n"
            self.logger.info(f"   Updated normalization factors and scales for boosted properties:\n{norm_factors_per_prop.strip()}")
            self.logger.info(f"   ✅ Boosted {len(all_boosted)} properties: {', '.join(all_boosted)}")
            if normalization_fixes:
                self.logger.info(f"   Applied normalization fixes for: {', '.join(normalization_fixes)}")
        
        # CRITICAL FIX: Recalculate best sequence error with new scaling factors
        # This ensures that candidates in the next iteration are evaluated fairly
        if all_boosted:
            # Freeze adaptive scaling for a window so the recovery boosts have
            # time to take effect before _update_property_scaling smooths them
            # back out (#8).
            freeze_window = self.scale_freeze_window or self.stagnation_threshold
            self._scale_freeze_until = self.iteration + freeze_window
            
            old_error = self.best_error
            # Scaling/normalization changed, but raw property values are
            # independent of those -- the cached raw values are still valid
            # and _assemble_property_info reads the new scales fresh. Reusing
            # the cache here saves N expensive prop.calculate() calls on
            # every stagnation event.
            self.best_error, _ = self._evaluate_sequence(self.best_sequence)
            # Invalidate cached property info since scaling changed
            self._best_sequence_property_info = None
            # Invalidate cached sequence ID
            if hasattr(self, '_best_sequence_property_info_cache_id'):  
                delattr(self, '_best_sequence_property_info_cache_id')

            if self.debugging:
                self.logger.info(f"   🔄 Recalculated best sequence error: {old_error:.6f} → {self.best_error:.6f}")
            
            # Update error history with recalculated value
            if self.best_error_history:
                self.best_error_history[-1] = self.best_error
    
    def _emergency_diversity_injection(self, current_best_raw_error: float) -> float:
        """
        Emergency measure when severely stagnant - try completely different sequences
        Returns the new best raw error (may be updated if better sequence found)
        """
        if self.debugging:
            self.logger.info("🚨 Applying emergency diversity injection...")
        
        # Generate diverse sequences and pick best one
        if self._aa_count_bounds is not None:
            diverse_sequences = []
            seen: set = set()
            attempts = 0
            while len(diverse_sequences) < 10 and attempts < 50:
                seq = self._build_constrained_random_sequence(self.target_length)
                if seq not in seen:
                    seen.add(seq)
                    diverse_sequences.append(seq)
                attempts += 1
        else:
            diverse_sequences = build_diverse_initial_sequences(self.target_length, num_sequences=10, rng=self._rng)
            if self._fixed_map:
                # Never let the escape hatch discard the fixed residues.
                diverse_sequences = list(dict.fromkeys(
                    self._apply_fixed(seq) for seq in diverse_sequences
                ))

        best_emergency_weighted_error = self.best_error
        best_emergency_raw_error = current_best_raw_error
        best_emergency_seq = self.best_sequence
        
        # evaluated together, so that properties that are calculated in batches are calculated once
        diverse_results = self._evaluate_sequence(diverse_sequences)
        for seq, (weighted_error, property_info) in zip(diverse_sequences, diverse_results):
            # Weighted raw error so user priorities matter (#weight-fix).
            raw_error = self._weighted_scaled_sum(property_info, unsatisfied_only=True)
            
            # Acceptance: improves weighted error; raw monotonicity is honored
            # only when the user opted in (consistent with the main loop, #7).
            if weighted_error < best_emergency_weighted_error:
                if self.enforce_raw_monotonicity:
                    raw_limit = current_best_raw_error * (1.0 + self.raw_monotonicity_slack)
                    if raw_error > raw_limit:
                        continue
                best_emergency_weighted_error = weighted_error
                best_emergency_raw_error = raw_error
                best_emergency_seq = seq
        
        # Only switch if we found something better
        if best_emergency_weighted_error < self.best_error:
            old_weighted_error = self.best_error
            old_raw_error = current_best_raw_error
            self._update_best_sequence(best_emergency_seq, best_emergency_weighted_error)
            
            # After jumping to a structurally different sequence, the previous
            # normalization factors may no longer be appropriate. Optionally
            # blend in fresh ones derived from the new seed (#12).
            if self.recompute_norm_on_emergency:
                self._blend_normalization_with_current_sequence()
            
            if self.debugging:
                weighted_improvement = old_weighted_error - best_emergency_weighted_error
                raw_improvement = old_raw_error - best_emergency_raw_error
                self.logger.info(f"   Emergency sequence found! Weighted improvement: {weighted_improvement:.6f}, Raw improvement: {raw_improvement:.6f}")
            
            return best_emergency_raw_error
        else:
            if self.debugging:
                self.logger.info("   No better emergency sequence found")
            return current_best_raw_error
    
    def configure_convergence(
        self,
        tolerance: Optional[float] = None,
        window: Optional[int] = None,
        enable_early_stopping: Optional[bool] = None,
        patience: Optional[int] = None
    ) -> None:
        """
        Configure convergence detection parameters.
        
        Parameters
        ----------
        tolerance : float, optional
            Error standard deviation threshold for convergence detection
        window : int, optional
            Number of recent iterations to analyze for convergence
        enable_early_stopping : bool, optional
            Whether to enable early stopping when convergence is detected
        patience : int, optional
            Number of consecutive convergent iterations required before stopping
        """
        if tolerance is not None:
            self.convergence_tolerance = tolerance
        if window is not None:
            self.convergence_window = window
        if enable_early_stopping is not None:
            self.enable_early_convergence = enable_early_stopping
        if patience is not None:
            self.convergence_patience = patience
        
        # Reset convergence counter when settings change
        self.convergence_counter = 0
        
        if self.verbose:
            self.logger.info(f"Updated convergence settings:")
            self.logger.info(f"  Tolerance: {self.convergence_tolerance}")
            self.logger.info(f"  Window: {self.convergence_window}")
            self.logger.info(f"  Early stopping: {self.enable_early_convergence}")
            self.logger.info(f"  Patience: {self.convergence_patience}")
    
    def configure_error_tolerance(
        self,
        tolerance: Optional[float] = None,
        enable: Optional[bool] = None
    ) -> None:
        """
        Configure error tolerance early stopping parameters.
        
        Parameters
        ----------
        tolerance : float, optional
            Error value below which optimization will stop (None to disable)
        enable : bool, optional
            Whether to enable error tolerance early stopping
        """
        if tolerance is not None:
            self.error_tolerance = tolerance
        if enable is not None:
            self.enable_error_tolerance = enable
        
        if self.verbose:
            if self.error_tolerance is not None and self.enable_error_tolerance:
                self.logger.info(f"Error tolerance stopping enabled: {self.error_tolerance:.6f}")
            else:
                self.logger.info("Error tolerance stopping disabled")
    
    def get_convergence_info(self) -> Dict[str, Any]:
        """
        Get current convergence detection information.
        
        This method is pure: it does not mutate convergence_counter.
        
        Returns
        -------
        Dict[str, Any]
            Dictionary with convergence status and parameters
        """
        is_under_tolerance, current_std = self._compute_convergence_state()
        if current_std > 0 and current_std != float('inf'):
            convergence_ratio = self.convergence_tolerance / current_std
        elif current_std == 0:
            convergence_ratio = float('inf')
        else:
            convergence_ratio = 0.0
        # Predicted convergence (without mutating counter): would the next
        # _check_convergence call return True given current state?
        if self.enable_early_convergence and is_under_tolerance:
            predicted_counter = self.convergence_counter + 1
            is_converged = predicted_counter >= self.convergence_patience
        else:
            is_converged = False
        
        return {
            'is_converged': is_converged,
            'convergence_counter': self.convergence_counter,
            'current_error_std': current_std,
            'tolerance': self.convergence_tolerance,
            'convergence_ratio': convergence_ratio,
            'window_size': self.convergence_window,
            'patience_remaining': max(0, self.convergence_patience - self.convergence_counter),
            'early_stopping_enabled': self.enable_early_convergence
        }
    
    def _reset_run_state(self) -> None:
        """
        Reset everything that changes during a run, so that run() can be used again
        on the same optimizer and start from a clean state.

        The properties, settings, starting sequence, fixed positions and the evaluation
        cache are kept (cached property values do not depend on anything that is reset).
        Normalization factors are only reset if they were calculated by the previous run.
        """
        self.iteration = 0
        self.convergence_counter = 0
        self.best_sequence = ""
        self.best_error = float('inf')
        self.best_error_history.clear()
        self.best_raw_error_history.clear()
        for prop_name in self.property_scales:
            self.property_scales[prop_name] = 1.0
            self.property_improvements[prop_name].clear()
        self.norm_boost_factors = {}
        self._scale_freeze_until = -1
        self._consecutive_stagnation_recoveries = 0
        self._stagnation_start_errors = {}
        self._sideways_tabu.clear()
        self._elite_pool = []
        self._global_best_sequence = None
        self._global_best_raw_error = float('inf')
        self._global_best_rank = (True, float('inf'))
        # the cached property info of the best sequence depends on the scales
        self._best_sequence_property_info = None
        if hasattr(self, '_best_sequence_property_info_cache_id'):
            delattr(self, '_best_sequence_property_info_cache_id')
        # normalization factors from the previous run are calculated again for this run
        if self._normalization_from_run:
            self._normalization_initialized = False
            self._normalization_from_run = False
            self.normalization_factors = {}
            self.property_error_scales = {}
            self.initial_property_errors = {}

    def run(self, num_sequences: int = 1, num_processes: int = 1) -> Union[str, List[str]]:
        """
        Run the optimization.

        Parameters
        ----------
        num_sequences : int
            The number of sequences to make. Default: 1. With more than 1, a list of that
            many different sequences is returned. Each sequence is made by its own run,
            with its own random numbers, and all runs are made at the same time. That is
            faster than calling run() again for every sequence if the properties use a
            network (radius of gyration, end-to-end distance, disorder), because the
            candidates of all runs are predicted in one call. It makes no difference in
            time for other properties, unless ``num_processes`` is also used.
        num_processes : int
            The most worker processes that are used, so that more than one core is used.
            Default: 1 (everything is done in this process).

            With ``num_sequences`` above 1, the runs are divided over that many worker
            processes (never more processes than sequences). This helps with every
            property.

            With one sequence, the run stays in this process and the worker processes
            calculate the properties of the candidates of each iteration. The run makes
            the same sequence as without them. This helps for properties that take long
            to calculate for every sequence (the interaction properties, such as
            ``MatchSelfIntermap``). The properties are timed first, and the worker
            processes are only started if they save time. At most one process is used
            for every new candidate of an iteration (5 with the default settings).

            Starting the processes takes a few seconds, so they pay off if making the
            sequences takes longer than that. Each process needs about 0.6 GB of memory.
            In a script, the code that calls run() must be under
            ``if __name__ == '__main__':`` to use worker processes, because every worker
            process imports the script. A property that is defined in a notebook can not
            be used by worker processes. Everything is then done in this process.

        Returns
        -------
        str or list of str
            The optimized sequence. If ``num_sequences`` is above 1, a list of
            ``num_sequences`` different sequences.

        Notes
        -----
        With ``num_sequences`` above 1, the attributes of the optimizer that describe a
        run (``best_sequence``, ``iteration``, ...) are not changed, and the progress of
        all runs is shown together. An optimizer with a ``seed`` makes the same sequences
        every time a script is run. An error is raised if fewer than ``num_sequences``
        different sequences can be made (for example, if a starting sequence was set that
        already meets every target, because every run then returns that sequence).
        """
        for name, value in (('num_sequences', num_sequences), ('num_processes', num_processes)):
            if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < 1:
                raise ValueError(f"{name} must be an integer that is at least 1, got {value!r}.")
        if not self.properties:
            raise ValueError("No properties defined for optimization")
        if num_sequences > 1:
            return self._make_several_sequences(int(num_sequences), int(num_processes))
        # one run, which calculates the sequences that it wants evaluated itself
        if num_processes > 1:
            self._property_workers = self._make_property_workers(int(num_processes))
        steps = self._run_steps()
        try:
            next(steps)
            while True:
                steps.send(None)
        except StopIteration as finished:
            return finished.value
        finally:
            if self._property_workers is not None:
                self._property_workers.close()
                self._property_workers = None

    def _make_property_workers(self, num_processes: int) -> Optional[optimizer_many_runs.PropertyWorkers]:
        """
        Make the worker processes that calculate properties during one run (see run and
        goose.backend.optimizer_many_runs.PropertyWorkers). The processes themselves are
        started during the run, if it turns out that they save time.

        Parameters
        ----------
        num_processes : int
            The most worker processes to use

        Returns
        -------
        PropertyWorkers or None
            None if the run can not use worker processes
        """
        # the properties that worker processes can calculate
        properties = [prop for prop in self.properties if not prop.calculate_in_batch]
        # The candidates of an iteration that were not evaluated before: all but the first one,
        # which is the sequence that the others are made from (see _generate_candidates).
        sequences_in_iteration = self.num_candidates - 1
        if not self._composition_fully_constrained:
            sequences_in_iteration += self.num_swap_candidates
        payload = None
        if not properties:
            reason = ('all properties of this optimizer are calculated for every candidate in one call '
                      '(worker processes calculate the properties that are calculated one sequence at a time)')
        elif sequences_in_iteration < 2:
            reason = 'an iteration has fewer than two new sequences with these settings (see num_candidates)'
        else:
            payload, reason = optimizer_many_runs.pickle_properties_for_workers(properties)
        if payload is None:
            if self.verbose:
                self.logger.warning(f"The run does not use worker processes, because {reason}.")
            return None
        return optimizer_many_runs.PropertyWorkers(payload, num_processes, sequences_in_iteration, self.max_iterations)

    def _run_steps(self) -> Generator[List[str], Optional[List[Dict[str, Dict[str, Any]]]], str]:
        """
        One run of the optimization, as a series of steps.

        This is a generator. Every step hands over the list of sequences that the run
        evaluates next (first the starting candidates, then the candidates of each
        iteration). It is sent the raw values of those of them that are not in the cache
        (see _uncached_sequences and _calculate_raw_values), or None to calculate them
        here. That way the sequences of several runs can be calculated in one call (see
        goose.backend.optimizer_many_runs). When the run is finished, the generator
        returns the optimized sequence.
        """
        # If run() was already used, start this run from a clean state. Otherwise the
        # iteration count, error histories, property scales and normalization factors
        # of the previous run would be carried over into this one.
        if self._has_run:
            self._reset_run_state()
        self._has_run = True

        # Resolve any deferred fixed positions (index-only form) now that the
        # starting sequence, if any, is known. No-op when fixed_positions is
        # unset or already resolved.
        self._resolve_fixed_positions()

        # The model that the guided candidates are chosen with learns from every sequence that is
        # evaluated in this run, starting with the starting candidates below.
        self._start_guided_model()

        # Initialize with best of multiple diverse sequences
        if self.starting_sequence is None:
            if self._aa_count_bounds is not None:
                # Honor per-AA fraction ranges by sampling constrained
                # compositions instead of using the unconstrained diverse
                # builder.
                seen: set = set()
                initial_candidates = []
                attempts = 0
                cap = max(self.num_starting_candidates * 5,
                          self.num_starting_candidates + 10)
                while (
                    len(initial_candidates) < self.num_starting_candidates
                    and attempts < cap
                ):
                    seq = self._build_constrained_random_sequence(self.target_length)
                    if seq not in seen:
                        seen.add(seq)
                        initial_candidates.append(seq)
                    attempts += 1
                if not initial_candidates:
                    raise RuntimeError(
                        "Failed to generate any constrained initial candidates; "
                        "check aa_fraction_ranges feasibility."
                    )
            else:
                initial_candidates = build_diverse_initial_sequences(
                    self.target_length, num_sequences=self.num_starting_candidates, rng=self._rng,
                )
                if self._fixed_map:
                    # The diverse builder is unaware of fixed positions, so
                    # stamp them in. Re-deduplicate afterwards since stamping
                    # can collapse distinct seeds together.
                    seen_fixed: set = set()
                    stamped_candidates = []
                    for seq in initial_candidates:
                        seq = self._apply_fixed(seq)
                        if seq not in seen_fixed:
                            seen_fixed.add(seq)
                            stamped_candidates.append(seq)
                    initial_candidates = stamped_candidates
        else:
            initial_candidates = [self._apply_fixed(self.starting_sequence)]
        
        # set logging info
        if self.verbose:
            if self.starting_sequence is None:
                self.logger.info(f"Generating and testing {len(initial_candidates)} diverse initial candidate sequences...")
            else:
                self.logger.info(f"Using provided starting sequence for optimization...")
        
        # Batch evaluate initial candidates
        precalculated = yield initial_candidates
        initial_results = self._evaluate_sequence(initial_candidates, precalculated=precalculated)

        # Compute normalization factors before the candidates are compared, so that the
        # starting candidate is chosen on the scales that are used for the rest of the run.
        # Without the factors, the property with the largest numbers decides the choice.
        if self.debugging:
            self.logger.info(f"📏 Calculating dynamic normalization factors:")
        if not self._normalization_initialized:
            # The factors do not depend on how far a sequence is from the targets (see
            # _calculate_initial_normalization). The sequence is only used to estimate how
            # much a mutation changes properties without a tolerance. That depends on the
            # sequence, so a candidate that is close to the targets is used. With a
            # starting sequence, that is the starting sequence.
            reference_idx = self._candidate_closest_to_targets_by_rank(initial_results)
            self._calculate_initial_normalization(initial_candidates[reference_idx])
            # these factors belong to this run, so they are calculated again if run() is used again.
            self._normalization_from_run = True
        elif self.debugging:
            self.logger.info("   Using pre-computed normalization factors.")

        # Use the checkpoint ordering for seed selection too: a candidate
        # meeting every tolerance wins over a lower-error infeasible one.
        # The weighted sum of errors is on the scale of each property and breaks ties.
        best_initial_idx = 0
        best_initial_rank = (True, float('inf'))
        for i, (_, prop_info) in enumerate(initial_results):
            rank = self._checkpoint_rank(prop_info)
            if rank < best_initial_rank:
                best_initial_rank = rank
                best_initial_idx = i
        best_initial_seq = initial_candidates[best_initial_idx]
        best_initial_error = initial_results[best_initial_idx][0]
        
        # Seed the elite pool with the top-K of the initial batch (free, no
        # extra evaluations). Pool ranking uses the weight-aware sum of errors so
        # user priorities steer pool ordering as well.
        if self.elite_pool_size > 1:
            self._elite_pool = []
            scored = []
            for i, (w_err, prop_info) in enumerate(initial_results):
                scaled_sum = self._weighted_scaled_sum(prop_info, unsatisfied_only=False)
                scored.append((scaled_sum, w_err, initial_candidates[i]))
            scored.sort(key=lambda x: x[0])
            seen = set()
            for entry in scored:
                if entry[2] in seen:
                    continue
                seen.add(entry[2])
                self._elite_pool.append(entry)
                if len(self._elite_pool) >= self.elite_pool_size:
                    break
        
        # Initialize optimization state
        self.best_sequence = best_initial_seq
        self.best_error = best_initial_error
        self.best_error_history.append(self.best_error)        

        if self.verbose:
            self.logger.info(f"Starting optimization (target length: {self.target_length})")
            self.logger.info(f"Starting optimization with initial sequence: {self.best_sequence}")

        # debugging info
        if self.debugging:
            self.logger.info(f"   Initial error: {self.best_error:.4f}")        
        
        # Recalculate initial error with normalization applied
        self.best_error, initial_property_info = self._evaluate_sequence(self.best_sequence)
        self.best_error_history[-1] = self.best_error  # Update the last entry
        
        if self.debugging:
            self.logger.info(f"   Normalized initial error: {self.best_error:.4f}")
        
        # Progress tracking
        progress_bar = tqdm(
            total=self.max_iterations,
            disable=not self.verbose,
            mininterval=0,
            miniters=self.update_interval,
            leave=True,
        )
        stagnation_counter = 0
        
        # Track best raw error (weight-aware, unsatisfied, on the scale of each
        # property) so progress tracking and pool ranking honor user priorities
        # and do not depend on the units of the properties. Reuses
        # initial_property_info from the evaluation above.
        best_raw_error = self._weighted_scaled_sum(initial_property_info, unsatisfied_only=True)
        self.best_raw_error_history.append(best_raw_error)
        self._stagnation_start_errors = {name: info['raw_error'] for name, info in initial_property_info.items()}
        
        # Checkpoints prioritize meeting all tolerances. Among sequences with
        # the same feasibility, total weighted raw error gives a stable order.
        self._global_best_sequence = None
        self._record_global_best(self.best_sequence, initial_property_info)

        # A feasible initial candidate must survive even if the seed selected
        # by total raw error falls outside one of the property tolerances.
        for cand_seq, (_, cand_prop_info) in zip(initial_candidates, initial_results):
            self._record_global_best(cand_seq, cand_prop_info)
        
        # Main optimization loop
        for _ in range(self.max_iterations):
            self.iteration += 1 # increment iteration count.
            # The scales and normalization can change at the end of an iteration. Make sure that the
            # weighted error of the current sequence was calculated with the same scales as the
            # candidates of this iteration, which it is compared to (uses the cache).
            self._get_best_sequence_property_info()
            # Pick a parent (best_sequence by default; pool member when
            # elite_pool_size > 1) and generate candidates from it. Always
            # include best_sequence so we never lose the global optimum; the
            # cache makes this essentially free.
            parent = self._select_parent_from_pool()
            candidates = self._generate_candidates(parent, self.iteration, stagnation_counter)
            if self.elite_pool_size > 1 and self.best_sequence not in candidates:
                candidates.append(self.best_sequence)
            
            # Track improvement in this iteration
            improved_this_iteration = False
            
            # batch calculate
            precalculated = yield candidates
            candidate_results = self._evaluate_sequence(candidates, precalculated=precalculated)

            # find best candidate for this iteration
            best_candidate = None
            best_candidate_error = self.best_error
            best_candidate_raw_error = float('inf')
            best_candidate_property_info = None
            # The lowest weighted error among the candidates of this batch that improve
            # on the current sequence. It starts as the error of the current sequence.
            lowest_error = self.best_error

            # Process batch results to find best candidate
            for i, (candidate, (weighted_error, property_info)) in enumerate(zip(candidates, candidate_results)):
                # Weight-aware raw error over unsatisfied properties, on the scale
                # of each property. Used for pool ranking and progress tracking;
                # respects priorities while staying invariant to adaptive scaling.
                candidate_raw_error = self._weighted_scaled_sum(property_info, unsatisfied_only=True)

                # Save evaluated candidates even when an exploratory acceptance
                # rule would reject them. Feasible solutions take priority.
                self._record_global_best(candidate, property_info)

                # Maintain elite pool from every evaluated candidate (#13).
                # No extra cost: we already have raw_error / weighted_error.
                if self.elite_pool_size > 1:
                    self._maybe_add_to_pool(candidate, candidate_raw_error, weighted_error)

                # Once a solution meets the stopping criterion, accept it now.
                # A later sideways/relaxed move in this batch must not replace
                # it before the end-of-iteration tolerance check.
                if self.enable_error_tolerance and self._all_properties_within_tolerance(property_info):
                    best_candidate = candidate
                    best_candidate_error = weighted_error
                    best_candidate_raw_error = candidate_raw_error
                    best_candidate_property_info = property_info
                    break
                
                # Skip the first candidate (the parent itself) when it equals
                # the current best -- accepting it would be a no-op.
                if i == 0 and candidate == self.best_sequence:
                    continue
                
                # Acceptance rule. By default we accept any candidate that
                # improves weighted error (true multi-objective behavior). When
                # ``enforce_raw_monotonicity`` is on, additionally require that
                # the unsatisfied raw-error sum does not worsen beyond the
                # configured slack. (#7)
                accepted = False
                if weighted_error < lowest_error:
                    if self.enforce_raw_monotonicity:
                        raw_limit = best_raw_error * (1.0 + self.raw_monotonicity_slack)
                        if candidate_raw_error > raw_limit:
                            continue
                    accepted = True
                    lowest_error = weighted_error
                
                # Sideways acceptance: during stagnation, accept candidates
                # with equal total error but a different sequence. This lets
                # the optimizer walk along error-plateaus (ridges) to find
                # downhill exits. A small tabu set prevents cycling. This is only
                # done if no candidate of this batch was accepted yet, so that it
                # does not replace a candidate that improves on the current sequence.
                if (not accepted and best_candidate is None
                    and stagnation_counter >= self.stagnation_threshold // 3
                    and abs(weighted_error - self.best_error) < 1e-8
                    and candidate != self.best_sequence
                    and candidate not in self._sideways_tabu):
                    accepted = True
                
                # Relaxed acceptance for coupled-property stagnation:
                # When stagnant with unsatisfied properties, accept candidates
                # that improve those specific unsatisfied properties even if
                # total weighted error worsens slightly (because a previously-
                # satisfied property regressed). This lets the optimizer escape
                # traps caused by interdependent properties (e.g., FCR + NCPR).
                # As for sideways acceptance, only if nothing was accepted yet.
                if not accepted and best_candidate is None and stagnation_counter >= self.stagnation_threshold // 2:
                    current_best_info = self._get_best_sequence_property_info()
                    currently_unsatisfied = [
                        name for name, info in current_best_info.items()
                        if not info.get('within_tolerance', False)
                    ]
                    if currently_unsatisfied:
                        # Compute targeted improvement: sum of raw errors (on the
                        # scale of each property) for the currently-unsatisfied
                        # properties in the candidate.
                        norm_factors = self.normalization_factors
                        candidate_target_err = sum(
                            property_info[name]['raw_error'] * property_info[name].get('weight', 1.0) * norm_factors.get(name, 1.0)
                            for name in currently_unsatisfied
                        )
                        current_target_err = sum(
                            current_best_info[name]['raw_error'] * current_best_info[name].get('weight', 1.0) * norm_factors.get(name, 1.0)
                            for name in currently_unsatisfied
                        )
                        # Accept if the unsatisfied properties improved and
                        # the total regression is bounded (max 50% of the
                        # unsatisfied improvement can be "spent" on regression).
                        improvement = current_target_err - candidate_target_err
                        regression = max(0.0, weighted_error - self.best_error)
                        if improvement > 0 and regression < improvement * 0.5:
                            accepted = True
                
                if not accepted:
                    continue
                best_candidate = candidate
                best_candidate_error = weighted_error
                best_candidate_raw_error = candidate_raw_error
                best_candidate_property_info = property_info

            # If we found a better candidate, update best sequence
            if best_candidate is not None:
                # Record in tabu set to prevent sideways cycling
                self._sideways_tabu.append(best_candidate)
                self._update_best_sequence(best_candidate, best_candidate_error)
                # Reset stagnation counter only when raw error actually improves
                if best_candidate_raw_error < best_raw_error:
                    improved_this_iteration = True
                    stagnation_counter = 0
                    self._stagnation_start_errors = {name: info['raw_error'] for name, info in best_candidate_property_info.items()}
                    if self.verbose and self.debugging:
                        improvement = best_raw_error - best_candidate_raw_error
                        self.logger.info(f"   \u2705 Raw error improved by {improvement:.6f}")
                
                best_raw_error = best_candidate_raw_error  # Update best raw error
                
                # Update property scaling
                if self.enable_adaptive_scaling:
                    self._update_property_scaling(best_candidate_property_info)
            
            # Track error history
            self.best_error_history.append(self.best_error)
            self.best_raw_error_history.append(best_raw_error)
            
            # Decay any recovery-only normalization boosts back toward 1.0 so
            # they fade as soon as progress resumes (#9). Skip during the
            # adaptive-scaling freeze window so the boost has time to act.
            if (
                self.norm_boost_factors
                and self.norm_boost_decay < 1.0
                and self.iteration >= self._scale_freeze_until
            ):
                changed = False
                for _name in list(self.norm_boost_factors.keys()):
                    new_boost = self.norm_boost_factors[_name] * self.norm_boost_decay
                    if new_boost <= 1.0 + 1e-6:
                        del self.norm_boost_factors[_name]
                    else:
                        self.norm_boost_factors[_name] = new_boost
                    changed = True
                if changed:
                    self._best_sequence_property_info = None
                    if hasattr(self, '_best_sequence_property_info_cache_id'):
                        delattr(self, '_best_sequence_property_info_cache_id')
            
            # Update progress bar every update_interval iterations
            if self.verbose and (
                self.iteration % self.update_interval == 0
                or self.iteration == self.max_iterations
            ):
                # Count satisfied properties for progress display (use cached version)
                current_property_info = self._get_best_sequence_property_info()
                satisfied_count = sum(1 for info in current_property_info.values() if info.get('within_tolerance', False))
                total_properties = len(self.properties)

                postfix = {
                    'raw_error': f'{self._weighted_raw_sum(current_property_info, unsatisfied_only=True):.4f}',
                    'satisfied': f'{satisfied_count}/{total_properties}',
                    'stagnation': stagnation_counter
                }

                # Add error tolerance info if enabled
                if self.enable_error_tolerance and self.error_tolerance is not None:
                    postfix['tolerance'] = f'{self.error_tolerance:.4f}'

                # Add convergence info if enabled and enough history
                if self.enable_early_convergence and len(self.best_error_history) >= self.convergence_window:
                    conv_info = self.get_convergence_info()
                    postfix['conv'] = f"{self.convergence_counter}/{self.convergence_patience}"

                progress_bar.set_postfix(postfix, refresh=False)
                # Snap the bar to the current iteration in a single refresh.
                progress_bar.n = self.iteration
                progress_bar.refresh()
            
            # Check for convergence
            if self._check_convergence():
                if self.verbose:
                    self.logger.info(f"\n✅ Converged at iteration {self.iteration}")
                if self.debugging:
                    # this is needed even if verbose is False (debugging can be on without verbose).
                    conv_info = self.get_convergence_info()
                    self.logger.info(f"   Error std: {conv_info['current_error_std']:.6f} < {conv_info['tolerance']:.6f}")
                    self.logger.info(f"   Patience satisfied: {self.convergence_counter}/{self.convergence_patience}")
                break
            
            # Check for error tolerance
            if self._check_error_tolerance():
                if self.verbose:
                    self.logger.info(f"\n🎯 Error tolerance reached at iteration {self.iteration}")
                    self.logger.info("   All properties meet their per-property or global stopping tolerances.")
                break
            
            # Handle stagnation
            if not improved_this_iteration:
                stagnation_counter += 1
                
                if stagnation_counter >= self.stagnation_threshold:
                    self._apply_stagnation_recovery()
                    self._consecutive_stagnation_recoveries += 1
                    
                    # Recalculate best raw error after stagnation recovery (scaling may have changed)
                    # Use cached property info (already updated by stagnation recovery)
                    updated_property_info = self._get_best_sequence_property_info()
                    best_raw_error = self._weighted_scaled_sum(updated_property_info, unsatisfied_only=True)
                    
                    # If severely stagnant (multiple consecutive recoveries without
                    # improvement), try emergency diversity injection
                    if self._consecutive_stagnation_recoveries >= 2:
                        best_raw_error = self._emergency_diversity_injection(best_raw_error)
                        self._consecutive_stagnation_recoveries = 0
                    
                    stagnation_counter = 0  # Reset counter after recovery
                    # the next stagnant stretch starts from the current errors
                    self._stagnation_start_errors = {name: info['raw_error'] for name, info in self._get_best_sequence_property_info().items()}
            else:
                # Reset consecutive stagnation counter on improvement
                self._consecutive_stagnation_recoveries = 0

        # Ensure the bar reflects the final iteration count before closing
        # (covers convergence/tolerance early-exit paths).
        if self.verbose and progress_bar.n < self.iteration:
            progress_bar.n = self.iteration
            progress_bar.refresh()
        progress_bar.close()
        
        # Exploratory moves can drift away from the best saved sequence. Use
        # the same tolerance-first rank here as when saving checkpoints so a
        # lower raw sum can never replace a feasible solution with an infeasible one.
        if (self._global_best_sequence is not None
            and self._global_best_sequence != self.best_sequence):
            # Re-evaluate the global best under current scaling to get its
            # weighted error for a fair comparison.
            global_weighted_error, global_prop_info = self._evaluate_sequence(self._global_best_sequence)
            global_rank = self._checkpoint_rank(global_prop_info)
            current_rank = self._checkpoint_rank(self._get_best_sequence_property_info())
            if global_rank < current_rank:
                if self.debugging:
                    self.logger.info(
                        f"\n🔄 Restoring global-best sequence "
                        f"(all tolerances met: {not global_rank[0]}, "
                        f"total weighted raw error: {global_rank[1]:.6f})"
                    )
                self._update_best_sequence(self._global_best_sequence, global_weighted_error)
        
        # Final evaluation and reporting
        final_property_info = self._get_best_sequence_property_info()
        final_error = self.best_error
        total_raw_error = sum(info['raw_error'] for info in final_property_info.values())
        unsatisfied_raw_error = sum(info['raw_error'] for info in final_property_info.values() 
                                  if not info.get('within_tolerance', False))
        satisfied_count = sum(1 for info in final_property_info.values() if info.get('within_tolerance', False))
        
        if self.debugging:
            cache_stats = self.get_cache_statistics()
            self.logger.info(f"\n\n⚡ Performance:")
            self.logger.info(f"   Cache hit rate: {cache_stats['hit_rate']:.1%}")
            self.logger.info(f"   Evaluations saved: {cache_stats['total_evaluations_saved']}")
            self.logger.info(f"   Total evaluations: {cache_stats['cache_hits'] + cache_stats['cache_misses']}")


        if self.verbose:
            # Show cache performance
            self.logger.info(f"\n\nOptimization complete!")
            self.logger.info(f"   Final raw error for properties not within tolerance: {unsatisfied_raw_error:.6f}")
            self.logger.info(f"   Properties satisfied: {satisfied_count}/{len(self.properties)}")
            self.logger.info(f"   Total iterations: {self.iteration}")
            if self._property_workers is not None:
                self.logger.info(f"   Worker processes: {self._property_workers.description()}")

        if self.debugging:
            self.logger.info(f"   Final weighted error: {final_error:.6f}")
            self.logger.info(f"   Final raw error (all): {total_raw_error:.6f}")
            
        if self.verbose:
            self.logger.info(f"\n\nFinal property values:")
            
            for prop_name, info in final_property_info.items():
                target = info['target_value']
                actual = info['raw_value']
                raw_error = info['raw_error']
                normalized_error = info['normalized_error']
                norm_factor = info['normalization_factor']
                tolerance = info.get('tolerance', 0.0)
                within_tolerance = info.get('within_tolerance', False)
                initial_error = self.initial_property_errors.get(prop_name, 'N/A')
                
                status_indicator = "✅" if within_tolerance else "❌"
                tolerance_info = f", tolerance: {tolerance:.4f}" if tolerance > 0 else ""
                constraint_type = info.get('constraint_type', 'N/A')
                
                if info.get('calculate_as_linear_profile', False):
                    self.logger.info(
                        f"   {status_indicator} {prop_name}: mean profile value {actual:.3f} "
                        f"(target: {constraint_type} profile, profile_error: {raw_error:.4f}), "
                        f"tolerance: {tolerance:.4f}"
                    )
                elif self.debugging:
                    self.logger.info(
                        f"   {status_indicator} {prop_name}: {actual:.3f} "
                        f"(target: {target:.3f}, raw_error: {raw_error:.4f}), "
                        f"initial_error: {initial_error:.4f}, norm_factor: {norm_factor:.3f}{tolerance_info})"
                    )
                else:
                    self.logger.info(
                        f"   {status_indicator} {prop_name}: {actual:.3f} "
                        f"(target: {constraint_type.__str__()} value of {target:.3f}, raw_error: {raw_error:.4f}), tolerance: {tolerance:.4f}"
                    )
            self.logger.info(f"\nOptimized sequence:\n{self.best_sequence}")
        return self.best_sequence

    def _result_of_run(self) -> Tuple[str, int, bool]:
        """
        What the run that just ended gave, for a run that is one of several (see run).

        Returns
        -------
        (str, int, bool)
            The optimized sequence, the number of iterations of the run, and whether
            the sequence meets the tolerance of every property
        """
        return (self.best_sequence, self.iteration,
                self._all_properties_within_tolerance(self._get_best_sequence_property_info()))

    def _copy_for_run(self, seed: int) -> 'SequenceOptimizer':
        """
        Make a copy of this optimizer for one of several runs that are made at the same
        time (see run).

        The copy has the settings, the starting sequence and the fixed positions of this
        optimizer, and it uses the same property objects (a run does not change them).
        Everything that changes during a run belongs to the copy. It starts without any
        evaluated sequences and has its own random numbers, so its run gives the sequence
        that an optimizer with the same settings and properties gives for this seed. The
        copy does not print anything (the progress of all runs is shown together).

        Parameters
        ----------
        seed : int
            The seed of the random numbers of the copy

        Returns
        -------
        SequenceOptimizer
            The copy
        """
        # What is not copied: the properties and the logger are used by all copies, the copy gets
        # its own random numbers below, and the sequences that were evaluated and the model of the
        # properties of an earlier run are left out.
        not_copied = {id(prop): prop for prop in self.properties}
        not_copied[id(self.logger)] = self.logger
        not_copied[id(self._rng)] = None
        not_copied[id(self._raw_property_cache)] = {}
        not_copied[id(self._sequence_id_map)] = {}
        if self._guided_model is not None:
            not_copied[id(self._guided_model)] = None
        # What was passed in as fixed_positions can be something that can not be copied (a generator,
        # for example). The copy gets the same positions as a list of indices or as a dict.
        if self._fixed_positions_spec is not None:
            not_copied[id(self._fixed_positions_spec)] = (
                sorted(self._fixed_indices) if self._fixed_needs_sequence else dict(self._fixed_map)
            )
        run_copy = copy.deepcopy(self, not_copied)
        run_copy.seed = seed
        run_copy._rng = random.Random(seed)
        run_copy._next_sequence_id = 0
        run_copy._cache_hits = 0
        run_copy._cache_misses = 0
        run_copy.verbose = False
        run_copy.debugging = False
        return run_copy

    def _run_copies(self, seeds: List[int], num_processes: int, show_progress: bool) -> List[Tuple[str, int, bool]]:
        """
        Make one sequence for every seed, each with a copy of this optimizer (see
        _copy_for_run). All runs are made at the same time.

        Parameters
        ----------
        seeds : list of int
            The seed of each run
        num_processes : int
            The number of worker processes that the runs are divided over. With 1, or if
            the optimizer can not be used in worker processes, they are made in this process.
        show_progress : bool
            Whether a progress bar is shown (only if verbose is on)

        Returns
        -------
        list of (str, int, bool)
            What each run ended with (see _result_of_run), in the order of the seeds
        """
        num_runs = len(seeds)
        # the data for the worker processes, if the runs are made in worker processes
        payloads = None
        num_processes = min(num_processes, num_runs)
        if num_processes > 1:
            # every process gets every num_processes-th run
            seed_groups = [seeds[start::num_processes] for start in range(num_processes)]
            payloads, reason = optimizer_many_runs.pickle_for_workers(self._copy_for_run(0), seed_groups)
            if payloads is None and self.verbose:
                self.logger.warning(f"The sequences are made in one process, because {reason}.")

        show_progress = show_progress and self.verbose
        # The bar counts the iterations of all runs. A run that stops early counts as all of its iterations.
        progress_bar = tqdm(
            total=num_runs * self.max_iterations,
            disable=not show_progress,
            bar_format='{l_bar}{bar}| [{elapsed}<{remaining}{postfix}]',
            leave=True,
        )
        last_refresh = [0.0]

        def report(iterations: int, finished: int) -> None:
            # the bar is drawn at most ten times per second
            now = time.perf_counter()
            if finished < num_runs and now - last_refresh[0] < 0.1:
                return
            last_refresh[0] = now
            progress_bar.n = iterations
            progress_bar.set_postfix_str(f'sequences finished: {finished}/{num_runs}', refresh=False)
            progress_bar.refresh()

        if not show_progress:
            report = None
        try:
            if payloads is not None:
                results = [None] * num_runs
                for start, results_of_process in enumerate(optimizer_many_runs.run_in_processes(payloads, report)):
                    results[start::num_processes] = results_of_process
            else:
                results = optimizer_many_runs.run_in_this_process(self, seeds, report)
        finally:
            progress_bar.close()
        return results

    def _make_several_sequences(self, num_sequences: int, num_processes: int) -> List[str]:
        """
        Make several different sequences at the same time (see run).

        Parameters
        ----------
        num_sequences : int
            The number of sequences
        num_processes : int
            The number of worker processes that the runs are divided over (1: this process)

        Returns
        -------
        list of str
            The sequences, which are all different
        """
        # Resolve fixed positions that were given as indices. A problem with them is found
        # here, before any run is started.
        self._resolve_fixed_positions()
        if self.verbose:
            self.logger.info(f"Making {num_sequences} sequences at the same time (target length: {self.target_length})...")

        results = self._run_copies([self._rng.getrandbits(64) for _ in range(num_sequences)], num_processes, show_progress=True)

        def repeated_sequences() -> List[int]:
            # the runs that ended with a sequence that a run before them also ended with
            seen = set()
            repeated = []
            for index, (sequence, _iterations, _within_tolerance) in enumerate(results):
                if sequence in seen:
                    repeated.append(index)
                seen.add(sequence)
            return repeated

        # Runs with different random numbers nearly always end with different sequences. A run that
        # ended with the sequence of another run is made again with new random numbers.
        repeated = repeated_sequences()
        attempts = 0
        while repeated and attempts < ATTEMPTS_FOR_DIFFERENT_SEQUENCES:
            attempts += 1
            new_results = self._run_copies([self._rng.getrandbits(64) for _ in repeated], 1, show_progress=False)
            for index, result in zip(repeated, new_results):
                results[index] = result
            repeated = repeated_sequences()
        if repeated:
            raise RuntimeError(
                f"Only {num_sequences - len(repeated)} of the {num_sequences} different sequences that were asked for "
                "could be made: the other runs ended with a sequence that another run had already made, also after "
                "they were made again with new random numbers. This happens if the starting sequence already meets "
                "every target (every run then returns it), or if very few sequences can meet the targets."
            )

        if self.verbose:
            iterations = [result[1] for result in results]
            satisfied_count = sum(1 for result in results if result[2])
            self.logger.info(f"\n\nOptimization complete!")
            self.logger.info(f"   Sequences made: {num_sequences}")
            self.logger.info(f"   Sequences with all properties satisfied: {satisfied_count}/{num_sequences}")
            if min(iterations) == max(iterations):
                self.logger.info(f"   Iterations of each run: {iterations[0]}")
            else:
                self.logger.info(f"   Iterations of each run: {min(iterations)} to {max(iterations)}")
        return [result[0] for result in results]
    
    def _clear_evaluation_cache(self) -> None:
        """Clear the evaluation cache (call when needed)"""
        if hasattr(self, '_raw_property_cache'):
            self._raw_property_cache.clear()
        self._best_sequence_property_info = None
        self._normalization_initialized = False
    
    def get_cache_statistics(self) -> Dict[str, Any]:
        """Get evaluation cache performance statistics"""
        total_requests = self._cache_hits + self._cache_misses
        hit_rate = self._cache_hits / total_requests if total_requests > 0 else 0.0
        
        return {
            'cache_hits': self._cache_hits,
            'cache_misses': self._cache_misses,
            'hit_rate': hit_rate,
            'cache_size': len(getattr(self, '_raw_property_cache', {})),
            'total_evaluations_saved': self._cache_hits
        }
    
    
