Using the SequenceOptimizer
==============================

GOOSE's ``SequenceOptimizer`` is a flexible tool for designing protein sequences that match user-defined target values. It uses stochastic optimization with adaptive scaling to explore sequence space and minimize the difference between calculated and target property values. You can simultaneously optimize toward arbitrary numbers of properties with individual weights, tolerances, and constraint types.

**IMPORTANT NOTE PLEASE READ**: GOOSE is an IDR design tool. **HOWEVER**, when using SequenceOptimizer, you can design anything you want. Thus, sequences are not guaranteed to be predicted to be disordered unless you specify the ``FractionDisorder`` property. 

Key Features of the New SequenceOptimizer
-----------------------------------------

The ``SequenceOptimizer`` has been completely rewritten to provide:

* **Adaptive Property Scaling**: Automatically adjusts optimization focus based on property convergence patterns and error magnitudes. This makes it easier to optimize toward properties with highly variable scales or difficult optimization landscapes.
* **Diverse Initial Sequences**: If you are generating a completely new sequence, you can specify the number of starting sequences to screen before optimization begins.
* **Flexible Constraint Types**: Support for exact matching, minimum thresholds, and maximum constraints for each specified property
* **Per-Property Tolerances**: Set individual error tolerances for each property, allowing fine-grained control
* **Advanced Convergence Detection**: Multiple convergence criteria including error tolerance, trend analysis, and stagnation detection
* **Performance Optimization**: Comprehensive caching, bounded cache size control, and batch property evaluation support for faster optimization
* **Arbitrary Number of Properties**: Optimize toward multiple instances of the same property. This was not previously supported.
* **Easier Property Value Setting**: For many of the properties, you can now set the target value using a sequence of interest rather than a numeric value. 
* **Match to arbitrary interaction matrices**: You can now optimize sequences to match arbitrary interaction matrices.
* **Linear Profiles for Values**: You can now set ``can_be_linear_profile=True`` for some properties and provide a sequence or list of target values. The optimizer will then attempt to match the profile along the values. 
* **Hard Composition Constraints**: ``aa_fraction_ranges`` can enforce hard per-residue or grouped composition targets or bounds during candidate generation, which is often faster and more reliable than treating composition as another soft optimization objective.
* **Population Diversity Controls**: ``elite_pool_size`` and ``parent_selection`` can retain multiple strong parent sequences instead of mutating only the current best sequence. This is off by default, and in our tests it made optimization slower (see the note under Advanced Configuration Options).
* **Reproducibility Controls**: Create a fresh optimizer with the same ``seed`` and inputs to repeat its random choices, including native mutations and shuffles. ``max_cache_size`` bounds cache growth.
* **Several Sequences at Once**: ``run(num_sequences=...)`` makes several different sequences for the same targets at the same time, and ``num_processes`` divides them over worker processes to use more than one core. ``num_processes`` also makes one run faster if its properties take long to calculate, such as interaction maps (see *Making Several Sequences at Once*).

Critical Differences between SequenceOptimizer and Create Functionality
-----------------------------------------------------------------------

The ``SequenceOptimizer`` represents a fundamentally different approach to sequence generation compared to the ``create`` module:

* **Flexibility vs. Speed**: ``SequenceOptimizer`` prioritizes extreme flexibility and handles complex multi-property optimization scenarios that would be difficult ``create``. However, for simple, well-defined property targets, ``create`` functions are typically faster.

* **Approximate vs. Exact Solutions**: ``SequenceOptimizer`` returns the best possible sequence within the optimization constraints and may not achieve exact target values. In contrast, ``create`` functions either generate sequences that exactly meet specifications or fail completely.

* **Extensibility**: Adding new properties to ``SequenceOptimizer`` requires only implementing a simple property class. Adding new functionality to ``create`` requires significant backend overhead.

* **Multi-Property Optimization**: ``SequenceOptimizer`` excels at balancing multiple competing properties simultaneously, while ``create`` functions typically handle individual properties or simple property combinations.

.. contents:: Table of Contents
   :local:
   :depth: 2

Quick Start Example
-------------------

Design a sequence of length 50 with a target hydrophobicity:

.. code-block:: python

    import goose
    from sparrow import Protein

    # Initialize optimizer with basic parameters
    optimizer = goose.SequenceOptimizer(
        target_length=50,
        max_iterations=1000,
        verbose=True
    )
    
    # Add hydrophobicity property with a tolerance
    optimizer.add_property(
        goose.Hydrophobicity, 
        target_value=0.5, 
        weight=1.0,
        tolerance=0.05  # Within 0.05 of the target
    )
    
    # Run optimization
    optimized_sequence = optimizer.run()
    
    # Analyze results
    final_protein = Protein(optimized_sequence)
    print(f"Optimized Sequence: {optimized_sequence}")
    print(f"Final Hydrophobicity: {final_protein.hydrophobicity:.3f}")
    print(f"Target Hydrophobicity: 0.5 ± 0.05")

**Explanation:**
- ``SequenceOptimizer(target_length=50, max_iterations=1000, verbose=True)``: Creates optimizer with sequence length, iteration limit, and progress reporting.
- ``add_property(..., tolerance=0.05)``: Adds hydrophobicity optimization that is satisfied when the hydrophobicity is within 0.05 of the target.
- ``run()``: Executes optimization with adaptive scaling and convergence detection.

**Advanced Quick Start with Multiple Properties:**

.. code-block:: python

    import goose

    optimizer = goose.SequenceOptimizer(target_length=100, verbose=True)
    
    # Exact hydrophobicity target
    optimizer.add_property(
        goose.Hydrophobicity, 
        target_value=2.4, 
        weight=1.0,
    )
    
    # Minimum disorder requirement
    optimizer.add_property(
        goose.FractionDisorder, 
        target_value=0.8, 
        weight=2.0,  # Higher weight = more important
        constraint_type='minimum',
        disorder_cutoff=0.5
    )
    
    # Maximum FCR constraint
    optimizer.add_property(
        goose.FCR, 
        target_value=0.3, 
        weight=1.5,
        constraint_type='maximum'
    )
    
    optimized_sequence = optimizer.run()

Property Classes Overview
-------------------------

All property classes support three constraint types and individual tolerances:

* **exact**: Minimize absolute difference from target (default)
* **minimum**: Penalize only when below target value
* **maximum**: Penalize only when above target value

.. note::

    ``AminoAcidFractions`` remains a soft optimization objective: the optimizer tries to improve it, but intermediate candidates may violate the target fractions. If you need hard composition bounds throughout optimization, use ``aa_fraction_ranges`` on ``SequenceOptimizer`` instead.

.. note::

    For ``MatchSequenceDisorder``, the constraint type is applied to the disorder at each position: ``minimum`` only penalizes positions that are less disordered than the target sequence, and ``maximum`` only penalizes positions that are more disordered.

    The properties that match an interaction matrix, a chemical fingerprint or folded domain surface interactions (``MatchSelfIntermap``, ``MatchIntermap``, ``ModifyAttractiveValues``, ``ModifyRepulsiveValues``, ``ModifyMatrixValues``, ``MatchArbitraryMatrix``, ``ChemicalFingerprint``, ``FDSurfaceEpsilon`` and ``FDSurfacePatchInteractions``) are optimized using how different the sequence is from the target, which is never below 0. Because a minimum of 0 would always be met, ``constraint_type='minimum'`` raises a ``ValueError`` for these properties unless a ``target_value`` above 0 is given.

To specify constraint type, use the ``constraint_type`` argument when adding a property:

.. code-block:: python
    
    # Exact target (default)
    optimizer.add_property(goose.Hydrophobicity, target_value=0.5, constraint_type='exact')
    
    # Minimum requirement
    optimizer.add_property(goose.FractionDisorder, target_value=0.8, constraint_type='minimum')

    # Maximum constraint
    optimizer.add_property(goose.FCR, target_value=0.3, constraint_type='maximum')

**Basic Properties**

+-------------------------------+-----------------------------------------------+------------------------------------------------+
| Property Class                | Description                                   | Key Arguments                                  |
+===============================+===============================================+================================================+
| Hydrophobicity                | Average hydrophobicity (0-9.0 scale)          | target_value, weight, constraint_type          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| FCR                           | Fraction of Charged Residues (0-1)            | target_value, weight, constraint_type          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| NCPR                          | Net Charge Per Residue (-1 to 1)              | target_value, weight, constraint_type          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| Kappa                         | Charge patterning parameter (0-1)             | target_value, weight, constraint_type          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| SCD                           | Sequence Charge Decoration                    | target_value, weight, constraint_type          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| SHD                           | Sequence Hydropathy Decoration                | target_value, weight, constraint_type          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| Complexity                    | Wootton-Federhen complexity                   | target_value, weight, constraint_type          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| ComputeIWD                    | Inverse Weighted Distance                     | residues (string, list, or tuple),             |
|                               |                                               | target_value, weight, constraint_type          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| AminoAcidFractions            | Target amino acid composition                 | target_fractions (dict), weight,               |
|                               |                                               | constraint_type                                |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| MatchingResidues              | Number of matching residues to target         | target_sequence, target_value, weight,         |
|                               |                                               | constraint_type                                |
+-------------------------------+-----------------------------------------------+------------------------------------------------+

**Ensemble Properties**

+-------------------------------+-----------------------------------------------+------------------------------------------------+
| Property Class                | Description                                   | Key Arguments                                  |
+===============================+===============================================+================================================+
| RadiusOfGyration              | Predicted radius of gyration (A)              | target_value, weight, constraint_type          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| EndToEndDistance              | Predicted end-to-end distance (A)             | target_value, weight, constraint_type          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+


**Disorder**

+-------------------------------+-----------------------------------------------+------------------------------------------------+
| Property Class                | Description                                   | Key Arguments                                  |
+===============================+===============================================+================================================+
| FractionDisorder              | Fraction of disordered residues (0-1)         | target_value, weight, constraint_type,         |
|                               |                                               | disorder_cutoff, device                        |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| MatchSequenceDisorder         | Match disorder profile of target sequence     | target_sequence, weight, constraint_type,      |
|                               |                                               | device                                         |
+-------------------------------+-----------------------------------------------+------------------------------------------------+

Both disorder properties predict disorder with MetaPredict on the CPU. To use a GPU, pass ``device`` when the
property is added: ``'mps'`` (the GPU of an Apple computer), ``'cuda'``, or ``'cuda:N'`` (the CUDA GPU with index N).

.. code-block:: python

    optimizer.add_property(goose.FractionDisorder, target_value=0.9, device='mps')

The CPU is the default because an optimization predicts a few sequences at a time, and a GPU takes time for every
call no matter how few sequences are in it. In a test on an Apple computer, 200 iterations with both disorder
properties took 1.9 seconds with the default and 31.8 seconds with ``device='mps'``. A GPU only pays off if hundreds
of sequences are predicted in one call (about 500 or more in tests). An optimization does not predict that many at
a time: with the default settings, at most 125 in an iteration when ``run(num_sequences=...)`` makes 25 or more
sequences. Disorder scores can differ by 0.0001 between devices, so a seed can give another sequence on another
device. An error is raised if the device is not available on your computer.


**Interaction Properties (Epsilon-based)**

+------------------------+----------------------------------------+-------------------------------------------+
| Property Class         | Description                            | Key Arguments                             |
+========================+========================================+===========================================+
|| MeanSelfEpsilon       || Self-interaction potential            || target_value, weight,                    |
||                       ||                                       || preloaded_model, constraint_type, model  |
+------------------------+----------------------------------------+-------------------------------------------+
|| MeanEpsilonWithTarget || Mean interaction with target sequence || target_value, target_sequence, weight,   |
||                       ||                                       || constraint_type, model, preloaded_model  |
+------------------------+----------------------------------------+-------------------------------------------+
|| ChemicalFingerprint   || Match chemical fingerprint to target  || target_sequence, target_value, weight,   |
||                       ||                                       || constraint_type, model, preloaded_model, |
||                       ||                                       || window_size                              |
+------------------------+----------------------------------------+-------------------------------------------+

**Matrix-based Interaction Properties**

+-------------------------------+-----------------------------------------------+------------------------------------------------+
| Property Class                | Description                                   | Key Arguments                                  |
+===============================+===============================================+================================================+
| MatchSelfIntermap             | Match self-interaction matrix                 | sequence, weight, constraint_type, model,      |
|                               |                                               | preloaded_model, inverse, window_size,         |
|                               |                                               | allow_matrix_resizing                          |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| MatchIntermap                 | Match interaction matrix with target          | sequence, target_sequence, weight,             |
|                               |                                               | constraint_type, model, preloaded_model,       |
|                               |                                               | window_size, allow_matrix_resizing             |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| ModifyAttractiveValues        | Modify attractive interactions                | sequence, target_sequence, multiplier,         |
|                               |                                               | weight, constraint_type, model,                |
|                               |                                               | preloaded_model, window_size                   |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| ModifyRepulsiveValues         | Modify repulsive interactions                 | interacting_sequence,                          |
|                               |                                               | target_interacting_sequence, multiplier,       |
|                               |                                               | weight, constraint_type, model,                |
|                               |                                               | preloaded_model, window_size                   |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| ModifyMatrixValues            | Modify both attractive and repulsive          | interacting_sequence,                          |
|                               |                                               | target_interacting_sequence,                   |
|                               |                                               | repulsive_multiplier, attractive_multiplier,   |
|                               |                                               | weight, constraint_type, model,                |
|                               |                                               | preloaded_model, window_size                   |
+-------------------------------+-----------------------------------------------+------------------------------------------------+

**Folded Domain Surface Properties**

+-------------------------------+-----------------------------------------------+------------------------------------------------+
| Property Class                | Description                                   | Key Arguments                                  |
+===============================+===============================================+================================================+
| FDMeanSurfaceEpsilon          | Mean surface epsilon for folded domains       | target_value, weight, constraint_type, model,  |
|                               |                                               | preloaded_model, path_to_pdb, probe_radius,    |
|                               |                                               | surface_thresh, sasa_mode, fd_start, fd_end,   |
|                               |                                               | preloaded_fd                                   |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| FDSurfaceEpsilon              | Surface epsilon interactions                  | repulsive_target, attractive_target, weight,   |
|                               |                                               | constraint_type, model, preloaded_model,       |
|                               |                                               | path_to_pdb, probe_radius, surface_thresh,     |
|                               |                                               | sasa_mode, fd_start, fd_end, preloaded_fd      |
+-------------------------------+-----------------------------------------------+------------------------------------------------+
| FDSurfacePatchInteractions    | Surface patch interaction analysis            | target_value, weight, constraint_type, model,  |
|                               |                                               | preloaded_model, path_to_pdb, probe_radius,    |
|                               |                                               | surface_thresh, sasa_mode, fd_start, fd_end,   |
|                               |                                               | preloaded_fd, patch_residues                   |
+-------------------------------+-----------------------------------------------+------------------------------------------------+

Optimizer Initialization and Basic Parameters
-------------------------------------------------

The ``SequenceOptimizer`` provides extensive control over the optimization process through initialization parameters. You can see additional parameters to change in the Advanced Optimizer Configuration section below.

**Basic Parameters:**

.. code-block:: python

    optimizer = goose.SequenceOptimizer(
        target_length=100,              # Required: target sequence length
        max_iterations=1000,            # Maximum optimization iterations
        verbose=True                   # Enable progress reporting
    )

**Mutation and Diversity Parameters:**

.. code-block:: python

    optimizer = goose.SequenceOptimizer(
        target_length=100,
        # Candidate generation
        num_candidates=5,               # Candidate sequences per iteration
        num_swap_candidates=1,          # Extra candidates per iteration that swap two positions
        enable_guided_candidates=True,  # Choose two candidates per iteration with a model of the properties
        num_starting_candidates=100,    # Number of initial sequences to screen
        min_mutations=1,                # Minimum mutations per candidate
        max_mutations=15,               # Maximum mutations per candidate
        mutation_ratio=10,              # Length divisor for mutation calculation
        elite_pool_size=1,              # Keep top-K parent sequences (1 = only the current sequence)
        parent_selection='weighted',    # weighted, uniform, or best
        
        # Shuffling for diversity
        enable_shuffling=True,          # Enable sequence shuffling
        shuffle_frequency=50,           # Shuffle every N iterations
        global_shuffle_probability=0.4, # Probability of global vs local shuffle
        shuffle_window_size=15          # Window size for local shuffling
    )


Each iteration, the optimizer tries ``num_candidates`` sequences (the current sequence and mutations of it) and
``num_swap_candidates`` sequences in which the residues at two positions are swapped. A swap keeps the
composition of the sequence, so it can change properties that depend on the order of the residues (kappa, SCD,
SHD, linear profiles) without changing the properties that only depend on the composition (FCR, NCPR,
hydrophobicity). Set ``num_swap_candidates=0`` to turn swaps off.

**Guided candidates:**

By default, two of the ``num_candidates`` sequences of an iteration are not random mutations. They are chosen with
a model of the properties, which the optimizer fits to the sequences that it has already evaluated in the run (the
starting sequences first, then the candidates of every iteration). The model is a straight-line fit of the value
of each property against the number of each amino acid in the sequence. It predicts how every substitution of one
amino acid by another changes every property. One candidate gets a substitution that is predicted to bring the
sequence closer to the targets, and one gets a series of up to 10 of them. The other candidates stay random.

- The model only uses the numbers that the properties return, so it works for every property, including a
  ``CustomProperty``. No extra sequences are evaluated for it.
- A property that does not follow from the composition (kappa, for example, depends on the order of the residues)
  is not predicted. The optimizer checks what the model predicted against the candidates that it evaluates, and
  stops using the model for a property that it predicts badly. If no substitution is predicted to help, the two
  candidates are swaps of two positions.
- ``aa_fraction_ranges`` and ``fixed_positions`` apply to these candidates as to every other candidate.

In tests on 29 optimization problems, guided candidates lowered the number of iterations for 21 of them (for most
of those to between a half and a thirtieth) and raised it for none, and more runs reached their tolerances (1730
against 1671 of 1740). A run with a radius of gyration target needed 5 iterations instead of 26 on average.

There are two things to know about them:

- They add 0.03 to 0.15 ms to an iteration (more with more properties). A run that uses all of its iterations
  with properties that are quick to calculate takes longer because of that: about a quarter longer with four such
  properties, and between 4% and 48% longer in tests. This is a run that can not reach its targets, or a run
  without tolerances whose targets can not be met exactly (kappa, for example). If ``numba`` is installed (see
  the installation instructions), the substitutions are chosen with compiled code. That gives the same sequences
  and takes back between a tenth and a half of the extra time: about a tenth with four properties that are quick
  to calculate, and about half with six or seven. The same runs took up to 30% longer in tests. A run without
  tolerances whose targets can be met exactly (an FCR, NCPR or hydropathy that the length allows) now usually
  stops after a few iterations, because the guided candidates find the exact composition.
- A sequence needs fewer mutations to reach its targets, so it stays closer to the sequence that the run started
  from. The sequences from different runs use somewhat fewer different amino acids (14.9 against 16.0 on average in
  the tests), and runs that start from the same sequence (``set_initial_sequence``) give sequences that are more
  alike.

Set ``enable_guided_candidates=False`` to make every candidate at random. Guided candidates are not used if
``aa_fraction_ranges`` fixes the composition completely, because they always change the composition.

**Setting Initial Sequences:**

.. code-block:: python

    # Start from a specific sequence
    initial_seq = "MGSWAEFKQRLAAIKTRLQALGSQAGKKDAE" * 3  # length = 96
    optimizer = goose.SequenceOptimizer(target_length=len(initial_seq), verbose=True)
    optimizer.set_initial_sequence(initial_seq)
    
    # The optimizer starts from this sequence. How properties are weighed against
    # each other does not depend on how close the sequence already is to each target.

If ``aa_fraction_ranges`` is set, any sequence passed to ``set_initial_sequence()`` must already satisfy those hard composition targets or bounds.

Hard Composition Constraints During Optimization
------------------------------------------------

If you want composition to act as a hard constraint on every generated candidate, use ``aa_fraction_ranges`` on the optimizer itself rather than the ``AminoAcidFractions`` property.

Overlapping residue groups share the same residue counts. If no integer
composition satisfies all group bounds and fixed residues, GOOSE raises an
error.

Each ``aa_fraction_ranges`` value can be either:

- a single numeric target fraction, such as ``'G': 0.10``
- a lower/upper bound pair, such as ``'A': (0.05, 0.15)``

.. code-block:: python

    optimizer = goose.SequenceOptimizer(
        target_length=100,
        aa_fraction_ranges={
            'G': 0.00,                  # Exact target: no glycines
            'A': (0.05, 0.15),          # Alanine fraction between 5% and 15%
            ('W', 'F', 'Y'): 0.05,      # Exact target: 5% total aromatics
            'DE': (0.10, 0.30),         # D + E acidic fraction between 10% and 30%
        },
        verbose=True,
    )

    optimizer.add_property(goose.FCR, target_value=0.2, tolerance=0.01)
    optimized_sequence = optimizer.run()

Supported key formats for ``aa_fraction_ranges`` are:

- single-letter strings, for per-residue constraints: ``'A': 0.10`` or ``'A': (0.05, 0.15)``
- multi-letter strings, for grouped constraints: ``'WFY': 0.05`` or ``'WFY': (0.05, 0.15)``
- tuples, lists, sets, or frozensets of residue letters: ``('W', 'F', 'Y'): 0.05`` or ``('W', 'F', 'Y'): (0.05, 0.15)``

Supported value formats for ``aa_fraction_ranges`` are:

- a single numeric fraction, interpreted as an exact target before count conversion
- a 2-item ``(low, high)`` pair

Behavior notes:

- These are hard constraints on generated initial candidates, mutation proposals, and emergency-diversity seeds.
- Shuffling is always safe because it preserves composition.
- Per-residue entries constrain individual amino acids; grouped entries constrain the sum of those amino acids.
- Constraints are checked as integer counts derived from ``target_length``.
- A ``(low, high)`` range allows the counts that keep the fraction inside of the range. For example, ``(0.05, 0.15)`` with ``target_length=50`` allows 3 to 7 residues.
- Scalar targets are treated as ``(value, value)`` before count conversion. If ``value * target_length`` is not an integer, the optimizer uses the tightest feasible count window around that target. The same is done for a range that no count fits inside of.

Holding Specific Residues Constant
-----------------------------------

Use ``fixed_positions`` to pin individual sequence positions so they never change, while the rest of the sequence is optimized toward your targets. This is useful for preserving a binding motif, a phosphosite, catalytic residues, or fixed termini.

There are two ways to specify it.

**1. As a** ``{index: residue}`` **mapping.** Self-contained, so no starting sequence is needed:

.. code-block:: python

    optimizer = goose.SequenceOptimizer(target_length=100, verbose=True)
    optimizer.fixed_positions = {0: 'M', 45: 'W', 46: 'W', -1: 'K'}

    # or, more typically, at construction:
    optimizer = goose.SequenceOptimizer(
        target_length=100,
        fixed_positions={0: 'M', 45: 'W', 46: 'W', -1: 'K'},
        verbose=True,
    )
    optimizer.add_property(goose.FCR, target_value=0.3, tolerance=0.01)
    optimized_sequence = optimizer.run()
    # optimized_sequence[0] == 'M', [45] == 'W', [46] == 'W', [-1] == 'K'

**2. As an iterable of indices**, taking the residues from your starting sequence. This is the natural form for "keep these positions of my sequence, change everything else":

.. code-block:: python

    starting_sequence = "MGSWAEFKQRLAAIKTRLQALGSQAGKKDAE" * 3

    optimizer = goose.SequenceOptimizer(
        target_length=len(starting_sequence),
        fixed_positions=[0, 3, 17, 42],     # or range(10, 21) for a contiguous motif
        verbose=True,
    )
    optimizer.set_initial_sequence(starting_sequence)
    optimizer.add_property(goose.Hydrophobicity, target_value=3.5, tolerance=0.05)
    optimized_sequence = optimizer.run()

    # These positions still hold their original residues:
    assert all(optimized_sequence[i] == starting_sequence[i] for i in [0, 3, 17, 42])

Behavior notes:

- Indices are 0-based and may be negative, counted from the end (``-1`` is the last residue).
- At least one position must remain free.
- The constraint is hard and applies to every candidate-producing path: initial seed generation, point and multi mutations, shuffling, composition-preserving swaps, the normalization reference sequence, and the emergency-diversity seeds used to escape stagnation. The optimizer explores only the free positions, so the returned sequence is guaranteed to carry the fixed residues.
- The mapping form takes precedence over a starting sequence. If you supply both and they disagree at a pinned index, the mapping wins and the starting sequence is stamped to match (logged as a warning when ``verbose=True``).
- The iterable form requires ``set_initial_sequence()``; calling ``run()`` without one raises a ``ValueError``.
- ``fixed_positions`` combines with ``aa_fraction_ranges``. The fixed residues count toward the composition bounds, and the two constraints are checked for joint feasibility when the optimizer is constructed, so conflicts raise immediately rather than failing to converge.
- Enabling ``fixed_positions`` routes mutation through pure-Python primitives instead of the Cython ones, so runs are somewhat slower. Both honor the ``seed`` argument.
- ``get_fixed_positions()`` returns the resolved ``{index: residue}`` map, or ``None`` if the constraint is not in use.

Because fixed positions reduce the search space, very tight constraints can make some targets unreachable. If a target that is normally easy stops converging, try pinning fewer positions or relaxing the tolerance.

Making Several Sequences at Once
--------------------------------

``run()`` makes one sequence. To get several different sequences for the same targets, pass ``num_sequences``:

.. code-block:: python

    optimizer = goose.SequenceOptimizer(target_length=100, verbose=True)
    optimizer.add_property(goose.RadiusOfGyration, target_value=26.0, tolerance=0.3)
    optimizer.add_property(goose.FCR, target_value=0.3, tolerance=0.005)

    sequences = optimizer.run(num_sequences=20)   # a list of 20 different sequences

Each sequence is made by its own run, with its own random numbers, as if ``run()`` was called 20 times. The runs
are made at the same time, and the candidates of all runs are calculated in one call. How much time that saves
depends on the properties:

- For the properties that use a network (``RadiusOfGyration``, ``EndToEndDistance``, ``FractionDisorder``,
  ``MatchSequenceDisorder``), predicting many sequences in one call is much faster for each sequence than
  predicting a few. In tests with 10 to 100 sequences, runs that stopped at their tolerances were 1.4 to 1.6 times
  as fast as calling ``run()`` once for every sequence, and runs that used all of their iterations 2.5 to 2.7 times.
- For all other properties it makes no difference in time (0.99 to 1.07 times as fast in tests), because the same
  number of sequences is calculated either way.

**Using more than one core:**

``num_processes`` divides the runs over worker processes, which helps with every property:

.. code-block:: python

    import goose

    # the sequence whose interaction map the new sequences should have
    my_sequence = 'MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAA'

    if __name__ == '__main__':
        optimizer = goose.SequenceOptimizer(target_length=len(my_sequence), verbose=True)
        optimizer.add_property(goose.MatchSelfIntermap, target_sequence=my_sequence, tolerance=0.1)

        sequences = optimizer.run(num_sequences=12, num_processes=6)

In tests on a computer with 6 fast cores (the time to start the processes is included):

- 100 sequences with seven properties that used all 1,000 iterations took 69 seconds one after the other and
  16 seconds with ``num_processes=6``.
- 40 sequences with a radius of gyration target that used all 1,000 iterations took 115 seconds one after the
  other, 44 seconds with ``num_sequences`` alone, and 13 seconds with ``num_processes=6``.
- 12 sequences with ``MatchSelfIntermap`` (1,000 iterations each) took 217 seconds one after the other, 43 seconds
  with ``num_processes=6`` and 26 seconds with ``num_processes=12`` (the computer has 12 slower cores as well).

Things to know about worker processes:

- Starting them takes 3 to 4 seconds for every call of ``run()``, because each process imports GOOSE. They only
  pay off if making the sequences takes longer than about 5 seconds in total (100 sequences that took half a
  second one after the other took 3.7 seconds with ``num_processes=6``).
- Each process needs about 0.6 GB of memory.
- GOOSE's own disorder properties predict on the CPU unless they are given a ``device`` (see the table of
  disorder properties above), and GOOSE does not choose the device of a ``CustomProperty`` of yours. A property that runs
  a network on a GPU (``cuda`` or ``mps``) is loaded onto the GPU by every worker process, and all processes then
  share that one GPU. That takes much more memory and saves little time. In tests with a property that embeds
  the candidates with STARLING on the GPU of a Mac (6 sequences), 6 processes needed 25 GB where one process
  needed 4 GB, and were 1.1 to 1.2 times as fast as one process. For such a property, use ``num_sequences``
  without ``num_processes``, and give the property a ``calculate_raw_value_batch`` (see the batch calculation of
  a ``CustomProperty`` below), so that the candidates of all runs go to the GPU in one call (the 6 sequences were
  then made 2.0 times as fast as one after the other).
- In a script, the code that uses GOOSE must be under ``if __name__ == '__main__':`` as in the example. Every
  worker process imports the script, and without that line it would run the whole script again (GOOSE raises an
  error that says so). This is not needed in a notebook.
- A property that you define in a notebook or an interactive session can not be found by the worker processes,
  and an epsilon property with a ``preloaded_model`` can not be sent to them. The sequences are then made in one
  process (a message says why if ``verbose`` is on). A ``CustomProperty`` that is defined in a file that can be
  imported works in worker processes.
- Never more processes are used than there are sequences. For one sequence, ``num_processes`` works in another
  way (see below).

**More than one core for one sequence:**

``num_processes`` can also be used without ``num_sequences``. There is then one run, which stays in the process
that called ``run()``, and the worker processes calculate the properties of the candidates of each iteration:

.. code-block:: python

    if __name__ == '__main__':
        optimizer = goose.SequenceOptimizer(target_length=len(my_sequence), verbose=True)
        optimizer.add_property(goose.MatchSelfIntermap, target_sequence=my_sequence, tolerance=0.1)

        sequence = optimizer.run(num_processes=6)

The run makes the same sequence as without ``num_processes``. Whether it is faster depends on how long the
properties take to calculate for one sequence:

- It helps for properties that take long for every sequence. Those are the interaction properties (for a
  sequence of 100 residues, ``MeanSelfEpsilon`` and ``MeanEpsilonWithTarget`` took 1.3 milliseconds in tests,
  ``MatchSelfIntermap`` 3.5 and ``ChemicalFingerprint`` 17) and any ``CustomProperty`` of yours that is slow.
- It does not help for properties that take microseconds (hydropathy, FCR, NCPR, SCD and complexity took 4 to 6
  microseconds, SHD 89), or for the properties that are calculated for all candidates in one call (kappa, the
  properties that use a network, and a ``CustomProperty`` with ``calculate_in_batch = True``). Those stay in the
  process of the run, so a run with only such properties does not start worker processes.
- GOOSE times the properties at the start of the run, and only starts worker processes if they would save time. A
  run with fast properties therefore takes as long with ``num_processes`` as without it.
- A run uses at most one worker process for every new candidate of an iteration. With the default settings that
  is 5 (``num_candidates - 1 + num_swap_candidates``), so a higher ``num_processes`` makes no difference unless
  those settings are raised.
- The run does not wait for the worker processes. It calculates everything itself for the 3 to 4 seconds that
  they need to start, and they are not started for a run that can not take longer than about 5 seconds.
- With ``verbose``, the last lines of the run say how many worker processes were used, or why none were.
- The things to know about worker processes above (memory, scripts, notebooks) are the same here.

In tests on the same computer (the time to start the processes is included, and every run made the same sequence
with and without ``num_processes``):

- One run with ``MatchSelfIntermap`` (102 residues, 1,000 iterations) took 17.8 seconds without ``num_processes``,
  12.6 seconds with ``num_processes=2``, 9.6 seconds with 3 and 6.8 seconds with 6. A longer run gains more,
  because the seconds in which the worker processes start are a smaller part of it: with 4,000 iterations it took
  72.8 seconds without and 19.3 seconds with ``num_processes=6``.
- The same run with a radius of gyration and an FCR target as well took 21.9 seconds without and 7.4 seconds with
  ``num_processes=6``.
- Runs with ``MeanSelfEpsilon`` or ``MeanEpsilonWithTarget`` (100 residues, 1,000 iterations) took 8.0 seconds
  without and 4.7 seconds with ``num_processes=6``.
- Runs for which no worker processes were started took the same time with ``num_processes=6`` as without it
  (within 1% in 8 tests): six with fast properties, and two with ``MatchSelfIntermap`` that take less than 5
  seconds (50 residues, or 100 iterations).
- With more candidates in an iteration, a run uses more worker processes. The ``MatchSelfIntermap`` run with
  ``num_candidates=16`` and ``num_swap_candidates=2`` used 17 of them with ``num_processes=18`` and took 9.4
  seconds (59.8 seconds without ``num_processes``). Compared to the default settings with ``num_processes=6``,
  it evaluated 3.4 times as many candidates in 1.4 times the time, and its error after 1,000 iterations was 11%
  lower on average (3 runs each). These settings change which sequence a seed gives.

To make several sequences for the same targets, use ``num_sequences`` together with ``num_processes`` instead of
calling ``run(num_processes=...)`` for every sequence. Every worker process then makes whole runs, which uses the
cores better: 12 sequences with ``MatchSelfIntermap`` took 26 seconds that way with ``num_processes=12``, and
would take 82 seconds as 12 calls of ``run(num_processes=6)`` (6.8 seconds each).

**What you get back:**

- The sequences are always different from each other. Sequences of different runs have little in common (6 to
  10% of their positions were the same in tests; two random sequences have 5%), unless a starting sequence was
  set (``set_initial_sequence``): the runs then all start from it, and 45% of the positions were the same.
- If a run ends with the sequence of another run, it is made again with new random numbers. If there are still
  fewer than ``num_sequences`` different sequences after that, a ``RuntimeError`` is raised. This happens if the
  starting sequence already meets every target, because every run then returns it.
- An optimizer with a ``seed`` makes the same sequences every time a script is run. They do not depend on
  ``num_processes``, with one exception: the values of a property that uses a network can differ in the last
  digits with the number of sequences that are predicted at once, so now and then a sequence is a different
  one with another ``num_processes``.
- The attributes of the optimizer that describe a run (``best_sequence``, ``iteration``, ...) are not changed,
  and the progress of all runs is shown in one bar.

Multiple Properties, Weights, and Tolerances
--------------------------------------------

Properties have different units and very different numbers (an FCR error of 0.1 is
large, an SCD error of 0.1 is small), so their raw errors can not be added up as
they are. The optimizer divides the raw error of every property by a scale:

- If the property has a ``tolerance``, the scale is the tolerance. Being two
  tolerances away from the target counts the same for every property.
- If the property has no tolerance, the scale is how much a single mutation
  typically changes the property. This is estimated at the start of ``run()``
  from 50 mutations of a starting candidate.

The ``tolerance`` is an absolute error in the units of the property (``tolerance=0.05``
for hydrophobicity means within 0.05 of the target, not within 5%). Setting a tolerance
for every property is recommended: it tells the optimizer how precise each property
needs to be, and it lets the optimizer stop as soon as every property is close enough.
Because of the scales, the result does not depend on the units that a custom property
uses, as long as its target and tolerance are in the same units.

The returned sequence prioritizes meeting every property's stopping tolerance.
Among candidates with the same feasibility, the saved best sequence minimizes
the sum of ``weight * raw_error / scale`` across all properties. A candidate meeting
every tolerance cannot be replaced at the end by an infeasible candidate with
a smaller total error. This also applies when early stopping is disabled;
if no candidate meets all tolerances, the best saved approximation is returned.

The optimizer excels at balancing multiple competing properties simultaneously. Each property can have individual weights, tolerances, and constraint types:

.. code-block:: python

    import goose
    from sparrow import Protein

    # Create optimizer with advanced parameters
    optimizer = goose.SequenceOptimizer(
        target_length=100, 
        max_iterations=2000,
        verbose=True
    )

    # Critical property - must be close to target
    optimizer.add_property(
        goose.FractionDisorder, 
        target_value=0.85, 
        weight=3.0,                    # High importance
        tolerance=0.02,                # Very strict tolerance (within 0.02)
        constraint_type='minimum'  # Must be at least 85% disordered
    )

    # Important but flexible property
    optimizer.add_property(
        goose.FCR, 
        target_value=0.4, 
        weight=2.0,                    # Medium-high importance
        tolerance=0.05,                # FCR within 0.05 of the target
    )

    # Secondary property - more flexible
    optimizer.add_property(
        goose.NCPR, 
        target_value=-0.1, 
        weight=1.0,                    # Lower importance
        tolerance=0.1                 # NCPR within 0.1 of the target - quite flexible
    )

    # Compositional constraint
    optimizer.add_property(
        goose.AminoAcidFractions,
        target_fractions={'G': 0.15, 'P': 0.10, 'S': 0.12},
        weight=1.5,
        tolerance=0.03                # Sum of the fraction errors within 0.03
    )

    # Run optimization
    optimized_sequence = optimizer.run()

    # Analyze results
    final_protein = Protein(optimized_sequence)
    print(f"Optimized Sequence: {optimized_sequence}")
    print(f"Final FCR: {final_protein.FCR:.3f} (target: 0.4 ± 0.05)")
    print(f"Final NCPR: {final_protein.NCPR:.3f} (target: -0.1 ± 0.1)")
    fracs=final_protein.amino_acid_fractions
    print(f"Final fractions: G = {fracs['G']:.3f}, P = {fracs['P']:.3f}, S = {fracs['S']:.3f},")    


Custom Properties
-----------------

Creating custom properties is straightforward by subclassing ``CustomProperty``. The new system supports all constraint types and tolerances automatically:

.. code-block:: python

    import goose
    from goose.backend.optimizer_properties import CustomProperty, ConstraintType
    import sparrow

    class AlanineCount(CustomProperty):
        """Count the number of alanine residues in the sequence."""
        
        def __init__(self, target_value: float, weight: float = 1.0, 
                     constraint_type: ConstraintType = ConstraintType.EXACT):
            super().__init__(
                target_value=target_value,
                weight=weight,
                constraint_type=constraint_type,
            )
        
        def calculate_raw_value(self, protein: 'sparrow.Protein') -> float:
            """Calculate the raw property value (before constraint application)."""
            return float(protein.sequence.count('A'))

    class MotifCount(CustomProperty):
        """Count occurrences of a specific motif in the sequence."""
        
        def __init__(self, motif: str, target_value: float, weight: float = 1.0,
                     constraint_type: ConstraintType = ConstraintType.EXACT):
            super().__init__(
                target_value=target_value,
                weight=weight,
                constraint_type=constraint_type,
            )
            self.motif = motif
        
        def get_init_args(self) -> dict:
            """Override to include motif parameter for serialization."""
            return {
                "motif": self.motif,
                "target_value": self.target_value,
                "weight": self.weight,
                "constraint_type": self.constraint_type.value
            }
        
        def calculate_raw_value(self, protein: 'sparrow.Protein') -> float:
            sequence = protein.sequence
            count = 0
            start = 0
            while True:
                pos = sequence.find(self.motif, start)
                if pos == -1:
                    break
                count += 1
                start = pos + 1
            return float(count)

**Using Custom Properties:**

.. code-block:: python

    # Create optimizer
    optimizer = goose.SequenceOptimizer(target_length=100, verbose=True)

    # Add custom properties with different constraint types
    optimizer.add_property(
        AlanineCount, 
        target_value=12.0, 
        weight=1.0,
        constraint_type='exact',
        tolerance=1.0  # Allow ±1 alanine
    )

    optimizer.add_property(
        MotifCount,
        motif="GPG",
        target_value=3.0,  # Want exactly 3 GPG motifs
        weight=2.0,
        constraint_type='exact',
        tolerance=0.0  # Must be exact
    )

    # Standard properties
    optimizer.add_property(
        goose.FractionDisorder,
        target_value=0.8,
        weight=3.0,
        constraint_type='minimum',
    )

    # Run optimization
    optimized_sequence = optimizer.run()

    # Analyze results
    final_protein = sparrow.Protein(optimized_sequence)
    print(f"Optimized Sequence: {optimized_sequence}")
    print(f"Alanine count: {optimized_sequence.count('A')}")
    print(f"GPG motifs: {optimized_sequence.count('GPG')}")

**Implementing Batch Calculation for Performance (Optional):**

For properties that benefit from batch processing (e.g., using external APIs or vectorized operations), 
you can enable batch calculation by setting the ``calculate_in_batch`` class attribute and implementing 
``calculate_raw_value_batch()``:

.. code-block:: python

    import numpy as np
    from goose.backend.optimizer_properties import CustomProperty
    import sparrow

    class VectorizedHydrophobicity(CustomProperty):
        """Example property with batch calculation support."""
        
        calculate_in_batch = True  # Enable batch processing
        
        def __init__(self, target_value: float, weight: float = 1.0):
            super().__init__(target_value=target_value, weight=weight)
        
        def calculate_raw_value(self, protein: 'sparrow.Protein') -> float:
            """Single sequence calculation (fallback)."""
            return protein.hydrophobicity
        
        def calculate_raw_value_batch(self, proteins: list) -> list:
            """
            Batch calculation for multiple proteins (more efficient).
            
            Parameters
            ----------
            proteins : list of sparrow.Protein
                List of protein instances to calculate
                
            Returns
            -------
            list of float
                List of calculated property values
            """
            # Example: Use vectorized operations for efficiency. This is not actually faster
            return [p.hydrophobicity for p in proteins]

.. note::
   **When to Use Batch Calculation:**
   
   - When calling external APIs that support batch processing (e.g., metapredict or other predictors that support batches)
   - When using vectorized NumPy operations across multiple sequences
   - When property calculation has expensive setup costs that can be amortized
   
   **Performance Impact:**

   - ``Kappa``, ``RadiusOfGyration``, ``EndToEndDistance``, ``MatchSequenceDisorder`` and ``FractionDisorder`` use batch calculation
   - Values from a batch can differ slightly from the values for one sequence at a time: by up to about 0.000005 for kappa,
     0.00002 for the radius of gyration and end-to-end distance, and 0.0001 for a disorder score. The optimizer uses the batch values.
   - If you subclass one of these properties and change ``calculate_raw_value()``, your version is used (one sequence at a time)
   - Not all properties benefit from batch calculation
   - Single-sequence calculation is used as fallback when batch is unavailable


.. note::

    **Best Practices for Custom Properties**

    - Always implement ``calculate_raw_value()`` instead of ``calculate()``
    - Pass base-class arguments to ``super().__init__()`` by keyword for clarity and forward compatibility
    - Use ``get_init_args()`` if your property has additional parameters
    - The base class automatically handles constraint types and tolerances
    - Optionally implement batch calculation for performance with ``calculate_in_batch = True``
    - Batch calculation is automatically used when available if ``calculate_in_batch`` is True; fallback is single-sequence mode

Advanced Optimizer Configuration    
---------------------------------

Below are additional parameters to customize the optimization process. You can set these during initialization or modify them later using dedicated methods.
The default parameter values are chosen to provide robust performance across a wide range of scenarios. However, you can adjust them to better suit your specific optimization needs.

**Convergence and Tolerance Controls:**

.. code-block:: python

    optimizer = goose.SequenceOptimizer(
        target_length=100,
        # Error tolerance stopping
        error_tolerance=1e-6,           # Tolerance for properties added without their own tolerance
        enable_error_tolerance=True,    # Enable error tolerance early stopping
        
        # Convergence detection
        convergence_tolerance=1e-4,     # Convergence criterion for early stopping
        convergence_window=20,          # Number of recent iterations to check
        enable_early_convergence=False, # Enable early stopping on convergence
        convergence_patience=20,        # Wait iterations after convergence
        
        # Stagnation detection
        stagnation_threshold=25,        # Iterations before considering stagnant
        stagnation_improvement_threshold=0.005  # Not used by the optimizer at the moment
    )


**Adaptive Scaling Parameters:**

.. code-block:: python

    optimizer = goose.SequenceOptimizer(
        target_length=100,
        # Adaptive scaling control
        enable_adaptive_scaling=True,   # Enable adaptive property scaling
        max_distance_factor=3.0,        # Maximum scaling based on distance
        distance_offset=0.2,            # Offset for distance calculation
        boost_factor=2.0,               # Factor to boost underperforming properties
        scale_momentum=0.5,             # Momentum for scale smoothing (0-1)
        scale_learning_rate=0.5,        # Learning rate for scale updates (0-1)
        min_scale=0.1,                  # Minimum allowed property scale
        max_scale=8.0,                  # Maximum allowed property scale
        
        # Thresholds for adaptive behavior
        low_contribution_threshold=0.15, # Threshold for low-contributing properties
        high_error_threshold=0.05,      # Threshold for high-error properties
        stagnation_multiplier=1.0       # Multiplier for stagnation response
    )

**Stagnation Recovery and Multi-Objective Controls:**

.. code-block:: python

    optimizer = goose.SequenceOptimizer(
        target_length=100,
        enforce_raw_monotonicity=False,  # Allow weighted trade-offs by default
        raw_monotonicity_slack=0.05,     # If monotonicity is enabled, allow 5% slack
        scale_freeze_window=25,          # Freeze adaptive scaling after recovery
        max_norm_boost=100.0,            # Cap on recovery-only normalization boosts
        norm_boost_decay=0.95,           # Decay recovery boosts after progress resumes
        recompute_norm_on_emergency=True,
        improvement_trend_threshold=-0.0001, # Relative error trend above which a property counts as not improving
        stagnation_boost_factor=2.0,
    )

**Population, Reproducibility, and Cache Parameters:**

.. code-block:: python

    optimizer = goose.SequenceOptimizer(
        target_length=100,
        # History tracking
        improvement_history_size=20,    # Recent improvements per property
        error_history_size=50,          # Recent error values to store

        # Trend analysis
        min_trend_samples=5,            # Minimum samples for trend calculation

        # Population diversity and reproducibility
        elite_pool_size=1,              # More than 1 keeps multiple parent sequences
        parent_selection='weighted',    # weighted, uniform, or best
        seed=1,                         # Reproducible optimizer random state
        max_cache_size=1000,            # Bound evaluation-cache growth

        # Progress reporting
        update_interval=10,             # Update progress every N iterations
        debugging=False
    )

.. note::

    ``elite_pool_size`` values above 1 divide the iterations between several parent sequences. In tests on 25 optimization problems (30 runs each), pool sizes of 3 and 5 solved fewer problems within 1,000 iterations than the default of 1 (577 and 590 of 750 runs, against 651) and needed more iterations. Leave it at 1 unless you have a reason to try it.

**Dynamic Configuration Methods:**

You can modify convergence and error tolerance settings after initialization:

.. code-block:: python

    # Configure convergence detection
    optimizer.configure_convergence(
        tolerance=1e-5,                 # New convergence tolerance
        window=30,                      # New convergence window
        enable_early_stopping=True,     # Enable early stopping
        patience=15                     # New patience value
    )
    
    # Configure error tolerance
    optimizer.configure_error_tolerance(
        tolerance=1e-7,                 # New error tolerance
        enable=True                     # Enable/disable error tolerance stopping
    )
    
    # Get convergence information
    convergence_info = optimizer.get_convergence_info()
    print(f"Convergence status: {convergence_info}")

    # Inspect cache behavior
    cache_stats = optimizer.get_cache_statistics()
    print(f"Cache hit rate: {cache_stats['hit_rate']:.1%}")



Troubleshooting and Optimization Tips
-------------------------------------

**Optimization Not Converging**

*Symptoms*: Error plateaus at high values, properties far from targets

*Solutions*:

- **Increase iterations**: ``max_iterations=5000`` or higher for complex problems
- **Enable adaptive scaling**: ``enable_adaptive_scaling=True`` (default)
- **Increase diversity**: ``shuffle_frequency=25``, ``num_candidates=10``
- **Add a second swap candidate**: ``num_swap_candidates=2`` when targets that depend on the order of the residues (kappa, SCD, SHD, linear profiles) are hard to reach
- **Screen more starting sequences**: ``num_starting_candidates=1000`` gives a better start, which saves iterations on hard problems (it costs more than it saves on easy ones)
- **Use hard composition bounds when appropriate**: ``aa_fraction_ranges`` removes composition-violating candidates before they are evaluated
- **Check target compatibility**: Ensure properties don't fundamentally conflict
- **Use tolerances**: Set reasonable ``tolerance`` values for each property
- **Verify constraint types**: Make sure you're using appropriate constraints

**Slow Optimization Performance**

*Symptoms*: Optimization takes too long, high memory usage

*Solutions*:

- **Reduce candidates**: ``num_candidates=3`` for faster iterations (default is 5)
- **Disable expensive features**: ``enable_adaptive_scaling=False``, ``enable_shuffling=False``
- **Use stricter early stopping**: ``error_tolerance=1e-4``, ``enable_early_convergence=True``
- **Optimize caching**: Check cache hit rate with ``get_cache_statistics()``
- **Bound cache growth**: Lower ``max_cache_size`` when exploring many large candidate sets
- **Pre-load models**: Use ``preloaded_model`` for epsilon properties
- **Make several sequences in one call**: ``run(num_sequences=...)`` is faster than calling ``run()`` for every
  sequence if a property uses a network, and ``num_processes`` uses more than one core (see *Making Several
  Sequences at Once*)
- **Use more than one core for one sequence**: ``run(num_processes=...)`` makes a run faster if its properties
  take long to calculate for every sequence, such as ``MatchSelfIntermap`` (see *More than one core for one
  sequence* under *Making Several Sequences at Once*)

**Property Conflicts and Balancing**

*Symptoms*: Some properties optimize while others get worse

*Solutions*:

- **Adjust weights**: Higher weight = higher priority
- **Use appropriate constraint types**: MINIMUM/MAXIMUM instead of EXACT when possible
- **Set generous tolerances**: Allow some flexibility in less critical properties
- **Use hard composition bounds for composition requirements**: Prefer ``aa_fraction_ranges`` over ``AminoAcidFractions`` when composition must stay inside a fixed range throughout optimization
- **Check physical compatibility**: Some combinations may be impossible
- **Monitor individual properties**: Enable ``verbose=True`` to track individual progress


.. code-block:: python

    # Balanced multi-property optimization
    optimizer.add_property(goose.FractionDisorder, target_value=0.8, weight=3.0,
                          constraint_type='minimum', tolerance=0.05)
    optimizer.add_property(goose.FCR, target_value=0.3, weight=1.0,
                          constraint_type='exact', tolerance=0.1)
    optimizer.add_property(goose.Hydrophobicity, target_value=0.4, weight=0.5,
                          constraint_type='exact', tolerance=0.2)

**Memory Issues with Large Sequences**

*Symptoms*: Out of memory errors, excessive RAM usage

*Solutions*:

- **Reduce history sizes**: ``improvement_history_size=5``, ``error_history_size=10``
- **Clear cache periodically**: Call ``optimizer._clear_evaluation_cache()`` if needed
- **Lower ``max_cache_size``**: Useful when exploring many unique large sequences
- **Use fewer candidates**: ``num_candidates=3`` for large sequences

.. code-block:: python

    # Memory-efficient settings for large sequences
    optimizer = goose.SequenceOptimizer(
        target_length=1000,
        improvement_history_size=5,
        error_history_size=10,
        num_candidates=3,
        debugging=False
    )

**Stagnation Issues**

*Symptoms*: Error doesn't improve for many iterations

*Solutions*:

- **Enable shuffling**: ``enable_shuffling=True`` with frequent shuffling
- **Adjust stagnation detection**: Lower ``stagnation_threshold=15``
- **Increase mutation diversity**: Higher ``max_mutations=20``
- **Check for impossible targets**: Some property combinations may be unachievable

Linear Profile Performance
--------------------------

With ``calculate_as_linear_profile=True``, ``FCR``, ``NCPR``, and
``Hydrophobicity`` use rolling sums automatically. ``Kappa`` reuses Sparrow
calculations for equivalent positive/negative/neutral window patterns in a
shared cache limited to 8,192 entries. Kappa benefits most when windows repeat,
as they often do among related mutation candidates; unrelated long windows
may see little improvement. End padding and profile error normalization are
unchanged. Properties with overridden ``calculate_raw_value`` methods retain
the generic window calculation.

For an exact profile target with the default ``end_mode='extend'``, the
property's error is the mean absolute difference between candidate and target
profile values, including the padded ends. The tolerance bounds that overall
profile error, rather than the error at every individual window. For
``end_mode='clip'``, the sum is still divided by the full candidate sequence
length. The reported mean profile value is descriptive; acceptance uses the
profile error, and does not compare that mean to zero.

For kappa profiles, choose ``window_size >= 6``. Sparrow returns ``-1`` for
shorter windows, and also for windows lacking either positive or negative
residues. These undefined values are preserved in the profile.

Examples and Demo Notebooks
----------------------------

GOOSE includes comprehensive demo notebooks showcasing advanced ``SequenceOptimizer`` usage in the /demos directory. These include:

- Basic optimization: see sequence_optimization.ipynb for basic usage. 
- Custom properties: see custom_optimizer_properties.ipynb for creating and implementing custom user-defined properties  
- Design by interaction: see generate_sequences_by_interaction.ipynb for designing sequences to interact with a target sequence using epsilon-based properties.
- Design by linear profiles: see linear_profiles.ipynb for designing sequences to match linear profiles of properties like NCPR.
- Design by interaction matrices: see epsilon_matrix_variants.ipynb for designing sequences to match or modify interaction matrices.


**Demo Location:**
Check the ``demos`` directory for Jupyter notebooks with detailed examples and explanations.

API Reference
-------------

**Core Classes:**
- ``goose.SequenceOptimizer``: Main optimization engine
- ``goose.backend.optimizer_properties.ProteinProperty``: Base class for properties
- ``goose.backend.optimizer_properties.CustomProperty``: Base class for custom properties users can define

**Key Methods:**
- ``SequenceOptimizer.add_property()``: Add properties to optimize
- ``SequenceOptimizer.set_initial_sequence()``: Set starting sequence
- ``SequenceOptimizer.run()``: Execute optimization. ``run(num_sequences=...)`` makes several different sequences at the same time, and ``num_processes`` uses worker processes: the runs are divided over them, and for one sequence they calculate the properties of each iteration (see *Making Several Sequences at Once*)

See Also
--------

For complete API documentation, see ``goose/optimize.py`` and ``goose/backend/optimizer_properties.py``.

For implementation examples and advanced usage patterns, explore the demo notebooks in ``demos/``.
