"""Coverage for the lowest kappa that the residues of a sequence can have, and for stopping when a target
kappa is below it.

kappa only depends on which positions hold a positive, a negative or a neutral residue. The lowest kappa
over all orders of the residues is calculated without a search (lowest_possible_kappa). If a target is
further below it than the tolerance, the kappa optimizer stops after a number of iterations and sequence
generation fails with the lowest kappa in the message. They used to keep trying for minutes to hours."""

import random
from itertools import combinations

import numpy as np
import pytest
from sparrow.protein import Protein

from goose import create
from goose.backend import parameters
from goose.backend_property_calculation.calculate_kappa import (
    _small_composition_kappas, kappa, kappa_target_is_below_lowest_kappa, kappa_target_is_unreachable,
    lowest_kappa_table_steps, lowest_possible_kappa,
)
from goose.backend_property_calculation.calculate_properties_batch import sequences_to_matrices
from goose.backend_property_optimization import optimize_kappa as optimize_kappa_module
from goose.backend_property_optimization.optimize_kappa import LOWEST_KAPPA_CHECKS, optimize_kappa
from goose.backend_sequence_generation import sequence_generation
from goose.backend_variant_generation import variant_generator
from goose.goose_exceptions import GooseFail


KAPPA_TOLERANCE = parameters.MAXIMUM_KAPPA_ERROR
# how far GOOSE's kappa can be from the kappa that Sparrow gives (Sparrow calculates with 32 bit numbers)
KAPPA_DIFFERENCE = 1e-5
# how far the lowest kappa can be from the lowest kappa of all orders (the values are added up in a different order)
ROUNDING = 1e-9
# no order of 90 positive and 10 negative residues in a sequence of 100 has a kappa below this value
LOWEST_KAPPA_OF_90_AND_10 = 0.5579
# The kappa optimizer checks after these numbers of iterations if its target is below the lowest kappa. At the
# first check the lowest kappa is only calculated if that is quick, at the last check also if it takes longer.
FIRST_CHECK, LAST_CHECK = min(LOWEST_KAPPA_CHECKS), max(LOWEST_KAPPA_CHECKS)


def uneven_charge_sequences(length, positive, negative, number=10, seed=0):
    """Sequences with positive (K), negative (E) and neutral (G) residues in a random order."""
    rng = random.Random(seed)
    sequences = []
    for _ in range(number):
        residues = ['K'] * positive + ['E'] * negative + ['G'] * (length - positive - negative)
        rng.shuffle(residues)
        sequences.append(''.join(residues))
    return sequences


def seed_everything(seed):
    random.seed(seed)
    np.random.seed(seed)


def lowest_kappa_of_all_orders(length, positive, negative):
    """Calculate kappa for every order of the residues and return the lowest value."""
    counts = {1: positive, -1: negative, 0: length - positive - negative}
    # the positions of the two rarest kinds of residues are chosen, the rest holds the most common kind
    first, second, most_common = sorted(counts, key=counts.get)
    orders = []
    positions = range(length)
    for first_positions in combinations(positions, counts[first]):
        remaining = sorted(set(positions).difference(first_positions))
        for second_positions in combinations(remaining, counts[second]):
            order = np.full(length, most_common, dtype=np.int8)
            order[list(first_positions)] = first
            order[list(second_positions)] = second
            orders.append(order)
    return kappa(np.array(orders), is_ternarized=True, flatten_each_window=True).min()


def count_calls(monkeypatch, name):
    """Count the calls of a function of the kappa optimizer without changing what the function does."""
    calls = []
    function = getattr(optimize_kappa_module, name)

    def counted(*args, **kwargs):
        calls.append(name)
        return function(*args, **kwargs)

    monkeypatch.setattr(optimize_kappa_module, name, counted)
    return calls


# ----------------------------------------------------------------------------------------
# the lowest kappa
# ----------------------------------------------------------------------------------------

@pytest.mark.parametrize('length', [6, 7, 8, 9, 10])
def test_lowest_kappa_is_the_lowest_kappa_of_all_orders(length):
    """Every number of positive and negative residues that a sequence of the length can have."""
    for positive in range(1, length):
        for negative in range(1, length - positive + 1):
            lowest = lowest_possible_kappa(length, positive, negative)
            assert abs(lowest - lowest_kappa_of_all_orders(length, positive, negative)) < ROUNDING


# Many more charges of one sign than of the other. The lowest kappa is above 0.5 for all of these. For
# the last two, the kappa of one window size is above 1 (and counts as 1) in the order with the lowest kappa.
@pytest.mark.parametrize('length, positive, negative', [
    (30, 29, 1), (40, 38, 2), (30, 27, 2), (40, 2, 38), (100, 98, 2), (150, 148, 2), (200, 198, 2)])
def test_lowest_kappa_of_very_uneven_charges_is_the_lowest_kappa_of_all_orders(length, positive, negative):
    lowest = lowest_possible_kappa(length, positive, negative)
    assert lowest > 0.5
    assert abs(lowest - lowest_kappa_of_all_orders(length, positive, negative)) < ROUNDING


@pytest.mark.parametrize('length, positive, negative', [(50, 1, 1), (128, 1, 1), (16, 2, 2), (50, 2, 1), (50, 1, 2), (12, 3, 2)])
def test_lowest_kappa_is_the_lowest_score_of_the_check_that_scores_every_charge_pattern(length, positive, negative):
    """kappa_target_is_unreachable scores every charge pattern of sequences with few charged residues."""
    scores = _small_composition_kappas(length, positive, negative)
    lowest = lowest_possible_kappa(length, positive, negative)
    assert abs(lowest - scores.min()) < ROUNDING
    # a target that is too low for one of the checks is too low for the other one
    for target in (0.0, lowest - 0.05, lowest - 0.031, lowest - 0.029, lowest, lowest + 0.01):
        if kappa_target_is_below_lowest_kappa(length, positive, negative, target, KAPPA_TOLERANCE):
            assert kappa_target_is_unreachable(length, positive, negative, target, KAPPA_TOLERANCE)
        elif target <= lowest:
            assert not kappa_target_is_unreachable(length, positive, negative, target, KAPPA_TOLERANCE)


@pytest.mark.parametrize('length, positive, negative', [(100, 15, 15), (100, 24, 6), (100, 72, 8), (100, 90, 10), (60, 3, 27)])
def test_sparrow_gives_no_sequence_a_kappa_below_the_lowest_kappa(length, positive, negative):
    lowest = lowest_possible_kappa(length, positive, negative)
    sequences = uneven_charge_sequences(length, positive, negative, number=40, seed=length + positive)
    # sequences that the kappa optimizer has brought as close to the lowest kappa as the tolerance asks for
    seed_everything(0)
    optimized = optimize_kappa(sequences_to_matrices(sequences[:10]), lowest + 0.02, num_iterations=200)
    assert optimized
    for sequence in sequences + optimized:
        assert Protein(sequence).kappa >= lowest - KAPPA_DIFFERENCE


@pytest.mark.parametrize('length, positive, negative', [(5, 2, 2), (100, 10, 0), (100, 0, 10), (10, 6, 6), (2000, 400, 400)])
def test_lowest_kappa_is_not_calculated_if_kappa_is_undefined_or_the_sequence_is_too_large(length, positive, negative):
    assert lowest_possible_kappa(length, positive, negative) is None
    # a target is not called too low if the lowest kappa is not known
    assert kappa_target_is_below_lowest_kappa(length, positive, negative, 0.0, 0.0) is False


def test_a_target_is_only_below_the_lowest_kappa_if_it_is_further_below_than_the_tolerance():
    lowest = lowest_possible_kappa(100, 90, 10)
    assert abs(lowest - LOWEST_KAPPA_OF_90_AND_10) < 1e-4
    assert kappa_target_is_below_lowest_kappa(100, 90, 10, 0.5, 0.03)
    assert not kappa_target_is_below_lowest_kappa(100, 90, 10, 0.53, 0.03)
    assert not kappa_target_is_below_lowest_kappa(100, 90, 10, 0.5, 0.06)
    assert not kappa_target_is_below_lowest_kappa(100, 90, 10, 0.9, 0.03)
    # a target that is exactly the tolerance below the lowest kappa is left to the optimizer
    assert not kappa_target_is_below_lowest_kappa(100, 90, 10, lowest - 0.03, 0.03)
    assert kappa_target_is_below_lowest_kappa(100, 90, 10, lowest - 0.03 - 1e-6, 0.03)
    # the numbers of residues can be numpy integers and the target can be a numpy number
    assert kappa_target_is_below_lowest_kappa(np.int64(100), np.int64(90), np.int64(10), np.float64(0.5), 0.03) is True


def test_size_of_the_calculation_is_set_by_the_two_rarest_kinds_of_residues():
    """The table has an entry for each of the 243 orders of the last 5 residues and each number of residues
    of the two rarest kinds (positive, negative, neutral) that can have been used."""
    # no neutral residues and 10 negative residues
    assert lowest_kappa_table_steps(100, 90, 10) == 243 * 1 * 11 * 100
    # 30 negative and 60 positive residues
    assert lowest_kappa_table_steps(300, 60, 30) == 243 * 31 * 61 * 300
    assert lowest_kappa_table_steps(300, 30, 60) == lowest_kappa_table_steps(300, 60, 30)
    # 10 positive and 10 neutral residues
    assert lowest_kappa_table_steps(50, 10, 30) == 243 * 11 * 11 * 50


# ----------------------------------------------------------------------------------------
# kappa optimizer
# ----------------------------------------------------------------------------------------

def unchanged(sequences, *args, **kwargs):
    """Stands in for a function of the kappa optimizer that changes sequences, so that kappa stays as it is."""
    return sequences


def test_optimizer_stops_if_the_target_is_below_the_lowest_kappa(monkeypatch):
    sequences = uneven_charge_sequences(100, 90, 10, number=4)
    kappa_calculations = count_calls(monkeypatch, 'kappa')
    seed_everything(0)
    assert optimize_kappa(sequences_to_matrices(sequences), 0.3, num_iterations=LAST_CHECK + 20) is None
    # kappa is calculated once before the first iteration and once in every iteration, so the
    # optimizer stopped at the first check and did not use the iterations that it had left
    assert len(kappa_calculations) == 1 + FIRST_CHECK


def test_optimizer_stops_at_the_last_check_if_the_lowest_kappa_takes_long_to_calculate(monkeypatch):
    # No order of 160 positive and 16 negative residues in a sequence of 200 has a kappa below 0.238.
    # The table of the calculation is too large for the first check.
    length, positive, negative = 200, 160, 16
    assert LOWEST_KAPPA_CHECKS[FIRST_CHECK] < lowest_kappa_table_steps(length, positive, negative) <= LOWEST_KAPPA_CHECKS[LAST_CHECK]
    sequences = uneven_charge_sequences(length, positive, negative, number=3)
    checks = count_calls(monkeypatch, 'kappa_target_is_below_lowest_kappa')
    kappa_calculations = count_calls(monkeypatch, 'kappa')
    seed_everything(0)
    assert optimize_kappa(sequences_to_matrices(sequences), 0.18, num_iterations=LAST_CHECK + 20) is None
    # the lowest kappa was only calculated at the last check
    assert len(checks) == 1
    assert len(kappa_calculations) == 1 + LAST_CHECK


def test_optimizer_keeps_going_if_the_target_is_not_below_the_lowest_kappa(monkeypatch):
    # the sequences do not get to the target, because the function that decreases kappa changes nothing
    monkeypatch.setattr(optimize_kappa_module, 'decrease_kappa', unchanged)
    checks = count_calls(monkeypatch, 'kappa_target_is_below_lowest_kappa')
    kappa_calculations = count_calls(monkeypatch, 'kappa')
    sequences = uneven_charge_sequences(100, 90, 10, number=4)
    # the target is the lowest kappa, so it is not below it
    target = lowest_possible_kappa(100, 90, 10)
    num_iterations = LAST_CHECK + 20
    seed_everything(0)
    assert optimize_kappa(sequences_to_matrices(sequences), target, kappa_tolerance=1e-6, num_iterations=num_iterations) is None
    # every check was made once (the sequences all have the same number of charged residues)
    assert len(checks) == len(LOWEST_KAPPA_CHECKS)
    assert len(kappa_calculations) == 1 + num_iterations


def test_optimizer_does_not_stop_if_all_sequences_are_returned(monkeypatch):
    """With only_return_within_tolerance=False the sequences are returned as close to the target as they got."""
    sequences = uneven_charge_sequences(100, 90, 10, number=3)
    checks = count_calls(monkeypatch, 'kappa_target_is_below_lowest_kappa')
    kappa_calculations = count_calls(monkeypatch, 'kappa')
    num_iterations = LAST_CHECK + 20
    seed_everything(0)
    optimized = optimize_kappa(sequences_to_matrices(sequences), 0.3, only_return_within_tolerance=False,
                               num_iterations=num_iterations)
    assert len(optimized) == 3 and checks == []
    assert len(kappa_calculations) == 1 + num_iterations


def test_lowest_kappa_is_not_calculated_if_a_sequence_needs_a_higher_kappa(monkeypatch):
    # the sequences stay below the target, because the functions that increase kappa change nothing
    monkeypatch.setattr(optimize_kappa_module, 'increase_kappa', unchanged)
    monkeypatch.setattr(optimize_kappa_module, 'increase_kappa_aggressive', unchanged)
    checks = count_calls(monkeypatch, 'kappa_target_is_below_lowest_kappa')
    sequences = uneven_charge_sequences(100, 15, 15, number=3)
    seed_everything(0)
    assert optimize_kappa(sequences_to_matrices(sequences), 0.9, num_iterations=LAST_CHECK + 10) is None
    assert checks == []


def test_optimizer_returns_the_sequences_that_reached_the_target_if_the_others_cannot_reach_it(monkeypatch):
    # the first sequence can have a kappa of 0.3. The other two have 90 positive and 10 negative residues.
    sequences = uneven_charge_sequences(100, 15, 15, number=1) + uneven_charge_sequences(100, 90, 10, number=2)
    kappa_calculations = count_calls(monkeypatch, 'kappa')
    seed_everything(0)
    optimized = optimize_kappa(sequences_to_matrices(sequences), 0.3, return_when_num_hit=3, num_iterations=LAST_CHECK + 20)
    assert len(optimized) == 1 and sorted(optimized[0]) == sorted(sequences[0])
    assert abs(Protein(optimized[0]).kappa - 0.3) <= KAPPA_TOLERANCE + KAPPA_DIFFERENCE
    assert len(kappa_calculations) == 1 + FIRST_CHECK


def test_check_starts_with_the_sequences_that_are_the_most_likely_to_reach_the_target(monkeypatch):
    # the sequences stay above the target, because the functions that decrease kappa change nothing
    monkeypatch.setattr(optimize_kappa_module, 'decrease_kappa', unchanged)
    monkeypatch.setattr(optimize_kappa_module, 'efficient_kappa_minimization', unchanged)
    checked = []
    is_below = optimize_kappa_module.kappa_target_is_below_lowest_kappa

    def recorded(length, positive, negative, *args, **kwargs):
        checked.append((positive, negative))
        return is_below(length, positive, negative, *args, **kwargs)

    monkeypatch.setattr(optimize_kappa_module, 'kappa_target_is_below_lowest_kappa', recorded)
    # In a sequence of 50, a kappa within 0.03 of 0 is possible with 8 positive and 8 negative residues (lowest
    # kappa 0.007), but not with 22 and 3 (0.062) or with 30 and 2 (0.105). The sequence that can have it is
    # the last of the three.
    sequences = (uneven_charge_sequences(50, 30, 2, number=1) + uneven_charge_sequences(50, 22, 3, number=1)
                 + uneven_charge_sequences(50, 8, 8, number=1))
    seed_everything(0)
    assert optimize_kappa(sequences_to_matrices(sequences), 0.0, num_iterations=FIRST_CHECK + 1) is None
    # the check ended at the first sequence that can reach the target, which has the most even charges
    assert checked == [(8, 8)]


def test_optimizer_waits_for_the_last_check_if_the_calculations_are_too_large_together(monkeypatch):
    # No order of 120 positive and 10 negative residues in a sequence of 150 has a kappa below 0.260, and no
    # order of 122 and 12 has one below 0.271. Each calculation is small enough for the first check.
    compositions = [(150, 120, 10), (150, 122, 12)]
    sizes = [lowest_kappa_table_steps(*composition) for composition in compositions]
    assert max(sizes) <= LOWEST_KAPPA_CHECKS[FIRST_CHECK] < sum(sizes) <= LOWEST_KAPPA_CHECKS[LAST_CHECK]
    kappa_calculations = count_calls(monkeypatch, 'kappa')
    checks = count_calls(monkeypatch, 'kappa_target_is_below_lowest_kappa')

    def iterations_until_the_optimizer_stops(sequences):
        kappa_calculations.clear()
        checks.clear()
        seed_everything(0)
        assert optimize_kappa(sequences_to_matrices(sequences), 0.2, num_iterations=LAST_CHECK + 20) is None
        return len(kappa_calculations) - 1

    first, second = [uneven_charge_sequences(*composition, number=2) for composition in compositions]
    assert iterations_until_the_optimizer_stops(first) == FIRST_CHECK
    assert iterations_until_the_optimizer_stops(second) == FIRST_CHECK
    # together the two calculations are too large for the first check, so it is not made
    assert iterations_until_the_optimizer_stops(first + second) == LAST_CHECK
    assert len(checks) == 2


@pytest.mark.parametrize('length, positive, negative, target', [
    (100, 15, 15, 0.05), (100, 24, 6, 0.1), (100, 90, 10, 0.62), (60, 12, 12, 0.5), (100, 45, 5, 0.9), (100, 25, 5, 0.04)])
def test_check_does_not_change_an_optimization_that_can_reach_its_target(monkeypatch, length, positive, negative, target):
    """The check uses no random numbers and only stops an optimization that cannot work, so the sequences that
    are returned and the random numbers that come after them are the same with and without it."""
    def optimized_with_checks(checks, seed):
        monkeypatch.setattr(optimize_kappa_module, 'LOWEST_KAPPA_CHECKS', checks)
        sequences = uneven_charge_sequences(length, positive, negative, number=5, seed=seed)
        seed_everything(seed)
        optimized = optimize_kappa(sequences_to_matrices(sequences), target, return_when_num_hit=5, num_iterations=150)
        return optimized, random.getstate(), np.random.get_state()[1].tobytes()

    for seed in range(3):
        without_checks = optimized_with_checks({}, seed)
        assert without_checks[0]
        # checks after other numbers of iterations than the ones that are used, for calculations of any size
        for checks in ({0: 1e12}, {1: 1e12, 10: 1e12}, {5: 1e12, 20: 1e12, 100: 1e12}):
            assert optimized_with_checks(checks, seed) == without_checks


# ----------------------------------------------------------------------------------------
# sequence and variant generation
# ----------------------------------------------------------------------------------------

def test_sequence_generation_fails_with_the_lowest_kappa_in_the_message(monkeypatch):
    batches = []
    generate_sequences = sequence_generation.SequenceGenerator.generate_sequences_vectorized

    def counted(self, *args, **kwargs):
        batches.append(kwargs['num_sequences'])
        return generate_sequences(self, *args, **kwargs)

    monkeypatch.setattr(sequence_generation.SequenceGenerator, 'generate_sequences_vectorized', counted)
    with pytest.raises(GooseFail, match='Kappa 0.1 is unreachable within tolerance 0.03 for 90 positive and 10 negative '
                                        'residues at length 100. No order of these residues has a kappa below 0.557.'):
        create.sequence(100, FCR=1.0, NCPR=0.8, kappa=0.1)
    # there are 5,000 attempts by default, but only the first batch of sequences was made
    assert len(batches) == 1


def test_sequence_generation_fails_in_the_same_way_with_few_kappa_iterations():
    """The kappa optimizer does not get to its check in 5 iterations, so sequence generation makes the check."""
    with pytest.raises(GooseFail, match='No order of these residues has a kappa below 0.557'):
        create.sequence(100, FCR=1.0, NCPR=0.8, kappa=0.1, max_kappa_iterations=5)


def test_kappa_tolerance_decides_if_sequence_generation_fails():
    with pytest.raises(GooseFail, match='Kappa 0.5 is unreachable within tolerance 0.03'):
        create.sequence(100, FCR=1.0, NCPR=0.8, kappa=0.5)
    # 0.5 + 0.1 is above the lowest kappa
    seed_everything(1)
    sequence = create.sequence(100, FCR=1.0, NCPR=0.8, kappa=0.5, kappa_tolerance=0.1)
    assert abs(Protein(sequence).kappa - 0.5) <= 0.1 + KAPPA_DIFFERENCE


def test_a_kappa_above_the_lowest_kappa_is_still_generated():
    seed_everything(1)
    sequence = create.sequence(100, FCR=1.0, NCPR=0.8, kappa=0.6)
    assert abs(Protein(sequence).kappa - 0.6) <= KAPPA_TOLERANCE + KAPPA_DIFFERENCE
    assert Protein(sequence).kappa >= lowest_possible_kappa(100, 90, 10) - KAPPA_DIFFERENCE


@pytest.mark.parametrize('variant_type', ['change_kappa', 'change_properties_minimize_differences', 'change_any_properties'])
def test_variant_with_a_kappa_below_the_lowest_kappa_fails_quickly(monkeypatch, variant_type):
    sequence = uneven_charge_sequences(100, 90, 10, number=1)[0]
    kappa_calculations = count_calls(monkeypatch, 'kappa')
    with pytest.raises(GooseFail, match='Kappa optimization could not reach the kappa that the variant needs to have'):
        create.variant(sequence, variant_type, target_kappa=0.3)
    # Each of the kappa optimizations that are tried stops at the check. They used to run for all
    # of their iterations (1,000 or 5,000 each, depending on the variant).
    assert len(kappa_calculations) == variant_generator.MAX_FAILED_KAPPA_OPTIMIZATIONS * (1 + FIRST_CHECK)
