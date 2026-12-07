'''
Faster ways to make the random choices that np.random.choice makes.

np.random.choice converts and checks its arguments on every call before it draws any random
numbers, which takes longer than the drawing itself when a few values are chosen from a short
array. The functions in this module call the functions that np.random.choice calls to draw
its random numbers (np.random.permutation, np.random.randint and np.random.random_sample) in
the same way that it calls them. They return exactly the same values as np.random.choice and
use the random number generator in exactly the same way, but take about half the time.

The random numbers of these numpy functions are the same in every numpy version (numpy does
not change its np.random functions for this reason), so the functions here keep returning what
np.random.choice returns.

If np.random.choice has been replaced with a different function (for example, in a test), that
function is called instead, so that it still controls which values are chosen. np.random.choice
is also called for arguments that it raises an error for, so that the error is the same.
'''
import numpy as np

# np.random.choice as it is when this module is imported. This is used to check if
# np.random.choice has been replaced by something else.
NUMPY_RANDOM_CHOICE = np.random.choice


def choose_one(values):
    '''
    Choose a single value from a 1D numpy array.

    Same as np.random.choice(values).

    Parameters
    ----------
    values : np.ndarray
        1D array of values to choose from

    Returns
    -------
    The value that was chosen (the same type that np.random.choice returns).
    '''
    if (np.random.choice is not NUMPY_RANDOM_CHOICE or not isinstance(values, np.ndarray) or values.ndim != 1
            or len(values) == 0):
        return np.random.choice(values)
    return values[np.random.randint(0, len(values))]


def choose_one_position(num_positions):
    '''
    Choose a single position from 0 to num_positions - 1.

    Same as np.random.choice(num_positions).

    Parameters
    ----------
    num_positions : int
        Number of positions to choose from

    Returns
    -------
    int
        The position that was chosen
    '''
    if (np.random.choice is not NUMPY_RANDOM_CHOICE or isinstance(num_positions, bool)
            or not isinstance(num_positions, (int, np.integer)) or num_positions <= 0):
        return np.random.choice(num_positions)
    return np.random.randint(0, num_positions)


def choose_positions_without_replacement(num_positions, number):
    '''
    Choose different positions from 0 to num_positions - 1.

    Same as np.random.choice(num_positions, number, replace=False).

    Parameters
    ----------
    num_positions : int
        Number of positions to choose from
    number : int
        Number of positions to choose

    Returns
    -------
    np.ndarray
        The positions that were chosen, in the order that they were chosen
    '''
    if (np.random.choice is not NUMPY_RANDOM_CHOICE or not isinstance(num_positions, (int, np.integer))
            or not 0 <= number <= num_positions or num_positions == 0):
        return np.random.choice(num_positions, number, replace=False)
    return np.random.permutation(num_positions)[:number]


def choose_without_replacement(values, number):
    '''
    Choose different values from a 1D numpy array.

    Same as np.random.choice(values, size=number, replace=False).

    Parameters
    ----------
    values : np.ndarray
        1D array of values to choose from
    number : int
        Number of values to choose

    Returns
    -------
    np.ndarray
        The values that were chosen, in the order that they were chosen
    '''
    if (np.random.choice is not NUMPY_RANDOM_CHOICE or not isinstance(values, np.ndarray) or values.ndim != 1
            or not 0 <= number <= len(values) or len(values) == 0):
        return np.random.choice(values, size=number, replace=False)
    return values[np.random.permutation(len(values))[:number]]


def choose_with_replacement(values, number):
    '''
    Choose values from a 1D numpy array, where the same value can be chosen more than once.

    Same as np.random.choice(values, size=number).

    Parameters
    ----------
    values : np.ndarray
        1D array of values to choose from
    number : int
        Number of values to choose

    Returns
    -------
    np.ndarray
        The values that were chosen, in the order that they were chosen
    '''
    if (np.random.choice is not NUMPY_RANDOM_CHOICE or not isinstance(values, np.ndarray) or values.ndim != 1
            or number < 0 or len(values) == 0):
        return np.random.choice(values, size=number)
    return values[np.random.randint(0, len(values), size=number)]


def probabilities_can_be_used(probabilities):
    '''
    Check that np.random.choice would accept every row of an array of probabilities once the
    row is divided by its sum (see choose_with_probabilities).

    Parameters
    ----------
    probabilities : np.ndarray
        Array of 64 bit floats

    Returns
    -------
    bool
        True if all values are finite and not negative
    '''
    return (isinstance(probabilities, np.ndarray) and probabilities.dtype == np.float64
            and bool(np.all(probabilities >= 0)) and bool(np.all(np.isfinite(probabilities))))


def choose_with_probabilities(values, number, probabilities):
    '''
    Choose values from a 1D numpy array, where every value has its own probability and the
    same value can be chosen more than once.

    Same as np.random.choice(values, size=number, p=probabilities) for probabilities that
    np.random.choice accepts. This function does not check the probabilities (that is most
    of what makes np.random.choice slow), so it must only be called with 64 bit floats that
    are finite, not negative and add up to 1. See probabilities_can_be_used.

    Parameters
    ----------
    values : np.ndarray
        1D array of values to choose from
    number : int
        Number of values to choose
    probabilities : np.ndarray
        1D array with the probability of each value

    Returns
    -------
    np.ndarray
        The values that were chosen, in the order that they were chosen
    '''
    if (np.random.choice is not NUMPY_RANDOM_CHOICE or not isinstance(values, np.ndarray) or values.ndim != 1
            or number < 0 or len(values) == 0 or len(values) != len(probabilities)):
        return np.random.choice(values, size=number, p=probabilities)
    cumulative = probabilities.cumsum()
    cumulative /= cumulative[-1]
    return values[cumulative.searchsorted(np.random.random_sample(number), side='right')]


def cumulative_probabilities(num_positions, probabilities):
    '''
    Get the cumulative probabilities that np.random.choice(num_positions, p=probabilities) looks
    its random number up in. They can be calculated once for many choices with the same
    probabilities (see choose_one_position_with_cumulative).

    Parameters
    ----------
    num_positions : int
        Number of positions to choose from
    probabilities : list or np.ndarray
        The probability of each position

    Returns
    -------
    np.ndarray or None
        The cumulative probabilities. None if np.random.choice has to be called instead,
        because it has been replaced or because it could raise an error for these arguments.
    '''
    if (np.random.choice is not NUMPY_RANDOM_CHOICE or isinstance(num_positions, bool)
            or not isinstance(num_positions, (int, np.integer)) or num_positions <= 0):
        return None
    try:
        probabilities = np.array(probabilities, dtype=np.float64)
    except (TypeError, ValueError):
        return None
    # np.random.choice accepts probabilities that add up to 1 within about 0.00000001. Probabilities
    # that are further off than a much smaller amount are left to np.random.choice to judge.
    if (probabilities.ndim != 1 or len(probabilities) != num_positions or not probabilities_can_be_used(probabilities)
            or abs(float(probabilities.sum()) - 1.0) > 1e-9):
        return None
    cumulative = probabilities.cumsum()
    cumulative /= cumulative[-1]
    return cumulative


def choose_one_position_with_cumulative(cumulative):
    '''
    Choose a single position, where every position has its own probability.

    Same as np.random.choice(num_positions, p=probabilities), with the cumulative probabilities
    from cumulative_probabilities(num_positions, probabilities).

    Parameters
    ----------
    cumulative : np.ndarray
        Cumulative probabilities from cumulative_probabilities

    Returns
    -------
    int
        The position that was chosen
    '''
    return int(cumulative.searchsorted(np.random.random_sample(), side='right'))
