# cython: language_level=3
# cython: boundscheck=False
# cython: wraparound=False
# cython: cdivision=True

import random

from cpython.bytearray cimport PyByteArray_AS_STRING
from libc.stdint cimport uint64_t


cdef const unsigned char* AMINO_ACIDS = b"ACDEFGHIKLMNPQRSTVWY"
cdef int AMINO_ACIDS_LEN = 20


cdef bytearray _sequence_buffer(str sequence):
    cdef bytes encoded
    try:
        encoded = sequence.encode('ascii')
    except UnicodeEncodeError as error:
        raise ValueError('Sequence must contain only canonical uppercase amino acids.') from error
    if encoded.translate(None, b"ACDEFGHIKLMNPQRSTVWY"):
        raise ValueError('Sequence must contain only canonical uppercase amino acids.')
    return bytearray(encoded)


cdef uint64_t _random_state(object seed):
    cdef uint64_t state = random.getrandbits(64) if seed is None else seed
    # Xorshift generators need a nonzero initial state.
    return state if state else <uint64_t>0x9E3779B97F4A7C15


cdef inline uint64_t _next_random(uint64_t* state) noexcept:
    cdef uint64_t value = state[0]
    value ^= value >> 12
    value ^= value << 25
    value ^= value >> 27
    state[0] = value
    return value * <uint64_t>2685821657736338717


cpdef str cython_shuffle_sequence(str sequence, int window_size=10,
                                  float global_shuffle_probability=0.3, object seed=None):
    cdef bytearray buffer = _sequence_buffer(sequence)
    cdef Py_ssize_t length = len(buffer)
    cdef Py_ssize_t i, j, start, size
    cdef unsigned char* residues = <unsigned char*>PyByteArray_AS_STRING(buffer)
    cdef unsigned char temp
    cdef uint64_t state

    if window_size < 1:
        raise ValueError('window_size must be positive.')
    if length <= 1:
        return sequence

    state = _random_state(seed)
    if <double>(_next_random(&state) >> 11) / 9007199254740992.0 < global_shuffle_probability:
        start, size = 0, length
    elif length > window_size:
        start = _next_random(&state) % (length - window_size + 1)
        size = window_size
    else:
        return sequence

    for i in range(size - 1, 0, -1):
        j = _next_random(&state) % (i + 1)
        temp = residues[start + i]
        residues[start + i] = residues[start + j]
        residues[start + j] = temp
    return buffer.decode('ascii')


cpdef str cython_make_point_mutation(str sequence, int position=-1, object seed=None):
    cdef bytearray buffer = _sequence_buffer(sequence)
    cdef Py_ssize_t length = len(buffer)
    cdef Py_ssize_t pos = position
    cdef unsigned char* residues = <unsigned char*>PyByteArray_AS_STRING(buffer)
    cdef unsigned char replacement
    cdef uint64_t state

    if pos < -1 or (pos >= length and pos != -1):
        raise IndexError('Mutation position is outside the sequence.')
    if length == 0:
        return sequence

    state = _random_state(seed)
    if pos == -1:
        pos = _next_random(&state) % length

    replacement = AMINO_ACIDS[_next_random(&state) % AMINO_ACIDS_LEN]
    while replacement == residues[pos]:
        replacement = AMINO_ACIDS[_next_random(&state) % AMINO_ACIDS_LEN]
    residues[pos] = replacement
    return buffer.decode('ascii')


cpdef str cython_make_multi_mutations(str sequence, int num_mutations, object seed=None):
    """Apply distinct point mutations while retaining sequence length."""
    cdef bytearray buffer = _sequence_buffer(sequence)
    cdef Py_ssize_t length = len(buffer)
    cdef bytearray used_buffer
    cdef unsigned char* residues = <unsigned char*>PyByteArray_AS_STRING(buffer)
    cdef unsigned char* used
    cdef Py_ssize_t pos, attempts, left
    cdef unsigned char replacement
    cdef uint64_t state

    if length == 0 or num_mutations <= 0:
        return sequence

    state = _random_state(seed)
    used_buffer = bytearray(length)
    used = <unsigned char*>PyByteArray_AS_STRING(used_buffer)
    left = min(num_mutations, length)
    while left > 0:
        pos = _next_random(&state) % length
        attempts = 0
        while used[pos] and attempts < length:
            pos = _next_random(&state) % length
            attempts += 1
        if used[pos]:
            pos = 0
            while used[pos]:
                pos += 1
        used[pos] = 1
        replacement = AMINO_ACIDS[_next_random(&state) % AMINO_ACIDS_LEN]
        while replacement == residues[pos]:
            replacement = AMINO_ACIDS[_next_random(&state) % AMINO_ACIDS_LEN]
        residues[pos] = replacement
        left -= 1
    return buffer.decode('ascii')
