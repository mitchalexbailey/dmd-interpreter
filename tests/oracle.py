"""
Reference facts for the tests, kept independent of the application's own tables and logic.

EXON_SIZES was derived by locating each coding exon of NM_004006.2 in NG_012232.1 and
confirming the splice sites. Do not derive it from interpreter/exon_positions.csv: the
point of these values is to catch a wrong table or a wrong calculation in the app.
"""

# Coding nucleotides per exon (exon 79 counts only c.11047-c.11058, up to the stop codon).
EXON_SIZES = {
    1: 31, 2: 62, 3: 93, 4: 78, 5: 93, 6: 173, 7: 119, 8: 182, 9: 129, 10: 189,
    11: 182, 12: 151, 13: 120, 14: 102, 15: 108, 16: 180, 17: 176, 18: 124, 19: 88, 20: 242,
    21: 181, 22: 146, 23: 213, 24: 114, 25: 156, 26: 171, 27: 183, 28: 135, 29: 150, 30: 162,
    31: 111, 32: 174, 33: 156, 34: 171, 35: 180, 36: 129, 37: 171, 38: 123, 39: 138, 40: 153,
    41: 183, 42: 195, 43: 173, 44: 148, 45: 176, 46: 148, 47: 150, 48: 186, 49: 102, 50: 109,
    51: 233, 52: 118, 53: 212, 54: 155, 55: 190, 56: 173, 57: 157, 58: 121, 59: 269, 60: 147,
    61: 79, 62: 61, 63: 62, 64: 75, 65: 202, 66: 86, 67: 158, 68: 167, 69: 112, 70: 137,
    71: 39, 72: 66, 73: 66, 74: 159, 75: 244, 76: 124, 77: 93, 78: 32, 79: 12,
}

CODING_LENGTH = 11058
PROTEIN_LENGTH = 3685
FIRST_SKIPPABLE_EXON = 2
LAST_SKIPPABLE_EXON = 78

_BASES = "TCAG"
_AMINO_ACIDS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = {
    a + b + c: _AMINO_ACIDS[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}


def exon_start(exon):
    """Returns the c. position of the first base of an exon."""
    return 1 + sum(EXON_SIZES[e] for e in range(1, exon))


def exon_end(exon):
    """Returns the c. position of the last coding base of an exon."""
    return exon_start(exon) + EXON_SIZES[exon] - 1


def span_size(first, last):
    """Returns the coding nucleotides in exons first..last."""
    return sum(EXON_SIZES[e] for e in range(first, last + 1))


def is_in_frame(first, last):
    return span_size(first, last) % 3 == 0


def residues_before_stop(cds):
    """Returns how many amino acids are translated from a coding sequence before the first stop."""
    for index in range(0, len(cds) - 2, 3):
        if CODONS[cds[index:index + 3]] == "*":
            return index // 3
    return None


def translate(cds):
    """Returns the protein encoded by a coding sequence, up to and excluding the first stop."""
    return "".join(CODONS[cds[index:index + 3]] for index in range(0, residues_before_stop(cds) * 3, 3))


def _skippable(exons):
    return all(FIRST_SKIPPABLE_EXON <= exon <= LAST_SKIPPABLE_EXON for exon in exons)


def frame_restoring_skips_for_deletion(first, last):
    """Returns the exon sets beside a deletion of first..last whose skipping restores the frame."""
    left, left2, right, right2 = first - 1, first - 2, last + 1, last + 2
    candidates = [(left,), (right,), (left, right), (left2, left), (right, right2)]
    size = span_size(first, last)
    return {
        tuple(sorted(candidate))
        for candidate in candidates
        if _skippable(candidate) and (size + sum(EXON_SIZES[e] for e in candidate)) % 3 == 0
    }


def frame_restoring_skips_for_duplication(first, last):
    """Returns the exon sets beside a duplication of first..last whose skipping restores the frame."""
    left, right = first - 1, last + 1
    size = span_size(first, last)
    return {
        tuple(sorted(candidate))
        for candidate in [(left,), (right,), (left, right)]
        if _skippable(candidate) and (size - sum(EXON_SIZES[e] for e in candidate)) % 3 == 0
    }
