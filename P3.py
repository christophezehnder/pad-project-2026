import numpy as np
import math
from P2 import AlignByDP

def CheckType(alignements):

    '''Checks for input violations, i.e. whether the input from P2 is of the format
    dict(tuple(int, int) -> tuple(string, string)), contains valid characters (ACGT-), as well as same sequence length
    in the alignement'''

    if not isinstance(alignements, dict):
        raise ValueError('malformed input')
    for (key, value) in alignements.items():
        if not (isinstance(key, tuple) and len(key) == 2 and isinstance(key[0], int) and isinstance(key[1], int)):
            raise ValueError('malformed input')
        if not (isinstance (value, tuple) and len(value) == 2 and isinstance(value[0], str) and isinstance(value[1], str)
        and len(value[0]) == len(value[1])):
            raise ValueError('malformed input')
        for char in value[0]:
            if char not in ('ACGT-'):
                raise ValueError('malformed input')
        for char in value[1]:
            if char not in ('ACGT-'):
                raise ValueError('malformed input')

def EvolDist(p_val):
    
    '''Returns the Jukes-Cantor distance d = -3/4 * ln(1 - 4/3 * p_val).
    p_val: proportion of mismatched sites (0-1), gaps excluded.
    Returns 30 if p_val >= 0.75, where the formula is undefined.'''

    if p_val >= 0.75:
        return 30
    else:
        return (-3/4 * math.log(1-(4/3 * p_val)))

def InitDistMatrix(alignements):

    '''Returns an n x n zero matrix, where n is the number of sequences
    (highest index in the P2 keys + 1).'''

    n = 0
    for key in alignements:
        n = max(key) + 1                                    # takes the max value of each key pair and adds +1 (index start at 0)
                                                            # equalling the number of rows and cols needed to 
                                                            # initialize the DistMatrix. 
                                                            # Or access the last key pair directly? --> self-containment question
                                                            # Order of 1 vs. Order of n (no for loop needed).

    return np.zeros((n,n))

def ComputeDistMatrix(alignements):

    '''Computes the pairwise Jukes-Cantor distance matrix from P2's alignments (alignements).
    For each pair, p_val = mismatches / compared sites, where columns with a
    gap in either sequence are skipped. Returns a symmetric n x n matrix
    (list of lists of floats) with zeros on the diagonal.'''

    CheckType(alignements)
    dist_matrix = InitDistMatrix(alignements)
    for (i, j), (seq_a, seq_b) in alignements.items():
        mm_count = 0                                        # number of mismatches counted
        comp_count = 0                                      # number of total comparisons made
        for k in range(len(seq_a)):                         # seq length exception????
            if seq_a[k] == '-' or seq_b[k] == '-':
                continue
            comp_count += 1
            if seq_a[k] != seq_b[k]:
                mm_count += 1
        p_val = mm_count / comp_count
        dist_matrix[i,j] = EvolDist(p_val)
        dist_matrix[j,i] = EvolDist(p_val)
    # print(dist_matrix)
    # print(dist_matrix.tolist())
    # print(dist_matrix.tolist())
    return dist_matrix.tolist()

if __name__ == '__main__':
    p2_output = AlignByDP()
    print(ComputeDistMatrix(p2_output))
