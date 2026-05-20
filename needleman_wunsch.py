import torch
import numpy as np

def create_empty_matrix(seq1, seq2): 
    matrix = np.zeros((len(seq1) + 1, len(seq2) + 1)) 
    for j in range(1, len(seq2) + 1):
        matrix[0, j] = j * -1
    for i in range(1, len(seq1) + 1):
        matrix[i, 0] = i * -1
    return matrix 


def fill_matrix(seq1, seq2, matrix):
    MATCH = 1
    MISMATCH = -1
    GAP = -1

    for i in range(1, len(seq1) + 1):
        for j in range(1, len(seq2) + 1):
            if seq1[i-1] == seq2[j-1]:
                diag_score = matrix[i-1, j-1] + MATCH
            else: 
                diag_score = matrix[i-1, j-1] + MISMATCH

            top_score = matrix[i-1, j] + GAP
            left_score = matrix[i, j-1] + GAP
            matrix[i, j] = max(diag_score, top_score, left_score)
    return matrix
    
gene_1 = "ATCG"
gene_2 = "ATGG"
matrix = create_empty_matrix(gene_1, gene_2)

print(f"The Matrix: \n{create_empty_matrix(gene_1, gene_2)}")
print(f"The Filled Matrix: \n{fill_matrix(gene_1, gene_2, matrix)}")

def traceback(seq1, seq2, matrix): 
    aligned_seq1 = ""
    aligned_seq2 = ""

    i = len(seq1)
    j = len(seq2)

    MATCH = 1
    MISMATCH = -1
    GAP = -1

    while i > 0 or j > 0: 
        if i > 0 and j > 0: 
            if seq1[i-1] == seq2[j-1]:
                diag_score = matrix[i-1, j-1] + MATCH
            else: 
                diag_score = matrix[i-1, j-1] + MISMATCH
        else: 
            diag_score = -float('inf')

        if i > 0 and j > 0 and matrix[i, j] == diag_score:
            aligned_seq1 += seq1[i-1]
            aligned_seq2 += seq2[j-1]
            i -= 1
            j -= 1
            
        elif i > 0 and matrix[i, j] == matrix[i-1, j] + GAP:
            aligned_seq1 += seq1[i-1]
            aligned_seq2 += "-" 
            i -= 1
            
        else:
            aligned_seq1 += "-" 
            aligned_seq2 += seq2[j-1]
            j -= 1
 
    return aligned_seq1[::-1], aligned_seq2[::-1]

if __name__ == "__main__":
    gene_1 = "ATCG"
    gene_2 = "ACG"
    
    print(f"Gene 1: {gene_1}")
    print(f"Gene 2: {gene_2}\n")

    my_matrix = create_empty_matrix(gene_1, gene_2)
    filled_matrix = fill_matrix(gene_1, gene_2, my_matrix)
    final_seq1, final_seq2 = traceback(gene_1, gene_2, filled_matrix)
    
    print("Alignment Result:")
    print(final_seq1)
    print(final_seq2)





