import random

def generateReads(l, k):
    bases = ["A", "T", "C", "G"]
    sequences = ["".join(random.choices(bases, k=l)) for _ in range(k)]
    return sequences

def scanSeq(sequence):
    orf_lengths = []
    stop_codons = ['TAA', 'TAG', 'TGA']

    for frame in range(3):
        i = frame
        while i < len(sequence) - 2:
            codon = sequence[i:i+3]
            if codon == 'ATG':
                start_pos = i
                j = i + 3
                while j < len(sequence) - 2:
                    next_codon = sequence[j:j+3]
                    if next_codon in stop_codons:
                        orf_length = j + 3 - start_pos
                        orf_lengths.append(orf_length)
                        break
                    j += 3
            i += 3
    return orf_lengths

num_sequences = 1000
sequence_length = 150
random_sequences = generateReads(sequence_length, num_sequences)

count_long_orfs = sum(1 for seq in random_sequences if any(orf > 60 for orf in scanSeq(seq)))
fraction = count_long_orfs / num_sequences

print(f"Fraction of sequences with ORFs > 60 nt: {fraction:.4f}")