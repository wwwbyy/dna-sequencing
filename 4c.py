import random

START_CODON = 'ATG'
STOP_CODONS = ['TAA', 'TAG', 'TGA']
MIN_ORF_LENGTH = 60

def generateReads(l, k):
    bases = ["A", "T", "C", "G"]
    sequences = ["".join(random.choices(bases, k=l)) for _ in range(k)]
    return sequences

def scanSeq(sequence):
    orf_lengths = []
    
    for frame in range(3):
        i = frame
        while i < len(sequence) - 2:
            codon = sequence[i:i+3]
            if codon == START_CODON:
                start_pos = i
                j = i + 3
                while j < len(sequence) - 2:
                    next_codon = sequence[j:j+3]
                    if next_codon in STOP_CODONS:
                        orf_length = j + 3 - start_pos
                        if orf_length >= MIN_ORF_LENGTH:
                            orf_lengths.append(orf_length)
                        break
                    j += 3
            i += 3
    return orf_lengths

num_sequences = 1000
sequence_length = 150
random_sequences = generateReads(sequence_length, num_sequences)

for i, seq in enumerate(random_sequences[:5]):
    print(f"> Sequence {i+1}")
    print(seq)
    print("ORFs:", scanSeq(seq))