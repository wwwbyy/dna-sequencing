import random
import matplotlib.pyplot as plt


def generateReads(l, k):
    bases = ["A", "T", "C", "G"]
    sequences = []
    for i in range(k):
        seq = "".join(random.choices(bases, k=l))
        sequences.append(seq)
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


all_orf_lengths = []
for seq in random_sequences:
    all_orf_lengths.extend(scanSeq(seq))


plt.hist(all_orf_lengths, bins=range(0, 200, 10), edgecolor='black')
plt.xlabel('ORF Length (nt)')
plt.ylabel('Frequency')
plt.title('Distribution of ORF Lengths in Simulated Sequences')
plt.show()
