base_idx = {'A': 0, 'T': 1, 'C': 2, 'G': 3}
motif = [
    [.5, .5, .5, .5, 0, 0, 0, 0, 0, 2, -99, -99, .5],  
    [0, 0, 0, 0, 0, 0, 0, 0, 0, -99, 2, -99, 0],       
    [0, 0, 0, 0, 0, 0, 0, 0, 0, -99, -99, -99, 0],     
    [.5, .5, .5, .5, 0, 0, 0, 0, 0, .5, -99, 2, 0]     
]

def scoreMotif(sequence):
    score = 0
    for i in range(len(sequence)):
        base = sequence[i]
        score += motif[base_idx[base]][i]
    return score

def scanSeq(sequence):
    orf_sequences = []
    orf_starts = []
    orf_lengths = []
    stop_codons = ['TAA', 'TAG', 'TGA']
    min_orf_length = 60  
    for frame in range(3): 
        i = frame
        while i < len(sequence) - 2:
            codon = sequence[i:i+3]
            if codon == 'ATG' or codon == 'GTG':
                start_pos = i
                j = i + 3
                while j < len(sequence) - 2:
                    next_codon = sequence[j:j+3]
                    if next_codon in stop_codons:
                        orf_length = j + 3 - start_pos
                        if orf_length >= min_orf_length:
                            orf_sequences.append(sequence[start_pos:j+3])
                            orf_starts.append(start_pos)
                            orf_lengths.append(orf_length)
                        i = j  
                        break
                    j += 3
            i += 3
    return orf_sequences, orf_starts, orf_lengths

def identifyORFs(input_file, output_file):
    with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
        contig_num = 0
        sequence = ''
        for line in infile:
            if line.startswith('>'):
                if sequence:  
                    orf_sequences, orf_starts, orf_lengths = scanSeq(sequence)
                    for idx, orf_seq in enumerate(orf_sequences):
                        motif_score = scoreMotif(orf_seq[:13]) 
                        if motif_score > 7.25:  
                            outfile.write(f">contig_{contig_num}|Length_{orf_lengths[idx]}|at_position_{orf_starts[idx]}\n")
                            outfile.write(f"{orf_seq}\n")
                contig_num += 1
                sequence = ''  
            else:
                sequence += line.strip()  
       
        if sequence:
            orf_sequences, orf_starts, orf_lengths = scanSeq(sequence)
            for idx, orf_seq in enumerate(orf_sequences):
                motif_score = scoreMotif(orf_seq[:13])
                if motif_score > 7.25:
                    outfile.write(f">contig_{contig_num}|Length_{orf_lengths[idx]}|at_position_{orf_starts[idx]}\n")
                    outfile.write(f"{orf_seq}\n")

input_file = 'spaceSeq.fa'
output_file = 'Boyang_Wang.fa'
identifyORFs(input_file, output_file)