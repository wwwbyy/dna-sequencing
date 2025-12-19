import random
import matplotlib.pyplot as plt

states = ["S", "M", "E"]
state_idx = {"S": 0, "M": 1, "E": 2}

k_0 = [1.0, 0.0, 0.0]

A = [
    [0.0, 1.0, 0.0],
    [0.0, 0.9, 0.1],
    [0.0, 0.0, 1.0],
]

E_S = {"ATG": 1.0}
E_E = {"TAA": 0.33, "TAG": 0.33, "TGA": 0.34}

bases = ["A", "C", "G", "T"]
stop_codons = {"TAA", "TAG", "TGA"}
valid_codons = [a + b + c for a in bases for b in bases for c in bases
                if a + b + c != "ATG" and a + b + c not in stop_codons]
prob = 1 / len(valid_codons)
E_M = {codon: prob for codon in valid_codons}

def sample_from_dist(dist):
    items = list(dist.items())
    codons, probs = zip(*items)
    return random.choices(codons, probs)[0]

ORFs = []
lengths = []

for _ in range(250):
    seq = []
    curr_state = "S"
    while curr_state != "E":
        if curr_state == "S":
            seq.append(sample_from_dist(E_S))
            curr_state = "M"
        elif curr_state == "M":
            seq.append(sample_from_dist(E_M))
            curr_state = random.choices(states, A[state_idx["M"]])[0]
        elif curr_state == "E":
            seq.append(sample_from_dist(E_E))
            break
    ORFs.append("".join(seq))
    lengths.append(len(seq))
  
with open("Boyang_ORFoutput.txt", "w") as f:
    for i, orf in enumerate(ORFs):
        f.write(f">ORF_{i+1}\n")
        f.write(orf + "\n")

plt.figure(figsize=(10, 6))
plt.hist(lengths, bins=20, color='skyblue', edgecolor='black')
plt.title("Distribution of ORF Lengths (in Codons)")
plt.xlabel("Length (Codons)")
plt.ylabel("Frequency")
plt.grid(True)
plt.tight_layout()
plt.savefig("ORF_Length_Distribution.png")
plt.show()