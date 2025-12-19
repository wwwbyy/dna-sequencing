import math

modelCodons = ['TTT', 'TTC', 'TTA', 'TTG', 'CTT', 'CTC', 'CTA',
               'CTG', 'ATT', 'ATC', 'ATA', 'ATG', 'GTT', 'GTC',
               'GTA', 'GTG', 'TCT', 'TCC', 'TCA', 'TCG', 'AGT',
               'AGC', 'CCT', 'CCC', 'CCA', 'CCG', 'ACT', 'ACC',
               'ACA', 'ACG', 'GCT', 'GCC', 'GCA', 'GCG', 'TAT',
               'TAC', 'CAT', 'CAC', 'CAA', 'CAG', 'AAT', 'AAC',
               'AAA', 'AAG', 'GAT', 'GAC', 'GAA', 'GAG', 'TGT',
               'TGC', 'CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG',
               'GGT', 'GGC', 'GGA', 'GGG', 'TGG', 'TAA', 'TAG',
               'TGA']  ############# This list is the codon labels to the coding and non-coding models

def scoreModels():
    codingMatrix = getProbs("./codingModel.tab")   #64x64 matrix of probabilities for coding triplet mutations
    noncodingMatrix = getProbs("./noncodingModel.tab") #64x64 matrix of probabilities for non - coding triplet mutations
    # In these matrices the rows are ancestor codon and the colums are spacii codons

    id2ancestorSeq = getSeq("./Ancestor.fa") # reads the ancestor sequences
    id2spaciiSeq = getSeq("./Spacii.fa") # reads the ancestor sequences
    allID = list(id2ancestorSeq.keys())  # the two sequences above share dictionary indexes

    output_file = open("Boyang_Model.txt", "w")

    for ID in allID:
        cScore = 0 #variable to contain the score of id2ancestorSeq[ID] and id2spaciiSeq[ID] with the coding model
        nScore = 0 #variable to contain the score of id2ancestorSeq[ID] and id2spaciiSeq[ID] with the non-coding model

        ancestorSeq = id2ancestorSeq[ID]
        spaciiSeq = id2spaciiSeq[ID]

        for i in range(0, min(len(ancestorSeq), len(spaciiSeq)) - 2, 3):
            ancestor = ancestorSeq[i:i+3]
            spacii = spaciiSeq[i:i+3]

            if ancestor in modelCodons and spacii in modelCodons:
                row = modelCodons.index(ancestor)
                column = modelCodons.index(spacii)

                coding = codingMatrix[row][column]
                noncoding = noncodingMatrix[row][column]

                if coding > 0:
                    cScore += math.log(coding)
                if noncoding > 0:
                    nScore += math.log(noncoding)

        if cScore > nScore:
            result = f"{ID} is coding, Coding log-likelihood: {round(cScore, 3)}, Non-coding: {round(nScore, 3)}\n"
        else:
            result = f"{ID} is NOT coding, Coding log-likelihood: {round(cScore, 3)}, Non-coding: {round(nScore, 3)}\n"

        print(result.strip())
        output_file.write(result)

    output_file.close()


def getProbs(f1):
    f = open(f1)
    pMatrix = []
    for line in f:
        tmp = line.rstrip().split("\t")
        tmp = [float(i) for i in tmp]
        pMatrix.append(tmp)
    return pMatrix

def getSeq(filename):
    f = open(filename)
    id2seq = {}
    currkey = ""
    for line in f:
        if line.find(">") == 0:
            currkey = (line[1:].split("|")[0])
            id2seq[currkey] = ""
        else:
            id2seq[currkey] = id2seq[currkey] + line.rstrip()
    f.close()
    return id2seq

scoreModels()