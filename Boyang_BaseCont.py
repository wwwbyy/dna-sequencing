 #student version

import math
import matplotlib.pyplot as plt  #if you don't have matplotolib installed (this line gives you an error)
                                 #you can comment out the line that starts with plt. and plot a histogram with the data output

baseIDx = {"A":0,"C":1, "G":2,"T":3}

def main():

    spaciiFA = "MSpacii.fa"
    pathogenFA = "pathogen.fa"
    spaciiFA_T = "MSpacii_training.fa"
    pathogenFA_T = "pathogen_training.fa"
    spaciiID2seq = getSeq(spaciiFA)
    pathogenID2seq = getSeq(pathogenFA)
    
    spaciiTrainModel = [[0,0,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]]
    pathTrainModel = [[0,0,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]]
    
    spaciiTrainModel = trainModel(spaciiTrainModel, spaciiFA_T)
    pathTrainModel = trainModel(pathTrainModel, pathogenFA_T)
    
    markovScoresSpacii = []
    markovScoresPath = []

    for ID in spaciiID2seq.keys():
         markovScoresSpacii.append(getLogLike(spaciiTrainModel,pathTrainModel,spaciiID2seq[ID]))
    for ID in pathogenID2seq.keys():
         markovScoresPath.append(getLogLike(spaciiTrainModel,pathTrainModel,pathogenID2seq[ID]))
    
    ####----------------------output-------------------------    
    plt.figure(figsize=(10, 6))
    plt.hist([markovScoresPath, markovScoresSpacii], bins=20, label=['Pathogen', 'MSpacii'],
            color=['lightcoral', 'lightblue'], edgecolor='black', rwidth=1, density=True)
    plt.title("Log-Likelihood Score Distribution")
    plt.xlabel("Score")
    plt.ylabel("Density")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.savefig("Score_Distribution_Histogram.png")
    plt.show()
    ####----------------------output-------------------------

def scoresOutputText(markovScoresSpacii,markovScoresPath):
    f = open("results.tab", "w")
    f.write("SpaciiScores\tpathogenScores\n")
    for i in range (len(markovScoresSpacii)):
        f.write(str(markovScoresSpacii[i])+"\t"+str(markovScoresPath[i])+"\n")
    f.close()
    
def getLogLike(model1, model2,seq): #takes in the two trained models and the sequence that needs to be scored
    Pmod1 = 1
    Pmod2 = 1
   
    for i in range(len(seq) - 1):
        first = seq[i]
        second = seq[i + 1]
        if first in baseIDx and second in baseIDx:
            i1 = baseIDx[first]
            j1 = baseIDx[second]
            prob1 = model1[i1][j1]
            prob2 = model2[i1][j1]
            
            prob1 = max(prob1, 1e-10)
            prob2 = max(prob2, 1e-10)

            Pmod1 += math.log(prob1)
            Pmod2 += math.log(prob2)
    return Pmod1 - Pmod2
    
def trainModel(model, data):


    counts = [[0 for _ in range(4)] for _ in range(4)]
    id2seq = getSeq(data)
    for seq in id2seq.values():
        for i in range(len(seq) - 1):
            first = seq[i]
            second = seq[i + 1]
            if first in baseIDx and second in baseIDx:
                counts[baseIDx[first]][baseIDx[second]] += 1

    for i in range(4):
        row_sum = sum(counts[i])
        if row_sum > 0:
            for j in range(4):
                model[i][j] = counts[i][j] / row_sum
        else:
            for j in range(4):
                model[i][j] = 0.25
    
    if "spacii" in data.lower():
        label = "Spacii"
    elif "pathogen" in data.lower():
        label = "Pathogen"
    else:
        label = "Unknown"

    print(f"\n====== {label} Transition Matrix ======")
    print("     A       C       G       T")
    bases = ["A", "C", "G", "T"]
    for i in range(4):
        row = model[i]
        formatted_row = "  ".join(f"{val:.4f}" for val in row)
        print(f"{bases[i]}  {formatted_row}")

    return model 
    

def getSeq(filename):
    f = open(filename)
    id2seq = {}
    currkey = ""
    for line in f:
        if line.find(">") == 0:
            currkey = line.rstrip()[1:]
            id2seq[currkey] = ""
        else:            
            id2seq[currkey] = id2seq[currkey] + line.rstrip()
    return id2seq
main()