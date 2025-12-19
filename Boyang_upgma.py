distanceMatrix = [[0 ,12,12,13,15,15],
                  [12, 0, 2, 6, 8, 8],
                  [12, 2, 0, 6, 9, 9],
                  [13, 6, 6, 0, 8, 8],
                  [15, 8, 9, 8, 0, 4],
                  [15, 8, 9, 8, 4, 0]]
speciesList = ["M_Spacii", "T_Pain", "G_Unit", "Q_Doba", "R_Mani", "A_Finch"]

def UPGMA(dM, sp):
    global heights
    heights = [0.0 for _ in sp]
    while len(dM) > 1:
        row, col = findSmallest(dM)
        merge_height = dM[row][col]
        saved = [(dM[row][i], dM[col][i]) for i in range(len(dM))]
        dM = updateMatrix(dM, row, col, saved)
        sp = updateSpecies(sp, row, col, merge_height)
    print("Final Tree with distances:", sp[0])
    with open("Boyang_UPGMA.txt", "w") as f:
        f.write(sp[0] + "\n")
    
def findSmallest(dM):
    min_val = float('inf')
    row, col = 0, 0
    for i in range(len(dM)):
        for j in range(i):
            if dM[i][j] < min_val:
                min_val = dM[i][j]
                row, col = i, j
            elif dM[i][j] == min_val:
                if (j, i) < (col, row):
                    row, col = i, j
    return row, col

def updateSpecies(sp, r, c, height):
    if r < c:
        r, c = c, r
    sp[r] = f"({sp[c]},{sp[r]}:{height})"
    del sp[c]
    return sp
   
def updateMatrix(dM,row,col, saved): #the input is the previous stage of the matrix and the row and column of the minimum 
                              #distance pair in the matrix. These are the columns that should be replaced in the new matrix
                              #for the adventurous:https://en.wikipedia.org/wiki/UPGMA
    n = len(dM)
    newMat = []

    for i in range(n):
        if i != row and i != col:
            d1, d2 = saved[i]
            avg = (d1 + d2) / 2
            dM[row][i] = avg
            dM[i][row] = avg
    for i in range(n):
        if i == col:
            continue
        newRow = []
        for j in range(n):
            if j == col:
                continue
            newRow.append(dM[i][j])
        newMat.append(newRow)
    return newMat


UPGMA(distanceMatrix,speciesList)
