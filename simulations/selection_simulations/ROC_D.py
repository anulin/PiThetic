# -*- coding: cp1251 -*-

# !/usr/bin/env python3
import math

from sklearn.metrics import roc_curve, auc, precision_recall_curve, average_precision_score
from itertools import combinations, chain
from matplotlib import pyplot as plt
from numpy import random as ra
import numpy as np

ind = 10
size = 50000
array = np.zeros([size, ind, 1500])


def harmonic(n):
    return sum(1 / (i) for i in range(1, n + 1))


all_D = []
all_D2 = []
all_D22 = []
nn="5-11"

for suf in ["5e-2",'0']:
    for i in range(5, 11):#(2,11)
        array = np.zeros([size, ind, 1500])
        testn = -1
        with open(f"msms_t_{i }SI_"+suf+".txt") as file:
            for line in file:
                if line.startswith("//"):
                    testn += 1
                if line and line[0].isdigit() and not (len(line) > 1 and line[1] == 'x'):

                    for i in range(ind):
                        array[testn, i, :len(line) - 1] = list(line[:-1])
                        line = file.readline()

        j = ind
        c1 = (j + 1) / 3 / (j - 1) - 1 / harmonic(j - 1)
        e1 = c1 / harmonic(j - 1)
        c2 = 2 * (j ** 2 + j + 3) / 9 / j / (j - 1) - (j + 2) / harmonic(j - 1) / j + sum(
            1 / i ** 2 for i in range(1, j)) / harmonic(j - 1) ** 2
        e2 = c2 / (harmonic(j - 1) ** 2 + sum(1 / i ** 2 for i in range(1, j)))
        frqs = np.sum(array, axis=1)
        pi = (np.sum(array, axis=1) / ind - (np.sum(array, axis=1) / ind) ** 2) * 2 * ind / (ind - 1)
        muts = np.any(array, axis=1).sum(axis=1)

        with np.errstate(divide='ignore', invalid='ignore'):

            D = (np.sum(pi, axis=1) - muts / harmonic(j - 1)) / (muts * e1 + e2 * muts * (muts - 1)) ** 0.5
            # flt=2#np.median(muts)

            # D=D[muts==flt]
            # D=np.nan_to_num(D)
            a=(muts-1)/muts*(11*j**2-7*j+6)/9/j/(j-1)/(harmonic(j-1)**2+sum(1/i**2 for i in range(1,j)))
            c=(a+ (j+1)/muts/3/(j-1) -1/harmonic(j-1)**2)
            D2=(np.sum(pi,axis=1)/muts-1/harmonic(j-1))#/(a+ (j+1)/muts/3/(j-1) -1/harmonic(j-1)**2 )**0.5
            #D22 = (np.sum(pi, axis=1) / muts - 1 / harmonic(j - 1)) / vars[muts + 1] ** 0.5
            # D2=D2[muts==flt]

        if suf!='0':
            all_D.append([D[np.isfinite(D)],np.ones((np.isfinite(D)).sum())])
            all_D2.append([D2[np.isfinite(D2)],np.ones((np.isfinite(D2)).sum())])
            #all_D22.append([D22[np.isfinite(D22)],np.ones((np.isfinite(D22)).sum())])
        else:
            all_D.append([D[np.isfinite(D)], np.zeros((np.isfinite(D)).sum())])
            all_D2.append([D2[np.isfinite(D2)], np.zeros((np.isfinite(D2)).sum())])
            #all_D22.append([D22[np.isfinite(D22)], np.zeros((np.isfinite(D22)).sum())])

metrics = {
    'D': all_D,
    #"D''": all_D22,
    "D'": all_D2
}
print('lenall_D',len(all_D))
plt.figure(figsize=(10, 6))

for label, data in metrics.items():
    y_scores = -np.concatenate([pair[0] for pair in data])
    y_true = np.concatenate([pair[1] for pair in data])

    print(len(data))

    fpr, tpr, _ = roc_curve(y_true, y_scores)
    roc_auc = auc(fpr, tpr)

    plt.plot(fpr, tpr, lw=2, label=f'{label} (AUC = {roc_auc:.3f})')

    plt.title(f'D ROC curve')
    plt.xlabel('False Positive Rate (FPR)')
    plt.ylabel('True Positive Rate (TPR)')
    plt.grid(True, linestyle='--', alpha=0.5)
    plt.legend()



plt.savefig("D_Roc"+str(nn)+".png", dpi=300, bbox_inches='tight')
plt.close()
