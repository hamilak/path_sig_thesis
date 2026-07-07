import numpy as np
import iisignature as isig

multi_indexes = [
   (1), (2), (1,1), (1,2), (2,1), (2,2), (1,1,1), (1,1,2), (1,2,1), (1,2,2), (2,1,1), (2,1,2), (2,2,1), (2,2,2)
]

t = np.linspace(0,5,100)

X_1 = 3+t
X_2 = (3+t)**2

path = np.column_stack((X_1, X_2))

depth = 3

sig = isig.sig(path, depth)

for I, value in zip(multi_indexes, sig):
    print(f"S^{I} = {value}")