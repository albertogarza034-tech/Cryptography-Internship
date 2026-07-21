import numpy as np
n = 5
vector_size = n
min_value = 100
max_value = 10000

def key_creation(n, vector_size, min_value, max_value):
    B = np.random.randint(min_value, max_value + 1, size=(n, vector_size))  
    return B
B=key_creation(n, vector_size, min_value, max_value)


def gram_schmidt(basis):
  basis = np.array(basis, dtype=np.float64)
  newBasis = np.zeros(basis.shape)

  newBasis[0] = basis[0]
  
  for i in range(1, basis.shape[0]):
    
    for j in range(i):
      
      mu = np.dot(basis[i], newBasis[j]) / np.dot(newBasis[j], newBasis[j])
      basis[i] =  basis[i] - mu * newBasis[j]

    newBasis[i] = basis[i]
  
  return newBasis



def LLL(V,delta=0.75):
    V = np.array(V, dtype=np.float64)
    n,m=V.shape
    k = 1
    while k < n:
        Q=gram_schmidt(V)
        for j in range(k-1, -1, -1):
            mu =np.dot(V[k], Q[j]) / (np.linalg.norm(Q[j])**2)
            V[k] = V[k] - (round(mu) * V[j])
            Q=gram_schmidt(V)
             
        mu_k = np.dot(V[k], Q[k-1]) / (np.linalg.norm(Q[k-1])**2)
        if (np.linalg.norm(Q[k])**2) >= (delta - mu_k**2) * \
        (np.linalg.norm(Q[k-1])**2):
            k += 1
        else:
            V[[k, k-1]] = V[[k-1,k]]
            k = max(k-1, 1)
            Q=gram_schmidt(V)
    

    return V.astype(int)
