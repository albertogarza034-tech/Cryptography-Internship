from sage.all import PolynomialRing, Integers, vector, ZZ
import sympy
import random
import numpy as np
from sage.matrix.constructor import Matrix


def public_parameters():
    q=sympy.randprime(10,30)
    qr=int(round(q/4))
    n=random.randint(2,qr)
    m=2**n
    k=random.randint(2,4) 
    
    return q,n,m,k

q,n,m,k=public_parameters()
print("q:",q)
print('n:',n)
print('m:',m)
print('k:',k)


vector_size=k
Rq = PolynomialRing(Integers(q), 'x')
x = Rq.gen()
Iq = Rq.ideal((x**m) + 1)
Qq = Rq.quotient_ring(Iq, 'x')



#creates a vector
def key_creation(vector_size, min_value, max_value):
    B = np.random.randint(min_value, max_value + 1, size=(vector_size, vector_size))  
    return np.column_stack(B)

#creates polynomial in Rq
def ring_Rq(vector,q,m):
    x=Qq.gen()
    poly = sum(coeff * x**i for i, coeff in enumerate(vector))
    return Qq(poly)

def random_integer_vector(dim, low=0, high=2):
    random_vector = np.random.randint(low, high, size=dim) 
    return ring_Rq(random_vector,q,m)


#creates vector polynomial in Rq
def vector_creation(min_value , max_value, k, q, m,vector_size):
    b = []
    for _ in range(k):
        vector = key_creation(vector_size, min_value, max_value)
        vector = vector.flatten()
        poly = ring_Rq(vector,q,m)
        b.append(poly)
    return b


#creates polynomial in R
def vector_to_polynomial(vector):
    S = PolynomialRing(ZZ, 'x')
    x = S.gen()
    poly = Qq(sum(coeff * x**i for i, coeff in enumerate(vector)))
    return Qq(poly)


# Function to create matrix A 
def matrix_creation(rows, cols, min_value, max_value, q, m):
    A = []
    for _ in range(rows):
        row = []
        for _ in range(cols):
            coeffs = np.random.randint(min_value, max_value , size=vector_size)
            poly = ring_Rq(coeffs, q, m)
            row.append(poly)
        A.append(row)
    return Matrix(Qq, A)


def key_generation():
    # Create s vector in Rq
    s = vector_creation(0, 1, k, q, m,k)
    s_vector = vector(s)
   
    #creates matrix A
    A = matrix_creation(k, k, 1, q, q, m)
    
    #creates e
    e=vector_creation(0, 1, k, q, m,k)
    e_vector=vector(e)


    #creates b
    b=(A*s_vector + e_vector)
    b_vector=(vector(b))
  

    return s_vector,A,e_vector,b_vector
    
s_vector,A,e_vector,b_vector=key_generation()


def encryption():
    w=np.array([1,1,1,1,1,1,1])
    
    w_poly=(vector_to_polynomial(w))
  
  
    q_2=int(round(q/2))
    w_q1=w_poly*q_2
    w_q=Qq(w_q1)
    
    
    e1=vector_creation(2, 3, k, q, m,k)
    e_1=vector(e1)
   

    r=vector_creation(2, 3, k, q, m,k)
    r_vector=vector(r)

    e2=random_integer_vector(n)
    e_2=Qq(vector_to_polynomial(e2))

    A_t=A.transpose()
    u=A_t*r_vector +e_1
    
    v=Qq(b_vector.inner_product(r_vector)+e_2+w_q)

    return v,u

v,u=encryption()

def decryption():
    wl = Qq(s_vector.inner_product(u))
    w_n=Qq(v-wl)
    coeffs=w_n.lift().coefficients(sparse=False)

    q_half=int(round(q/2))
    
    real=[]
    for item in coeffs:
        items=int(item)
        if abs(items-q_half)<abs(items-0):
            real.append((q_half))
        else:
            real.append(0)
    w_qnew=Qq(vector_to_polynomial(real)) 
    message=Qq(w_qnew/(q_half))
    
    return message

message=decryption()


print('\n')
print(message)