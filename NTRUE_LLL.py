from ternary import f_ternary_vector, g_ternary_vector, vector_to_polynomial
import sympy
from math import gcd
from sage.all import PolynomialRing, ZZ, Integers
import numpy as np
from sage.matrix.constructor import zero_matrix, block_matrix, matrix
from LLL_algorithm import LLL

d=1
def parameters(d):
    while True:
        n=29
        p=sympy.randprime(5,150)
        q=sympy.randprime((6*d+1)*p,3000)
        if gcd(p,q)==1 and gcd (n,q)==1:   
             return n, p, q

n, p, q = parameters(d)


f=f_ternary_vector(n, d)

g=g_ternary_vector(n, d)
f_poly=vector_to_polynomial(f)
g_poly=vector_to_polynomial(g)


def ring_Rp(vector):
    Rp=PolynomialRing(Integers(p),'x')
    x=Rp.gen()
    Iq=Rp.ideal((x**n)-1)
    Qp=Rp.quotient_ring(Iq,'x')
    x=Qp.gen()
    poly = sum(coeff * x**i for i, coeff in enumerate(vector))
    return poly

def ring_Rq(vector):
    Rq=PolynomialRing(Integers(q),'x')
    x=Rq.gen()
    Iq=Rq.ideal((x**n)-1)
    Qq=Rq.quotient_ring(Iq,'x')
    x=Qq.gen()
    poly = sum(coeff * x**i for i, coeff in enumerate(vector))
    return poly

def key_creation():
    #poly in rings
    f_q=ring_Rq(f_poly)
    f_p=ring_Rp(f_poly)

    #inverse polys
    f_qinv=f_q**(-1)
    f_pinv=f_p**(-1)

    #computed h
    h=f_qinv*g_poly
    h_poly=ring_Rq(h)
    return f_qinv,f_pinv,h_poly,f_q
   
f_qinv,f_pinv,h_poly,f_q=key_creation()


#makes plaintext message
vector_size=1
min_value=1
max_value=p*(1/2)
def m_creation(n, vector_size, min_value, max_value):
    M = np.random.randint(min_value, max_value + 1, size=(n, vector_size))  
    return M
M=m_creation(n, vector_size, min_value, max_value)
m=vector_to_polynomial(M)



def encryption():
    #make r
    r=g_ternary_vector(n,d)
    r_poly=vector_to_polynomial(r)

    #make e ciphertext
    e=ring_Rq(r_poly*h_poly*p + m)
    return e
    
e=encryption()

def decryption():
    a_poly=ring_Rq(e*f_q)
    ahat=ZZ['x']([coeff.lift_centered() for coeff in a_poly.lift()])
    b_poly=ring_Rp(ahat*f_pinv)
    return b_poly

b_poly=decryption()



#attack attempt
rank = n -1
#makes sure to include coefficents of zero to ensure dimensions line up
def coefficient(h_poly,rank):
    coeffs=h_poly.lift().coefficients(sparse=False)
    full= [0] * (rank + 1)
    for i,coeff in enumerate(coeffs):
        full[i]=int(coeff)
    return full  
coeffs = coefficient(h_poly, rank)

def permutations(coeffs):
    n = len(coeffs)
    return matrix([[coeffs[(j-i) % n] for j in range(n)] for i in range(n)])

cycle = permutations(coeffs)
cycles = matrix(cycle)

def lattice(n,q,cycles): 
    identity = matrix.identity(n)
    zero=matrix(zero_matrix(n))
    qI = matrix.identity(n)*q
    M = block_matrix([[identity, cycles], [zero, qI]])        
    return M

M= lattice(n,q,cycles)

M_num=np.array(M)
Reduced = LLL(M_num)

#finds nonzero vector rows

def svp_nonzero(basis):
    basis = np.array(basis, dtype=np.float64)
    n, m = basis.shape
    shortest_vector = None
    shortest_length = np.inf

    for i in range(n):
        vector = basis[i]
        length = np.linalg.norm(vector)
        if length > 0 and length < shortest_length:
            shortest_vector = vector
            shortest_length = length

    if shortest_vector is None:
        raise ValueError("All vectors in the basis are zero vectors.")
    
    return shortest_vector.astype(int)

short=svp_nonzero(Reduced)
half = len(short) // 2
f_coeffs = short[:half]
g_coeffs=short[half:]



def coeffs_to_poly(ternary):
    S = PolynomialRing(ZZ, 'x')
    x = S.gen()
    poly = sum(c * x**i for i, c in enumerate(ternary))
    return poly

g_poly1 = coeffs_to_poly(g_coeffs)
f_poly1 = coeffs_to_poly(f_coeffs)



def decode():
    f_p1=ring_Rp(f_poly1)
    f_p1inv=f_p1**-1
    a_poly1=ring_Rq(e*f_poly1)
    ahat1=ZZ['x']([coeff.lift_centered() for coeff in a_poly1.lift()])
    b_poly1=ring_Rp(ahat1*f_p1inv)
    return b_poly1

def Hadamard_check(Reduced):
    h=abs(np.linalg.det(Reduced))
    length=1
    for j in range(0,len(Reduced)):
        length*= np.linalg.norm(Reduced[j])
    H=(h/length)**(1/n)  
    return H
H=Hadamard_check(Reduced) 
print(H)




print("n value is",n)
print("h(x) is" , h_poly)
print("plaintext message is:" , m)
print("decrypted message is" , b_poly)
print(f"recovered f polynomial: {f_poly1}")
print("recovered messsage is", decode())
