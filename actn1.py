import random


def modinv(a, p):                    #functie inversul modular
    return pow(a, -1, p)


def mod(a, p):                       #functie modul
    return a % p


#----------generare numar prim----------

def generate_prime(bits=170):
    while True:
        p = random.getrandbits(bits)
        if p % 2 == 0:
            p += 1
        if pow(2, p-1, p) == 1:        #folosim teorema lui fermat
            return p


#----------rescriem polinomul cu Horner----------

def horner(coeff, x, p):
    result = coeff[-1]            #coef n

    for i in range(len(coeff)-2, -1, -1):    #parcurgem invers coeficientii
        result = (result * x + coeff[i]) % p

    return result


# ----------ENCODING----------

def encode(coeff, k, s, p):        #k-nr minim de puncte pt reconstructie,s-nr erori corectabile

    n = k + 2*s           #asiguram nr de puncte
    y = []

    for x in range(1, n+1):
        y.append(horner(coeff, x, p))  #aplicam horner pe fiecare coef

    return y


# ---------- Free coefficient (1 inversion version) ----------

def free_coefficient(A, z, p):

    numerator = 0
    denominator = 1
    den_list = []

    for i in A:
        d = 1
        for j in A:
            if i != j:
                d = (d * (j-i)) % p
        den_list.append(d)
        denominator = (denominator * d) % p

    for idx, i in enumerate(A):
        term = (z[i-1] * (denominator // den_list[idx])) % p
        numerator = (numerator + term) % p

    fc = (numerator * modinv(denominator, p)) % p
    return fc


# ----------multiplicare polinomiala----------

def poly_mult(A, B, p):

    res = [0]*(len(A)+len(B)-1)

    for i in range(len(A)):
        for j in range(len(B)):
            res[i+j] = (res[i+j] + A[i]*B[j]) % p

    return res


# ---------- Polynomial reconstruction ----------

def reconstruct(A, z, p):

    P = [0]

    for i in A:

        L = [1]
        denom = 1

        for j in A:
            if i != j:

                L = poly_mult(L, [-j,1], p)
                denom = (denom*(i-j)) % p

        factor = (z[i-1] * modinv(denom, p)) % p
        L = [(c*factor) % p for c in L]

        if len(P) < len(L):
            P += [0]*(len(L)-len(P))

        for k in range(len(L)):
            P[k] = (P[k] + L[k]) % p

    return P


# ---------- Decode (s = 1) ----------

def decode(z, k, s, p):

    n = k + 2*s

    for i in range(n):
        for j in range(i+1, n):
            for l in range(j+1, n):

                A = [i+1, j+1, l+1]

                fc = free_coefficient(A, z, p)

                if fc == 0:
                    return reconstruct(A, z, p)

    return None


#----------example----------

p = 11

k = 3
s = 1

coeff = [0,7,2]  # P(x) = 2x² + 7x

print("Polynomial coefficients:", coeff)

y = encode(coeff, k, s, p)
print("Encoded:", y)

# introduce one error
z = y.copy()
z[1] = 2

print("Received:", z)

poly = decode(z, k, s, p)

print("Decoded polynomial:", poly)
