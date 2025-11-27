from pytokr import item, items
import math

def fase_1(a,m):
    for i in range(m):
        l = [0]*m
        l[i] = 1
        a[i] += l
    return a

def simplex(n,m,c,a,b,b_ind,no_b_ind,mat_B, iteracion):
    coef_b = [c[i] for i in b_ind]
    coef_nb = [c[i] for i in no_b_ind]
    mat_An = [[fila[i] for i in no_b_ind] for fila in a]

    # Calcular xb y z
    xb = [sum(mat_B[i][j]*b[j] for j in range(m)) for i in range(m)]
    z = sum(coef_b[i] * xb[i] for i in range(m))

    #Calcular costes reducidos 
    primer_paso = [sum(coef_b[j]*mat_B[j][i] for j in range(m)) for i in range(m)]
    segundo_paso = [sum(primer_paso[j]*mat_An[j][i] for j in range(m)) for i in range(n-m)]
    r = [coef_nb[i] - segundo_paso[i] for i in range(n-m)]

    r_neg = [no_b_ind[i] for i in range(len(r)) if r[i] < 0]
    if len(r_neg) == 0:
        return b_ind, no_b_ind, mat_B, xb, z, r, iteracion
    

    q = r_neg[0] #xq entra en la base

    #Calcular la d 
    mat_Aq = [fila[q] for fila in a]
    d = [(-1)*sum(mat_B[i][j]*mat_Aq[j] for j in range(m)) for i in range(m)]
    
    d_neg = [(d[i],i) for i in range(len(d)) if d[i] < 0]

    if len(d_neg) == 0:
        return b_ind, no_b_ind, mat_B, xb, float('inf'), r, iteracion
    
    #Calcular la longitud de paso

    theta =  [-xb[d_neg[i][1]]/d_neg[i][0] for i in range(len(d_neg))]
    minimo_theta = min(theta)
    index = theta.index(minimo_theta)
    p = d_neg[index][1]

    # Volver a pasar las variables
    no_b_ind.append(b_ind[p])
    b_ind[p]=q
    no_b_ind.remove(q)
    sorted(no_b_ind)

    #escrivimos la matriz E

    mat_E = [[1 if j == i else 0 for j in range(m)] for i in range(m)]
    for i in range(m):
        if i == p:
            mat_E[i][p] = -1/d[p]
        else:
            mat_E[i][p] = -d[i]/d[p]
    
    mat_B= [[sum(mat_E[i][k] * mat_B[k][j] for k in range(m)) for j in range(m)] for i in range(m)]


    print(f"Iteración {iteracion}: q= {q+1}, B(p)= {p+1}, theta* = {minimo_theta}, z= {z}")
    return simplex(n,m,c,a,b,b_ind, no_b_ind, mat_B, iteracion + 1)


n = int(item())
m = int(item())
c = [int(item()) for _ in range(n)]
a = []
for _ in range(m):
    a.append([int(item()) for _ in range(n)])

b = [int(item()) for _ in range(m)]


a1 = fase_1(a,m)
c1 = [0]*n + [1]*m
basicas_indices = [i for i in range(n, n+m)]
no_basicas_indices = [i for i in range(0,n)]
mat_B = [[1 if j == i else 0 for j in range(m)] for i in range(m)]

print("Inicio simplex primal con regla de Bland")
print("FASE I")
b_ind, no_b_ind, mat_B, xb, z, r, iteracion = simplex(n+m,m,c1,a1,b,basicas_indices,no_basicas_indices,mat_B,1)

if z == float('inf'):
    print(f"Problema no acotado, iteración {iteracion}")
elif z > 0:
    print(f"Problema no factible, iteración {iteracion}")
else:
    print(f"Solución básica factible encontrada, iteración {iteracion}")
    print()
    print("FASE II")
    if any(x>=n for x in b_ind):
        print("Ésta opción no la tenemos en cuenta")
    else:
        no_b_ind = [i for i in no_b_ind if i<n] 
        b_ind, no_b_ind, mat_B, xb, z, r, iteracion = simplex(n,m,c,a,b,b_ind, no_b_ind, mat_B,1)
    
    if z == float('inf'):
        print(f"Problema no acotado, iteración {iteracion}")
    
    else:
        print(f"Solución óptima encontrada, iteración {iteracion}, z = {z}")
        print("Fi simplex primal")

        print()
        print ("Solución óptima:")
        print(f"vb = {' '.join(str(i+1) for i in b_ind)}")
        print(f"xb = {' '.join(str(i) for i in xb)}")
        print(f"z = {z}")
        print(f"r = {' '.join(str(i) for i in r)}")

