
import snappy
from sage.all_cmdline import * 


def write_glue_eqns(M):
    n = M.num_tetrahedra()
    z = PolynomialRing(QQ, n, 'z').gens()
    glue_matrix = M.gluing_equations('rect')[:-2]
    glue_eqns = []
    for i in range(n):
        #eqntable = []
        eqn = 1
        for j in range(n):
            #eqntable.append(z[j]^p[i][0][j] * (1-z[j])^p[i][1][j])
            eqn = eqn * z[j] ** glue_matrix[i][0][j] * (1-z[j]) ** glue_matrix[i][1][j]
        eqn = eqn - glue_matrix[i][-1]
        #print(eqntable)
        #print(eqn)
        glue_eqns.append(eqn)
    return glue_eqns

def write_hol_eqns(M):
    n = M.num_tetrahedra()
    z = PolynomialRing(CC, n, 'z').gens()
    hol_matrix = M.gluing_equations('rect')[-2:]
    hol_eqns = []
    for i in range(2):
        eqn = 1
        for j in range(n):
            eqn = eqn * z[j] ** hol_matrix[i][0][j] * (1-z[j]) ** hol_matrix[i][1][j]
        eqn = eqn - hol_matrix[i][-1]
        hol_eqns.append(eqn)
    return hol_eqns

def check_solns(M, tet_shapes):
    n = M.num_tetrahedra()
    if len(tet_shapes) == n:
        glue_eqns = write_glue_eqns(M)
        glue_solns = []        
        for eqn in glue_eqns:
            glue_solns.append(eqn(tet_shapes))
        return glue_solns
        # glue_matrix = M.gluing_equations('rect')[:-2]
        # glue_solns = []
        # for i in range(n):
        #     eqn = 1
        #     for j in range(n):
        #         eqn = eqn * tet_shapes[j] ** glue_matrix[i][0][j] * (1-tet_shapes[j]) ** glue_matrix[i][1][j]
        #     eqn = eqn - glue_matrix[i][-1]
        #     glue_solns.append(eqn)
        # return glue_solns
    else:
        return "incorrect number of tetrahedron shapes"

# def dehn_gluing_equation(M):
#     hol_eqns = write_hol_eqns(M)
#     (p,q) = PolynomialRing(RR)
#     p*ln(hol_eqns[0])+q*ln(hol_eqns[1]) = 2*pi*i

# def tet_to_dehn(M, tet_shapes):
#     hol_eqns = write_hol_eqns(M)


#def dehn_to_tet(M,p,q):


def manifold_traces(M):
    N = M.copy()
    N.set_tetrahedra_shapes(M.tetrahedra_shapes('rect'))
    G = N.fundamental_group()
    A = G.SL2C('a')
    B = G.SL2C('b')
    print(A.trace())
    print(B.trace())


def elim_eqns(M):
    n = M.num_tetrahedra()
    z = PolynomialRing(QQ, n, 'z').gens()
    glue_matrix = M.gluing_equations('rect')[:-2]
    glue_eqns = []
    for i in range(n):
        #eqntable = []
        eqn = 1
        for j in range(n):
            #eqntable.append(z[j]^p[i][0][j] * (1-z[j])^p[i][1][j])
            eqn = eqn * z[j] ** glue_matrix[i][0][j] * (1-z[j]) ** glue_matrix[i][1][j]
        eqn = eqn - glue_matrix[i][-1]
        #print(eqntable)
        #print(eqn)
        glue_eqns.append(eqn)
    eqid = ideal(i.numerator() for i in glue_eqns)
    print('Prime: ' + str(eqid.is_prime()))
    print(eqid.associated_primes())
    print(eqid.elimination_ideal(z[0]))
    print(eqid.elimination_ideal(z[1]))
    print(eqid.elimination_ideal(z[2]))
    A = eqid.associated_primes()[0]
    B = eqid.associated_primes()[1]
    print(A.elimination_ideal(z[0]))
    print(A.elimination_ideal(z[1]))
    print(A.elimination_ideal(z[2]))
    print(B.elimination_ideal(z[0]))
    print(B.elimination_ideal(z[1]))
    print(B.elimination_ideal(z[2]))


