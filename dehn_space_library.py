
import snappy
from PIL import Image #Python Imaging Library
from math import *
from time import *   #only used to check running times
from sage.all_cmdline import * 
from sage.groups.matrix_gps.linear import SL
#import sage
#import cmath
from sage.symbolic.relation import solve
from sage.rings.polynomial.polynomial_ring_constructor import PolynomialRing
from sage.calculus.var import var


from sage.misc.functional import gen
from sage.rings.rational_field import Q
from sage.misc.functional import numerical_approx as n
from sage.rings.imaginary_unit import I
from sage.plot.plot3d.tachyon import Plane
from sage.modules.free_module_element import free_module_element as vector
from sage.numerical.optimize import find_root
from sage.matrix.constructor import Matrix as matrix
import sage.rings.complex_mpfr
#import_statements(wordthatscausingerrors)


def rgb2int(r,g,b):
    return r + 256*(g + 256*b)

def frac(x):
    return x - floor(x)

def positive(vol, max_vol):   #all positive tetrahedra, coloured green, shaded in bands by volume
    ratio = vol/max_vol
    ratio = frac(10 * ratio) #num_bands = 10
    return rgb2int(0,int(127 + ratio * 128),0)               #GREEN

def negative(vol, max_vol):   #some negative tetrahedra, coloured blue, shaded in bands by volume
    ratio = vol/max_vol
    ratio = frac(10 * ratio) #num_bands = 10
    return rgb2int(0,0,int(127 + ratio * 128))                #BLUE

def allnegtet(vol, max_vol):
    ratio = vol/max_vol
    ratio = frac(10 * ratio) #num_bands = 10
    return rgb2int(100,int(127 + ratio * 128),100)             #LIGHT GREEN


def negvolpostet(vol, max_vol):
    ratio = vol/max_vol
    ratio = frac(10 * ratio) #num_bands = 10
    return rgb2int(100,100,int(127 + ratio * 128))                #LIGHT BLUE

def flatneg(vol, max_vol):
    return rgb2int(255,0,255) #lightpink!

def no_sol(vol, max_vol):
    return rgb2int(127,127,127)  #grey

def flat(vol, max_vol):
    return rgb2int(255,0,0)  #red

def dih(vol, max_vol):
    return rgb2int(222,33,128)   # burgandyish

def na(vol, max_vol):
    return rgb2int(0,127,127)  #cyan

def degen(vol, max_vol):
    return rgb2int(127,0,127)  #purple

def para(vol, max_vol):
    return rgb2int(200,0,100)  #pinkyred

def unrec(vol, max_vol):
    return rgb2int(255,255,255)   #white

def so3(vol, max_vol):
    return rgb2int(240,115,15)     #orange

def lines_of_so3(vol, max_vol):
    return rgb2int(247,192,10)     #orange-yellow

def vol_zero(vol, max_vol):
    return rgb2int(237,233,12)     #yellow

def flatish(vol, max_vol):
    return rgb2int(204,153,255)    #lilac

def imagin(vol, max_vol):
    return rgb2int(3, 252, 248)    #bright blue

def is_integral(z, tol):
    return z - floor(z) < tol * 0.9

def volextend(M):
    if M.solution_type() == 'no solution found':
        return 0
    else: 
        return M.volume()
    
#############################

#############################

def is_PSL_rep(M):
    N = M.copy()
    N.set_tetrahedra_shapes(M.tetrahedra_shapes('rect'))
    trA = N.fundamental_group().SL2C('a').trace()
    trB = N.fundamental_group().SL2C('b').trace()
    if (all(-1e-5 < i.imag() < 1e-5 for i in M.tetrahedra_shapes('rect'))   # tetrahedra are flat
        and -1e-5 < trA.imag() < 1e-5 and -1e-5 < trB.imag() < 1e-5         # real trace
        and 1e-5 < abs(trA) and 1e-5 < abs(trB)):                           # non vanishing trace
        return True
    else:
        return False
    
def is_PGL_rep(M):
    N = M.copy()
    N.set_tetrahedra_shapes(M.tetrahedra_shapes('rect'))
    trA = N.fundamental_group().SL2C('a').trace()
    trB = N.fundamental_group().SL2C('b').trace()
    if (all(-1e-2 < i.imag() < 1e-2 for i in M.tetrahedra_shapes('rect'))    # tetrahedra are flat
        and (-1e-2 < trA.real() < 1e-2 or -1e-2 < trB.real() < 1e-2)):       # one trace has zero real part
        return True
    else:
        return False
    ### return all(flat) and any(flips over)

###################################################

def is_identity(A):
    #checks if the matrix is the identity
    assert abs(A.det()-1) < 1e-10
    id = A.parent().identity_matrix()
    #We are in SL(2,C) not PSL(2,C) thus:
    return (A-id).norm() < 1e-5

def is_parabolic(A):
    #checks if the matrix is parabolic
    #print(A.det())
    assert abs(A.det()-1) < 1e-5
    return abs(A.trace() - 2) < 1e-5 or abs(A.trace() + 2) < 1e-5

def is_elliptic(A):
    #checks if the matrix is elliptic
    assert abs(A.det()-1) < 1e-10
    return abs(A.trace().real()) < 2 + 1e-5 and abs(A.trace().imag()) < 1e-4

def find_fix_pts(A):
    #returns the two fix points of the matrix A
    assert not is_parabolic(A)
    R = PolynomialRing(Q, 'z')
    z = var('z')
    g = (A[0][0]*z + A[0][1]) - (A[1][0]*z + A[1][1])*z
    s = solve(g,z)
    if len(s) == 2:
        x_0 = s[0].rhs().n()
        x_1 = s[1].rhs().n()
        return x_0, x_1
    
def conjugate(A,B):
    x0, x1 = find_fix_pts(A)
    x2 = (x1 + x0)/2
    P = matrix([[x2-x1, x0*(x1-x2)], [x2-x0, x1*(x0-x2)]])
    #This should be giving a matrix of [a,0][0,b] WHY IS IT NOT
    S = P*A*P**(-1)
    T = P*B*P**(-1)
    return S, T

def check_line(A,B):
    #print(A)
    #print(B)
    S, T = conjugate(A,B)
    #s0, s1 = find_fix_pts(S)
    #print(S)
    #print(T)
    t0, t1 = find_fix_pts(T)
    #want to check t0, t1 and 0 all lie on the same line either side of 0
    #if t0, t1 not close to 0 (or infty)
    #need t0/t1 to be negative - so theyre on opposite sides of 0
    if abs(t0) < 1e-10 and abs(t1) < 1e-10:
        return False
    if t0/t1 < 0:
        return True
    else:
        return False

def is_SO3_rep(M):
    N = M.copy()
    N.set_tetrahedra_shapes(M.tetrahedra_shapes('rect'))
    G = N.fundamental_group()
    A = G.SL2C('a')
    B = G.SL2C('b')
    if is_elliptic(A) and is_elliptic(B):
        if check_line(A,B):
            return True
    else:
        return False

def check_parabolic(M):
    N = M.copy()
    N.set_tetrahedra_shapes(M.tetrahedra_shapes('rect'))
    G = N.fundamental_group()
    A = G.SL2C('a')
    B = G.SL2C('b')
    return is_parabolic(A) and is_parabolic(B)

# def constant_lines_so3(M):
#     z,w = M.tetrahedra_shapes('rect')
#     if z.real() - w.real() < 1e-2:
#         if abs(z.real() - 1.3) < 1e-1:
#         #and abs(z.imag()) - 0.5 < 1e-1:
#             return True
        # if abs(z.real() - 1) < 1e-2:
        #     return True
        # elif abs(z.real()) < 1e-2:
        #     return True
        # if z.real() - 0.7 < 1e-2 or z.real() - 1 < 1e-2 or z.real() - 1.3 < 1e-2:
        #     return True
        # elif z.real() - 0.1 < 1e-2 or z.real() + 0.2 < 1e-2 or z.real() + 0.4 < 1e-2:
        #     return True
    
####################################

def part_flat(M):
    if any(-1e-2 < i.imag() < 1e-2 for i in M.tetrahedra_shapes('rect')):
        return True
    else:
        return False
    
# def is_dihedral(M):
#     if is_SO3_rep(M) and is_PGL_rep(M):
#         return True
#     else:
#         return False
    
def is_dihedral(M):
    N = M.copy()
    N.set_tetrahedra_shapes(M.tetrahedra_shapes('rect'))
    G = N.fundamental_group()
    A = G.SL2C('a')
    B = G.SL2C('b')
    #SL2C = SL(2,CC)
    #R = MatrixSpace(CC,2)
    epsilon = matrix(CC, 2,2,[[1e-5,0],[0,1e-5]])
    I1 = matrix(CC, 2,2, [[1,0],[0,1]])
    I2 = matrix(CC, 2,2,[[-1,0],[0,-1]])
    if I1 - epsilon < B**2 < I1 + epsilon or I2 - epsilon < B**2 < I2 + epsilon or I1 - epsilon < A**2 < I1 + epsilon or I2 - epsilon < A**2 < I2 + epsilon:
        if I1 - epsilon < A*B*A*B < I1 + epsilon or I2 - epsilon < A*B*A*B < I2 + epsilon:
            return True
        else:
            return False
    else:
        return False
    
# def is_imaginary(M):
#     if any(-1e-3 < i.real() -  0.8656441446299728510354800597368297990993873671 < 1e-3 for i in M.tetrahedra_shapes('rect')):
#         return True
#     else:
#         return False
# def is_imaginary(M):
#     if any(-1e-2 < i.real() - 1.524223742974438985719848444504660685854042762159945205908994316299986506630691 < 1e-2 for i in M.tetrahedra_shapes('rect')):
#         return True
#     else:
#         return False
def is_imaginary(M):
    if any(-1e-3 < i.real() < 1e-3 for i in M.tetrahedra_shapes('rect')):
        return True
    else:
        return False

###################################

def is_degenerate(M):
    if any(-1e-6 < i < 1e-6 for i in M.tetrahedra_shapes('rect')) or any(-1e-6 < 1/i < 1e-6 for i in M.tetrahedra_shapes('rect')) or any(-1e-6 < i.imag() < 1e-6 and -1e-6 < i.real() - 1 < 1e-6 for i in M.tetrahedra_shapes('rect')):
        return True
    else:
        return False
    
#solution_type = degenerate given by flat epsilon: 1e-2 and degenerate epsilon 1e-6
#I think we wanted to make this more precise so we have changed these epsilons.
# what was our logic in trying to split degenerate negative and positive up? Is this at all a helpful thing to clarify? 

####################################

def shape_type(M, FlatEpsilon = 1e-20, VolEpsilon = 1e-10):
    if M.solution_type() == 'contains degenerate tetrahedra' and is_degenerate(M):
        return "Degenerate" 
    elif M.solution_type != 'no solution found' and -VolEpsilon < volextend(M) < VolEpsilon:
        if is_PSL_rep(M):
            return "all flat positive tetrahedra" #Red
        elif is_dihedral(M):
            return "dihedral"
        elif is_PGL_rep(M):
            return "contains flat negative tetrahedra" #Pink
        elif is_SO3_rep(M):
            #if constant_lines_so3(M):
                #return "lines in s03"
            #else:
            return "so3"     #Orange
        elif check_parabolic(M):
            return "parabolic"      #purple-pink
        else:
            return "volume 0"   #Yellow
    #elif part_flat(M):
    #    return "part flat"     #lilac
    #if all(0 <= i.imag() <= FlatEpsilon for i in M.tetrahedra_shapes('rect')):
    #        if any(-DegEpsilon < i.real() < DegEpsilon or -DegEpsilon < i.real() - 1 < DegEpsilon or -DegEpsilon < 1/(i.real()) < DegEpsilon for i in M.tetrahedra_shapes('rect')):
    #            return "Degenerate positive"            #Purple
    #        else:
    #            return "all flat positive tetrahedra"   #Red
    
        #if any(-DegEpsilon < i.real() < DegEpsilon or -DegEpsilon < i.real() - 1 < DegEpsilon or -DegEpsilon < 1/(i.real()) < DegEpsilon for i in M.tetrahedra_shapes('rect')):
        #    return "Degenerate negative"                 #Orange
        #else:
        #    return "contains flat negative tetrahedra"   #Pink
    # elif is_imaginary(M):
    #        return "all imaginary"             #pale blue
    elif all(i.imag() >= FlatEpsilon for i in M.tetrahedra_shapes('rect')):
        return "all positive tetrahedra"               #Green
    elif all(i.imag() <= -FlatEpsilon for i in M.tetrahedra_shapes('rect')):
        return "all negative tetrahedra"                    #Light Green
    elif volextend(M) < 0 and any(i.imag() >= FlatEpsilon for i in M.tetrahedra_shapes('rect')):
        return "Negative volume, contains positive tetrahedra"      #Light Blue
    elif volextend(M) > 0 and any(i.imag() <= -FlatEpsilon for i in M.tetrahedra_shapes('rect')):
        return "contains negative tetrahedra"          #Blue
    elif M.solution_type() == "unrecognized solution type":
        return "unrecognized solution type"            #White
    else:
        return "Something weird"                       #Grey
    

#################################################################

choose_col = {"all positive tetrahedra" : positive,
              "all flat positive tetrahedra" : flat,
              "contains negative tetrahedra" : negative,
              "all negative tetrahedra" : allnegtet,
              "Negative volume, contains positive tetrahedra" : negvolpostet,
              "contains flat negative tetrahedra" : flatneg,
              "dihedral" : dih,
              "Degenerate" : degen,
              "parabolic" : para,
              "Something weird" : no_sol,
              "unrecognized solution type" : unrec,
              "volume 0" : vol_zero,
              "so3" : so3,
              "lines in so3": lines_of_so3,
              "part flat" : flatish,
              "all imaginary" : imagin
}

######################################################################

def walking_straight(M,p,q):
    walksteps = 100
    if p > 0:
        x = p+5
        y = x*q/p
    elif p < 0:
        x = p-5
        y = x*q/p
    else:
        x = 0
        y = q+5
    xwalkstep = (x-p)/walksteps
    ywalkstep = (y-q)/walksteps
    N = M.copy()
    for i in range(walksteps):
        N.dehn_fill((x - (i+1)*xwalkstep, y - (i+1)*ywalkstep), 0)
    return N

#####################################################################
#def create_dehn_pic(mfld, x, y, r, steps, label = 'canonical'):
def create_dehn_pic(mfld, x, y, w, h, stepsw, stepsh, label = 'canonical'):
    M_master = snappy.Manifold(mfld)
    #M_master = mfld
    M_master.set_peripheral_curves("shortest")
    #M_master.canonize()
    N = M_master.high_precision()
    N = M_master.copy()
    max_vol = N.volume()

    xmin = float(x-w)
    xmax = float(x+w)
    xsteps = int(stepsw)
    ymin = float(y-h)
    ymax = float(y+h)
    ysteps = int(stepsh)

    xstep = (xmax - xmin) / xsteps
    ystep = (ymax - ymin) / ysteps

    im = Image.new("RGB", (xsteps,ysteps))

    t = time()

    for i in range(xsteps):
        for j in range(ysteps):
            if(is_integral(i*xstep + xmin, xstep) and is_integral(j*ystep + ymin, ystep)):
                im.putpixel((i,ysteps-1-j), rgb2int(0,0,0)) #black at integral points, reflect across horizontal axis due to pixel coord conventions
            else:
                M = N.copy()  #cloning is faster than calling get_manifold again
                #M = walking_straight(N, i*xstep + xmin,j*ystep + ymin)
                M.dehn_fill((i*xstep + xmin,j*ystep + ymin),0)
                #print(M)
                try:
                    col = choose_col[shape_type(M)](volextend(M), max_vol)
                except: #Exception as e:
                    #This is a terrible hack
                    if abs(i*xstep + xmin) < 2 and abs(j*ystep + ymin) < 0.5:
                        col = no_sol(volextend(M), max_vol)
                    else:
                        print("Something went wrong at: (" + str(i*xstep + xmin) + " , " + str(j*ystep + ymin) + ")")
                        pass
                        #raise e("Something went wrong at: (" + str(i*xstep + xmin) + " , " + str(j*ystep + ymin) + ")")
                    #Exception("Something went wrong at: (" + str(i*xstep + xmin) + " , " + str(j*ystep + ymin) + ")")
                im.putpixel((i,ysteps-1-j), col)  #reflect across horizontal axis due to pixel coord conventions
    #name = str(mfld.triangulation_isosig(decorated=False))
    #name = mfld
    #name = mfld.name()
    if isinstance(mfld, str):
        name = mfld
    else:
        name = mfld.name()
    print( 'done Abi ' + name + ' in time: ' + str(time() - t))
    lab = "_(" + str(x) + "," + str(y) + ")_(h,w)=" + str(h) + ',' + str(w) + "_steps=" + str(stepsw) + ',' + str(stepsh) + "_" + label
    # this is stupid - why is it h,w then w,h????!!!
    im.save('abi_' + name + lab + '.png')

########################################################################


