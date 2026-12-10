
#sage
#import sage
import snappy
import veering
from veering import taut, taut_polytope
from veering.veering_tri import is_veering
from sage.categories.cartesian_product import cartesian_product

labels = ["0","1","2"]
census=veering.veering_census()

for M in snappy.OrientableCuspedCensus(num_cusps=1)[:15]:
    trisig = M.triangulation_isosig()
    sig = trisig[:-4]
    n = M.num_tetrahedra()
    C = cartesian_product([labels]*n)
    D=["".join(a) for a in C]
    for angle in D:
        taut_sig = sig + angle
        try:
            if taut.is_taut(taut_sig):
                print(taut_sig)
                print("Layered:", taut_polytope.is_layered(taut_sig))
                print("Veering:", veering.veering_tri.is_veering(taut_sig))
            else:
                print("not" + taut_sig)
        except:
            #print("not taut " + taut_sig)
            pass

for M in veering.veering_census()[:20]:
    print(taut_polytope.is_layered(M))

