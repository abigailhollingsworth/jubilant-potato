# This code was written by Henry Segerman and is inspired by the code in 
# https://www.segerman.org/dehn_surgery_images/dehn_surg_space.py
# He wrote this following an email enquiry from me about recreating the pictures of Dehn surgery space on 
# https://www.segerman.org/dehn_surgery_images.html

#!/Library/Frameworks/Python.framework/Versions/2.7/bin/python2.7-32
###above makes it use python2.7-32, the 32 bit version, which snappy needs

import snappy
import os
from PIL import Image #Python Imaging Library
from PIL import ImageDraw #??
from math import sqrt
from math import *
from time import *   #only used to check running times
from cmath import log

def rgb2int(r,g,b):
    return r + 256*(g + 256*b)

def frac(x):
    return x - floor(x)

def vol_to_brightness(vol, max_vol, num_bands = 10):
    if vol < 0:
        vol = -vol #otherwise cant see boundary from pos to neg!
        ratio = vol/max_vol
        ratio = frac(num_bands * ratio)
        return int(63 + ratio * 64)
    else:
        ratio = vol/max_vol
        ratio = frac(num_bands * ratio)
        return int(127 + ratio * 128)

def positive(vol, max_vol, num_bands = 10):   #all positive tetrahedra coloured green, shaded in bands by volume
    brightness = vol_to_brightness(vol, max_vol, num_bands = num_bands)
    return rgb2int(0,brightness,0)

def negative(vol, max_vol, num_bands = 10):   #some negative tetrahedra coloured blue, shaded in bands by volume
    brightness = vol_to_brightness(vol, max_vol, num_bands = num_bands)
    return rgb2int(0,0,brightness)

def no_sol(vol, max_vol, num_bands = 10):
    return rgb2int(127,127,127)  #grey

def flat(vol, max_vol, num_bands = 10):
    return rgb2int(255,0,0) #red

def na(vol, max_vol, num_bands = 10):
    return rgb2int(0,127,127)  #cyan

def degen(vol, max_vol, num_bands = 10):
    brightness = vol_to_brightness(vol, max_vol, num_bands = num_bands)
    return rgb2int(brightness,0,brightness) #purple

def unrec(vol, max_vol, num_bands = 10):
    return rgb2int(255,255,255)   #white

def is_positively_oriented(z):
    z = complex(z.real(),z.imag())
    if z.imag >= 0:
        return True
    else:
        return False
        
def is_flat(z, delta = 0.01):
    z1 = complex(z.real(),z.imag())
    z2 = 1/(1-z)
    z3 = (z-1)/z
    for z in [z1,z2,z3]:
        angle = (log(z).imag) % pi
        if abs(angle) < delta:
            return True
    return False

def is_degenerate(z, delta = 0.0001):
    z = complex(z.real(),z.imag())
    z2 = 1/(1-z)
    z3 = (z-1)/z
    if abs(z) < delta or abs(z2) < delta or abs(z3) < delta:
        return True
    else:
        return False
    
def my_solution_type(M, flat_delta = 0.01, bits_prec = 100):
    has_degenerate = False
    has_neg_vol = False
    is_all_flat = True
    tet_shapes = M.tetrahedra_shapes()
    # tet_shapes = M.tetrahedra_shapes(bits_prec = bits_prec)
    for tet_shape in tet_shapes:
        if is_degenerate(tet_shape['rect']):
            has_degenerate = True
            break
        else:
            if not is_positively_oriented(tet_shape['rect']):
                has_neg_vol = True
            if not is_flat(tet_shape['rect'], delta = flat_delta):
                is_all_flat = False
    if has_degenerate:
        return 'contains degenerate tetrahedra'
    if is_all_flat:
        return 'contains flat tetrahedra'
    if has_neg_vol:
        return 'contains negatively oriented tetrahedra'
    else:
        return 'all tetrahedra positively oriented'

choose_col = { 'not attempted' : na, 
	 'all tetrahedra positively oriented' : positive,
	 'contains negatively oriented tetrahedra' : negative,
	 'contains flat tetrahedra' : flat,
	 'contains degenerate tetrahedra' : degen,
	 'unrecognized solution type' : unrec,
	 'no solution found' : no_sol }
###########################################
def matrix_mult(Mat,v):
    return [Mat[0][0]*v[0] + Mat[0][1]*v[1], Mat[1][0]*v[0] + Mat[1][1]*v[1]]
    
def matrix_matrix_mult(Mat1,Mat2):
    return [[Mat1[0][0]*Mat2[0][0] + Mat1[0][1]*Mat2[1][0], Mat1[0][0]*Mat2[0][1] + Mat1[0][1]*Mat2[1][1]],
    [Mat1[1][0]*Mat2[0][0] + Mat1[1][1]*Mat2[1][0], Mat1[1][0]*Mat2[0][1] + Mat1[1][1]*Mat2[1][1]]]

def matrix_det(Mat):
    [[a,b],[c,d]] = Mat
    return a*d-b*c

def matrix_inv(Mat):
    [[a,b],[c,d]] = Mat
    det = matrix_det(Mat)
    return [[d/det,-b/det],[-c/det,a/det]]

def draw_NZ_circle(im, xmin, ymin, xstep, ystep, xsteps, ysteps, M, vol_fraction):
    #draw Neumann Zagier asymptotic circle
    draw = ImageDraw.Draw(im)
    dss_radius = pi/sqrt((1.0 - vol_fraction) * M.volume())
    pixel_radius_x = dss_radius / xstep
    pixel_radius_y = dss_radius / ystep
    pixel_origin_x = -xmin/xstep + 0.5  #0.5 is pixel centering stuff
    pixel_origin_y = -ymin/ystep + 0.5
    bbox = (pixel_origin_x - pixel_radius_x, ysteps - (pixel_origin_y + pixel_radius_y), pixel_origin_x + pixel_radius_x, ysteps - (pixel_origin_y - pixel_radius_y))
    #print bbox
    draw.ellipse(bbox, outline=rgb2int(255,255,255))
    
def NZ_volume(M, radius):
    return M.volume() - pi*pi/(radius*radius)
    
def draw_DSS_cusp_shape(M, M_name = None, output_dir = None, cusp_num = 0, x_range = (-5.0,5.0), y_range = (-5.0,5.0), xsteps = 400, ysteps = 400, scale_shape = False, subtract_NZ_vol = False, flat_delta = 0.01, num_bands = 10):
    
    t = time()
    if M_name == None:
        M_name = M.name()
    print("start " + M_name)

    xmin, xmax = x_range
    ymin, ymax = y_range
    xstep = (xmax - xmin) / xsteps
    ystep = (ymax - ymin) / ysteps

    max_vol = M.volume()

    cusp_shape = M.cusp_info(cusp_num).shape    #used in scale shape and in the quadratic vol estimate
    a, b = cusp_shape.real(), cusp_shape.imag()
    torus_area = b #1*b

    c = 1/sqrt(torus_area) 
    a,b = a/sqrt(torus_area), b/sqrt(torus_area) #rescaled so that cusp torus area is 1

    A = [[c,a],[0,b]]
    Ainv = [[b,-a],[0,c]]
    #inverse of {{c,a},{0,b}} is 1/bc {{b,-a},{0,c}}, but bc = 1  
    print('cusp shape:', cusp_shape)
    im = Image.new("RGB", (xsteps,ysteps))

    for i in range(xsteps):
        for j in range(ysteps):
            x = i*xstep + xmin
            y = j*ystep + ymin   
            if scale_shape:
                new_x, new_y = matrix_mult(Ainv, [x,y])
                intx, inty = round(float(new_x)), round(float(new_y))
                # intx, inty = floor(new_x), floor(new_y)
                intx2, inty2 = matrix_mult(A, [intx,inty])
            else:
                new_x, new_y = x,y
                intx2, inty2 = round(float(new_x)), round(float(new_y))
            if (abs(intx2 - x) < xstep*0.5) and (abs(inty2 - y) < ystep*0.5):
                im.putpixel((i,ysteps-1-j), rgb2int(0,0,0)) #black at integral points, reflect across horizontal axis due to pixel coord conventions
            else:
                M2 = M.copy()  #copying is faster than calling get_manifold again
                M2.dehn_fill((new_x, new_y), cusp_num)
                sol_type = M2.solution_type()
                if sol_type == 'no solution found' or sol_type == 'unrecognized solution type':
                    vol = 0.0
                else:
                    # sol_type = my_solution_type(M2, flat_delta = flat_delta)
                    vol = M2.volume()


                # try:
                #     sol_type = my_solution_type(M2, flat_delta = flat_delta)
                #     vol = M2.volume()
                # except:
                #     sol_type = 'no solution found'
                #     vol = 0.0
                # print(vol)
                    if subtract_NZ_vol:
                        if scale_shape:
                            r = sqrt(x*x+y*y)
                        else:
                            [x_temp, y_temp] = matrix_mult(A, [x,y])
                            r = sqrt(x_temp*x_temp+y_temp*y_temp)
                        vol = vol - NZ_volume(M, r)
                # if sol_type == 'contains negatively oriented tetrahedra':
                #     sol_type = 'all tetrahedra positively oriented' #hack!!
                col = choose_col[sol_type](vol, max_vol, num_bands = num_bands)
                im.putpixel((i,ysteps-1-j), col)  #reflect across horizontal axis due to pixel coord conventions
            
    print('done ' + M_name + ' in time: ' + str(time() - t))
    if output_dir == None:
      im.save(M_name + '_' + str(x_range) + 'x' + str(y_range) + '.png')
    else:
      im.save(output_dir + '/' + M_name + '_' + str(x_range) + 'x' + str(y_range) + '.png')

def draw_directory(input_dir, output_dir, x_range = (-5.0,5.0), y_range = (-5.0,5.0), scale_shape = False, subtract_NZ_vol = False):
    filenames = os.listdir(input_dir)
    print(filenames)
    for filename in filenames:
        if filename[0] != '.' and filename[-3:] == 'tri': #not systemfile and is a snappea triangulation file
            M_master = snappy.Manifold(input_dir + '/' + filename)
            draw_DSS_cusp_shape(M_master, M_name = filename, output_dir = output_dir, x_range = x_range, y_range = y_range, scale_shape = scale_shape, subtract_NZ_vol = subtract_NZ_vol)

# mfld_filename = 'm004_not_geometric_4_tets_eahdccddxbcgv.tri'
# M_master = snappy.Manifold(mfld_filename)
# draw_DSS_cusp_shape(M_master, M_name = mfld_filename, x_range = (-5.0,5.0), y_range = (-5.0,5.0), xsteps = 100, ysteps = 100, scale_shape = True, flat_delta = 0.01, subtract_NZ_vol = False)

