"""CitcomS_to_DREX_M.py

Convert the CITCOMs output (GDA.h5: coordinates, GDA.NNNNN.h5: fields) in the
input files of D-REX_M (vtpNNNNN.h5, saved in the current folder) with
velocity (V1,V2,V3), temperature (Tk), pressure (Pr) and fraction of
deformation accommodated by dislocation creep (Fd).

Python version of CitcomS_to_DREX_M.m: same parameters and same vtp files.
It needs numpy, scipy, h5py and matplotlib.

Set the parameters in section A, then run:  python3 CitcomS_to_DREX_M.py
"""
# Steps:
# A)  parameters
# B)  CITCOMs grid, PREM pressure and output grid
# C)  for each file: read the fields of each cap, convert the units and
#     compute Fd from the stress, the temperature and the grain size (readcap)
# C1) gridmod = 1: save them as they are
# C2) gridmod = 2,3: interpolate them on the Yin-Yang grid
# D)  figure of one layer, to check the result
# E)  save the grid, the fields and the time
#
# Order of the nodes in the vtp files: the radial nodes vary fastest, then
# longitude and colatitude, and then the caps, or the Yin and Yang grids
import time as clock

import h5py
import matplotlib
matplotlib.use('Agg')  # the figures are saved in png files
import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree

# A) INPUT ####################################################################

# Eulerian grid saved in the vtp files. No flag is needed in drexm_input.dat:
# D-REX_M recognizes the grid from the content of the first vtp file
#
# gridmod = 1: original CITCOMs grid (caps). The fields are not interpolated
# gridmod = 2: Yin-Yang grid, with the radial nodes of CITCOMs (variable spacing)
# gridmod = 3: Yin-Yang grid, with constant spacing along the 3 axes
gridmod = 1

# Yin-Yang grid (not used when gridmod = 1): same as in drexm_input.dat
# To have same node distance along long. and colat:
#  colatnum = (phinum - 3 ) / 3 + 3
phinum = 272   # nodes along longitude
colatnum = 92  # nodes along colatitude

# Radial axis of the Yin-Yang grid (used only when gridmod = 3)
rnum = 113
rmin = 3606e3
rmax = 6371e3

# Grain size of olivine (mm), used to compute Fd with the olivine flow laws
# Fd increases with the grain size: test 3 and 10 mm as extreme cases
grainsize = 5

# Depth (km) of the layer to be plotted
depthplot = 0

# Path to the CITCOMs files (with / at the end)
path = './'

# Numbers of the CITCOMs files to be converted: first, step, last
fstart, fstep, fend = 20400, 100, 20400

# Scaling factors
sec2year = 365.25*86400
earth_radius = 6371e3  # m
therm_diff = 1e-6  # m^2/s
eta_ref = 1.0e21  # Pa s
velocity_scale = therm_diff/earth_radius  # To m/s
stress_scale = therm_diff*eta_ref/earth_radius**2  # To Pa
t_conversion = earth_radius**2/therm_diff  # To sec

# Duration of the flow of the first file (s): D-REX_M uses it only for Tinit
dt = sec2year*1e5

# Fields of the vtp files
names = ('V1', 'V2', 'V3', 'Tk', 'Pr', 'Fd')

# FUNCTIONS ###################################################################


def olivinefd(eII, T, P, d):
    """Fraction of deformation accommodated by dislocation creep in dry olivine
    with diffusion and dislocation creep active at the same stress s (MPa):

      eII = Adiff*s + Adisl*s^3.5 ;   Fd = Adisl*s^3.5/eII

    eII = second invariant of the strain rate tensor (1/s), T (K), P (Pa),
    d = grain size (mm). Flow laws of Hirth and Kohlstedt (2003), activation
    energies and volumes as in Becker (2006, GJI). The factors 1.5 and 5.92
    convert the laboratory uniaxial tests to second invariants.
    """
    R = 8.314
    n = 3.5

    # Logarithm of Adiff (1/(MPa s)) and Adisl (1/(MPa^3.5 s))
    lAdiff = np.log(1.5*1.5e9) - 3*np.log(d*1e3) - (375e3 + 6e-6*P)/(R*T)
    lAdisl = np.log(5.92*1.1e5) - (530e3 + 14e-6*P)/(R*T)

    leII = np.log(np.maximum(eII, 1e-30))

    # Solve for x = log(s) with the Newton method. First guess: the stress of
    # the weakest mechanism
    x = np.minimum(leII - lAdiff, (leII - lAdisl)/n)
    for _ in range(50):
        e1 = np.exp(lAdiff + x - leII)    # diffusion creep/total
        e2 = np.exp(lAdisl + n*x - leII)  # dislocation creep/total
        dx = np.log(e1 + e2)*(e1 + e2)/(e1 + n*e2)
        x -= dx
        if np.abs(dx).max(initial=0) < 1e-8:
            break

    return e2/(e1 + e2)


def yin2yang(p, c):
    """Longitude and colatitude (radians) of a point of a grid in the other grid"""
    # The Yang grid is the Yin grid rotated: x -> -x, y -> z, z -> y. The same
    # function is used from Yin to Yang and from Yang to Yin
    pp = np.arctan2(np.cos(c), -np.sin(c)*np.cos(p))
    cc = np.arccos(np.clip(np.sin(p)*np.sin(c), -1, 1))
    return pp, cc


def prempressure(r):
    """PREM pressure (Pa) at the radii r (m)"""
    # Radius(km), P(GPa)
    PREM = np.array([
        6371.0, 0.0, 6368.0, 0.0, 6368.0, 0.0, 6356.0, 0.3, 6356.0, 0.3,
        6346.6, 0.6, 6346.6, 0.6, 6300.0, 2.2, 6291.9, 2.5, 6291.0, 2.5,
        6200.0, 5.5, 6151.0, 7.1, 6151.0, 7.1, 6100.0, 8.9, 6000.0, 12.3,
        5971.0, 13.4, 5971.0, 13.4, 5900.0, 16.0, 5800.0, 19.9, 5771.0, 21.0,
        5771.0, 21.0, 5701.0, 23.8, 5701.0, 23.8, 5600.0, 28.3, 5500.0, 32.8,
        5400.0, 37.3, 5300.0, 41.9, 5200.0, 46.5, 5100.0, 51.2, 5000.0, 55.9,
        4900.0, 60.7, 4800.0, 65.5, 4700.0, 70.4, 4600.0, 75.4, 4500.0, 80.4,
        4400.0, 85.5, 4300.0, 90.6, 4200.0, 95.8, 4100.0, 101.1, 4000.0, 106.4,
        3900.0, 111.9, 3800.0, 117.4, 3700.0, 123.0, 3630.0, 127.0,
        3600.0, 128.8, 3500.0, 134.6, 3480.0, 135.8]).reshape(-1, 2)
    # np.interp needs increasing radii: the table is read from the last line
    return np.interp(r, PREM[::-1, 0]*1e3, PREM[::-1, 1])*1e9


def readcap(fid, x, cap, PrPREM):
    """Fields of a cap in SI units, arrays (columns, radial nodes)"""
    nr = x.shape[-2]
    rA = x[..., 2].astype(float).reshape(-1, nr)*earth_radius

    # Velocity to m/s
    vel = fid['velocity'][cap].astype(float)*velocity_scale
    V1A = vel[..., 1].reshape(-1, nr)  # Vlon   in D-REX_M is V1, while in CITCOMs is V2
    V2A = vel[..., 2].reshape(-1, nr)  # Vrad   in D-REX_M is V2, while in CITCOMs is V3
    V3A = vel[..., 0].reshape(-1, nr)  # Vcolat in D-REX_M is V3, while in CITCOMs is V1

    # Unscale temperature and add adiabatic gradient 0.5 K/km
    TkA = 273.15 + fid['temperature'][cap].astype(float).reshape(-1, nr)*2000
    TkA += 5e-4*(earth_radius - rA)

    # Set PREM pressure
    PrA = np.tile(PrPREM, (len(TkA), 1))

    # The normal stress components contain the mechanical pressure,
    # need to be subtracted to get the deviatoric stress tensor
    # Order: theta_theta, fi_fi, r_r, theta_fi, theta_r, fi_r
    ss = fid['stress'][cap].astype(float).reshape(-1, nr, 6)*stress_scale
    ss[..., :3] += fid['pressure'][cap].astype(float).reshape(-1, nr, 1)*stress_scale

    # Second invariant of deviatoric stress tensor
    sIIA = np.sqrt(0.5*(ss[..., :3]**2).sum(-1) + (ss[..., 3:]**2).sum(-1))

    # Second invariant of strain rate tensor (1/s)
    eIIA = sIIA/(2*fid['viscosity'][cap].astype(float).reshape(-1, nr)*eta_ref)

    # Fraction of deformation accommodated by dislocation creep (0 - 1),
    # from the flow laws of olivine. Below 410 km they are not valid: Fd = 1 and
    # it is given only by fractdislrock in drexm_input.dat
    FdA = np.ones_like(TkA)
    um = earth_radius - rA <= 410e3
    FdA[um] = olivinefd(eIIA[um], TkA[um], PrA[um], grainsize)

    return dict(zip(names, (V1A, V2A, V3A, TkA, PrA, FdA)))


def plotlayer(lon, colat, R, layer, fname):
    """Map (Mollweide projection) of the fields at given radius, for all grids.
    Each point of the map has the value of the closest node"""
    def xyz(p, c):
        return np.stack([np.sin(c)*np.cos(p), np.sin(c)*np.sin(p), np.cos(c)], -1)

    # Points of the map, every 0.5 degrees, and the closest node of each of them
    p, c = np.meshgrid(np.radians(np.arange(-179.75, 180, 0.5)),
                       np.radians(np.arange(0.25, 180, 0.5)))
    node = cKDTree(xyz(lon.ravel(), colat.ravel())).query(xyz(p, c))[1]

    # Velocities: colors symmetric around 0. Other fields: from the minimum to the maximum
    units = dict(V1=' (m/s)', V2=' (m/s)', V3=' (m/s)', Tk=' (K)', Pr=' (Pa)', Fd='')
    fig = plt.figure(figsize=(15, 7.2), constrained_layout=True)
    for n, q in enumerate(names):
        ax = fig.add_subplot(2, 3, n + 1, projection='mollweide')
        C = layer[q].ravel()[node]
        cmin, cmax = C.min(), C.max()
        if q[0] == 'V':
            cmap, cmax = 'RdBu_r', np.abs(C).max()
            cmin = -cmax
        else:
            cmap = 'viridis'
        if cmax - cmin <= 1e-6*abs(cmax):  # constant field
            cmin, cmax = 0.99*cmin, 1.01*cmax
        im = ax.pcolormesh(p, np.pi/2 - c, C, shading='nearest', cmap=cmap, vmin=cmin, vmax=cmax)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title('%s%s - R = %g km' % (q, units[q], round(R/1e3, 1)))
        fig.colorbar(im, ax=ax, orientation='horizontal', shrink=0.7)
    fig.savefig(fname, dpi=120)
    plt.close(fig)


def createfields(fid, num, chunk):
    """Datasets of the fields: single precision, compressed with gzip
    (D-REX_M uncompresses them when loading)"""
    for q in names:
        fid.create_dataset('Nodes/' + q, (num,), 'f4', chunks=(chunk,),
                           compression='gzip', compression_opts=4, shuffle=True)

# B) Read CITCOMs coordinate file and define the output grid ##################


if gridmod not in (1, 2, 3):
    raise SystemExit('gridmod must be 1, 2 or 3')

coordfile = h5py.File(path + 'GDA.h5', 'r')
coord = coordfile['coord']  # (cap, colat, lon, r, 3): colatitude, longitude, radius
ncaps, ncolat, nlon, nr = coord.shape[:4]
nodenumA = nr*nlon*ncolat

# CITCOMs radial nodes
rcit = coord[0, 0, 0, :, 2].astype(float)*earth_radius
PrPREM = prempressure(rcit)

if gridmod == 1:

    # Original CITCOMs grid
    # Longitude and colatitude do not change along the radius: one value for each column
    r = rcit
    colatcap, loncap = np.moveaxis(coord[:, :, :, 0, :2].astype(float), -1, 0)

    print('\n Original CITCOMs grid: %d caps of %d x %d columns, %d radial nodes from %12.5em to %12.5em'
          % (ncaps, nlon, ncolat, nr, r[0], r[-1]))
    print(' The Eulerian grid in drexm_input.dat does not need to be changed: it is not used for the CITCOMs fields\n')

else:

    # YIN-YANG grids: same as in drexm_input.dat

    # Each of the two grids covers 270 degrees along longitude and 90 along colatitude,
    # plus one node on each side, where the grids overlap
    # Axis 1: longitude, axis 3: colatitude (radians)
    dphi = np.radians(270/(phinum - 1 - 2))
    phi = np.radians(-135) + dphi*np.arange(-1, phinum - 1)
    dcolat = np.radians(90/(colatnum - 1 - 2))
    colat = np.radians(45) + dcolat*np.arange(-1, colatnum - 1)

    # Axis 2: radial distance
    if gridmod == 2:
        r = rcit
        rnum = nr
    else:
        r = np.linspace(rmin, rmax, rnum)

    print('\n Min/Max coordinates in drexm_input.dat for the Eulerian and Lagrangian grids:')
    print(' nx1 = %4d; x1min = %12.5e°; x1max = %12.5e°, dx1 = %12.5e°'
          % (phinum, np.degrees(phi[0]), np.degrees(phi[-1]), np.degrees(dphi)))
    print(' nx2 = %4d; x2min = %12.5em; x2max = %12.5em, dx2 = %12.5em - %12.5em'
          % (rnum, r[0], r[-1], np.diff(r).min(), np.diff(r).max()))
    print(' nx3 = %4d; x3min = %12.5e°; x3max = %12.5e°, dx3 = %12.5e°\n'
          % (colatnum, np.degrees(colat[0]), np.degrees(colat[-1]), np.degrees(dcolat)))

    # Check longitude grid
    if np.abs(np.cos(phi)).min() < 1e-10:
        raise SystemExit('ERROR: cos(phi) is too small. This means that phi is 90° or 270°, causing\n'
                         'problems for conversion of velocities from Yin to Yang grids.\n'
                         'Change phinum and colatnum to even numbers!')

    nodenum = phinum*rnum*colatnum
    colnum = phinum*colatnum

# Layer to be plotted
iplot = np.abs(r - (earth_radius - depthplot*1e3)).argmin()

# C) Read CITCOMs output checkpoint files #####################################

for f in range(fstart, fend + 1, fstep):

    # CITCOMs file, and time in seconds
    fid = h5py.File(path + 'GDA.%05d.h5' % f, 'r')
    time = float(np.ravel(fid.attrs['time'])[0])*t_conversion

    # Output file
    fout = h5py.File('vtp%05d.h5' % f, 'w')

    if gridmod == 1:
        createfields(fout, nodenumA*ncaps, nr*nlon)
        layer = {q: np.zeros((ncaps, ncolat, nlon)) for q in names}
    else:
        # D-REX_M input arrays: sum of the weighted values and of the weights
        # (Yin and Yang columns, radial nodes)
        F = {q: np.zeros((2*colnum, rnum)) for q in names}
        wt = np.zeros((2*colnum, rnum))

    for cap in range(ncaps):

        tic = clock.time()
        # Read the fields of the cap, converted in SI units
        x = coord[cap]
        FA = readcap(fid, x, cap, PrPREM)

        if gridmod == 1:

            # C1) Save the fields on the original grid
            for q in names:
                fout['Nodes/' + q][cap*nodenumA:(cap + 1)*nodenumA] = FA[q].ravel().astype('f4')
                layer[q][cap] = FA[q][:, iplot].reshape(ncolat, nlon)
            print(' Ended cap %d, time %.1f s' % (cap + 1, clock.time() - tic), flush=True)
            continue

        # C2) Interpolate your grid to Yin-Yang grid
        if gridmod == 3:

            # Linear interpolation of each column on the regular radial axis
            rq = np.clip(r, rcit[0], rcit[-1])
            i2 = np.clip(np.searchsorted(rcit, rq, side='right') - 1, 0, nr - 2)
            d2 = (rq - rcit[i2])/(rcit[i2 + 1] - rcit[i2])
            for q in names:
                FA[q] = FA[q][:, i2]*(1 - d2) + FA[q][:, i2 + 1]*d2

        # Nodes with T <= 0 are not used
        good = FA['Tk'] > 0
        if not good.all():
            print(' External nodes (T <= 0): %d' % (~good).sum())

        # Keep longitude in the -pi < lon < pi range
        colatA = x[:, :, 0, 0].astype(float).ravel()
        phiA = x[:, :, 0, 1].astype(float).ravel()
        phiA = np.where(phiA > np.pi, phiA - 2*np.pi, phiA)

        # Each CITCOMs column gives its values to the 4 columns of the Yin-Yang cell
        # around it, with the weights of the bilinear interpolation. The sum is then
        # divided by the sum of the weights (normalization). No interpolation along
        # the radius: the radial nodes are the same
        for yy in range(2):

            # Coord. of the columns in the YIN and YANG grids
            pp, cc = (phiA, colatA) if yy == 0 else yin2yang(phiA, colatA)
            m = np.nonzero((pp >= phi[0]) & (pp <= phi[-1]) & (cc >= colat[0]) & (cc <= colat[-1]))[0]
            pp, cc = pp[m], cc[m]

            # Cell (i1,i3) that contains the column, and position in the cell (0-1)
            i1 = np.clip(np.floor((pp - phi[0])/dphi).astype(int), 0, phinum - 2)
            i3 = np.clip(np.floor((cc - colat[0])/dcolat).astype(int), 0, colatnum - 2)
            d1 = (pp - phi[i1])/dphi
            d3 = (cc - colat[i3])/dcolat

            # Weights of the columns for the 4 nodes of their cell. W = sparse matrix:
            # W @ values of the CITCOMs columns = sums at the Yin-Yang columns
            i4 = colnum*yy + i1 + i3*phinum
            row = np.concatenate([i4, i4 + 1, i4 + phinum, i4 + phinum + 1])
            w = np.concatenate([(1 - d1)*(1 - d3), d1*(1 - d3), (1 - d1)*d3, d1*d3])
            W = coo_matrix((w, (row, np.tile(m, 4))), shape=(2*colnum, len(phiA))).tocsr()

            wt += W @ good.astype(float)
            for q in names:
                F[q] += W @ np.where(good, FA[q], 0)

        print(' Ended cap %d, time %.1f s' % (cap + 1, clock.time() - tic), flush=True)

    fid.close()

    if gridmod == 1:

        # D1) Plot spherical surface of the original grid
        plotlayer(loncap, colatcap, r[iplot], layer, 'vtp%05d.png' % f)

        # E1) Save original grid
        fout['Grid/dims'] = np.array([nr, nlon, ncolat, ncaps], float)
        fout['Grid/R'] = r
        fout['Grid/lon'] = loncap.ravel()
        fout['Grid/colat'] = colatcap.ravel()

    else:

        # Normalization: divide by the sum of the weights. Arrays (Yin and Yang, colat, lon, radial nodes)
        shape = (2, colatnum, phinum, rnum)
        wt = wt.reshape(shape)
        for q in names:
            F[q] = F[q].reshape(shape)/np.where(wt != 0, wt, 1)

        # Fill empty nodes with the mean of the nodes around them (they are present
        # when the Yin-Yang grid is finer than the CITCOMs grid)
        empty = np.argwhere(wt.transpose(0, 2, 3, 1) == 0)  # yy, i1, i2, i3
        if len(empty):
            print(' Empty nodes: %d' % len(empty))
        for yy, i1, i2, i3 in empty:
            # s = 3 x 3 x 3 nodes with the empty node (= 0) at the center
            s = (yy, slice(max(i3 - 1, 0), i3 + 2), slice(max(i1 - 1, 0), i1 + 2), slice(max(i2 - 1, 0), i2 + 2))
            for q in names:
                F[q][yy, i3, i1, i2] = F[q][s].sum()/(F[q][s].size - 1)

        # Boundary nodes: they receive values only from the cells on their inner side. The
        # values are then interpolated from the other grid, where these nodes are inside
        i3, i1 = np.meshgrid(np.arange(colatnum), np.arange(phinum), indexing='ij')
        b = (i1 == 0) | (i1 == phinum - 1) | (i3 == 0) | (i3 == colatnum - 1)
        i1, i3 = i1[b], i3[b]
        pp, cc = yin2yang(phi[i1], colat[i3])
        j1 = np.floor((pp - phi[0])/dphi).astype(int)
        j3 = np.floor((cc - colat[0])/dcolat).astype(int)
        d1 = ((pp - phi[j1])/dphi)[:, None]
        d3 = ((cc - colat[j3])/dcolat)[:, None]
        for q in names:
            for yy in range(2):
                G = F[q][1 - yy]
                F[q][yy][i3, i1] = (G[j3, j1]*(1 - d1)*(1 - d3) + G[j3, j1 + 1]*d1*(1 - d3)
                                    + G[j3 + 1, j1]*(1 - d1)*d3 + G[j3 + 1, j1 + 1]*d1*d3)

        # D2) Plot spherical surface to check interpolation
        c, p = np.meshgrid(colat, phi, indexing='ij')
        p2, c2 = yin2yang(p, c)
        plotlayer(np.stack([p, p2]), np.stack([c, c2]), r[iplot],
                  {q: F[q][..., iplot] for q in names}, 'vtp%05d.png' % f)

        # E2) Save the Yin-Yang grid and the fields (radial nodes vary fastest, then lon and colat)
        fout['Grid/X1'] = phi
        fout['Grid/X2'] = r
        fout['Grid/X3'] = colat
        createfields(fout, nodenum*2, phinum*rnum)
        for q in names:
            fout['Nodes/' + q][:] = F[q].ravel().astype('f4')

    # Save time constraints
    fout.attrs['Time'] = np.array([dt, time])
    fout.close()
    print('\n Saved vtp%05d.h5 and its map vtp%05d.png' % (f, f))
