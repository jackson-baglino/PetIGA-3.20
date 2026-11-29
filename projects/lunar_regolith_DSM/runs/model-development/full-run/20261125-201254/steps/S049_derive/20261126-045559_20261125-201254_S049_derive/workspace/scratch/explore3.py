import numpy as np, time

def field(m, ell, r):
    N1, N2 = m.shape
    mh = np.fft.fft2(m)
    mh_f = np.tile(mh, (r, r))
    kx1 = 2*np.pi*np.fft.fftfreq(N1*r, d=1.0/r); ky1 = 2*np.pi*np.fft.fftfreq(N2*r, d=1.0/r)
    kx, ky = np.meshgrid(kx1, ky1, indexing='ij')
    sinc = lambda z: np.sinc(z/np.pi)
    B = (sinc(kx/2)*sinc(ky/2))**3
    psih = mh_f*B*r*r/(1 + ell**2*(kx**2+ky**2))
    psi = np.real(np.fft.ifft2(psih))
    gx = np.real(np.fft.ifft2(1j*kx*psih)); gy = np.real(np.fft.ifft2(1j*ky*psih))
    return psi, gx, gy

def step_tilt(ell, Nx=256, Ny=128, r=4):
    j0 = Ny//4
    i = np.arange(Nx)[:, None]; j = np.arange(Ny)[None, :]
    step = (i < Nx//2).astype(int)
    m = ((j >= j0 + step) & (j < j0 + Ny//2)).astype(float)
    psi, gx, gy = field(m, ell, r)
    # lower wall crossing in each fine column
    tilts = []
    for a in range(Nx*r):
        col = psi[a, :(j0+Ny//4)*r]
        idx = np.where((col[:-1] < 0.5) & (col[1:] >= 0.5))[0]
        b = idx[0]; t = (0.5-col[b])/(col[b+1]-col[b])
        g1 = gx[a, b]*(1-t)+gx[a, b+1]*t; g2 = gy[a, b]*(1-t)+gy[a, b+1]*t
        tilts.append(np.arctan2(g1, g2))
    return np.max(np.abs(tilts))

def aa_tilt(p, q, ell, N=240, r=4, sub=8):
    # area-fraction mask of stripes with slope p/q, cell [i-1/2,i+1/2]x[j-1/2,j+1/2]
    off = (np.arange(sub)+0.5)/sub - 0.5
    i, j = np.meshgrid(np.arange(N), np.arange(N), indexing='ij')
    m = np.zeros((N, N))
    M = N
    for a in off:
        for b in off:
            u = q*(j+b) - p*(i+a)
            m += ((u % M) < M/2)
    m /= sub*sub
    psi, gx, gy = field(m, ell, r)
    nx, ny = -p/np.hypot(p, q), q/np.hypot(p, q)
    errs = []
    for a in range(N*r):
        x = a/r; y0 = p*x/q
        jj = np.arange(int(np.floor((y0-6)*r)), int(np.ceil((y0+6)*r)))
        col = psi[a, jj % (N*r)]
        idx = np.where((col[:-1] < 0.5) & (col[1:] >= 0.5))[0]
        b = idx[np.argmin(np.abs(jj[idx]/r - y0))]
        t = (0.5-col[b])/(col[b+1]-col[b])
        jb, jb1 = jj[b] % (N*r), jj[b+1] % (N*r)
        g1 = gx[a, jb]*(1-t)+gx[a, jb1]*t; g2 = gy[a, jb]*(1-t)+gy[a, jb1]*t
        errs.append(np.arctan2(g1*ny-g2*nx, g1*nx+g2*ny))
    return np.max(np.abs(errs))

t0 = time.time()
ells = [0.7129, 1, 2, 3, 4, 6, 8, 12]
st = [step_tilt(e) for e in ells]
for e, v in zip(ells, st):
    print(f"step ell/h={e}: tilt {np.degrees(v):.2f} deg ; (h/pi ell)(ln(ell/h)+c) c={v*np.pi*e - np.log(e):.3f}")
x = np.log(np.array(ells[2:])); y = np.log(np.array(st[2:]))
b, a = np.polyfit(x, y, 1)
print('power fit ell>=2: tilt =', np.exp(a), '* (h/ell)^', -b)
print('time', time.time()-t0)
for p, q in [(1, 12), (1, 6), (1, 4), (1, 2), (1, 1)]:
    print('aa', p, q, np.degrees(aa_tilt(p, q, 0.7129)))
print('time', time.time()-t0)
