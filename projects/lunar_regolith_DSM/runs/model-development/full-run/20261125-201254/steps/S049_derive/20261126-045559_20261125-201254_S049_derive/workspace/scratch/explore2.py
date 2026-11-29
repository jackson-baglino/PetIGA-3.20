import numpy as np, time
from math import gcd

def tilt_error(p, q, ell, N=512, r=4, window=0.0):
    """0/1 nodal mask of stripes with wall slope p/q on an N x N periodic node grid (h=1),
    quadratic B-spline field with nodal values as coefficients, screened Poisson with length ell,
    returns max |angle(grad psi) - true normal| on the psi=1/2 contour of one wall (radians)."""
    i, j = np.meshgrid(np.arange(N), np.arange(N), indexing='ij')  # i -> x, j -> y
    u = q*j - p*i
    M = N
    m = ((u % M) < M//2).astype(float)  # pore where 1
    mh = np.fft.fft2(m)
    Nf = N*r
    mh_f = np.tile(mh, (r, r))  # periodic spectrum replicas of the impulse train
    k = 2*np.pi*np.fft.fftfreq(Nf, d=1.0/r)  # physical wavenumber (h=1)
    kx, ky = np.meshgrid(k, k, indexing='ij')
    sinc = lambda z: np.sinc(z/np.pi)
    B = (sinc(kx/2)*sinc(ky/2))**3
    Ph = mh_f*B*r*r  # field on fine grid: sum m_A N(x - x_A)
    psih = Ph/(1 + ell**2*(kx**2 + ky**2))
    psi = np.real(np.fft.ifft2(psih))
    gx = np.real(np.fft.ifft2(1j*kx*psih)); gy = np.real(np.fft.ifft2(1j*ky*psih))
    # wall: u = 0 boundary where m jumps 0 -> 1 going up in y: pore for 0 <= u < M/2, i.e. y >= p x / q
    xs = np.arange(Nf)/r
    errs = []; ys = []
    nx, ny = -p/np.hypot(p, q), q/np.hypot(p, q)  # normal into pore
    for a in range(Nf):
        x = xs[a]
        y0 = p*x/q  # nominal wall (contour of u=0 shifted by half node? use crossing search)
        jj = np.arange(int(np.floor((y0-6)*r)), int(np.ceil((y0+6)*r)))
        col = psi[a, jj % Nf]
        idx = np.where((col[:-1] < 0.5) & (col[1:] >= 0.5))[0]
        if len(idx) == 0:
            continue
        b = idx[np.argmin(np.abs(jj[idx]/r - y0))]
        t = (0.5 - col[b])/(col[b+1]-col[b])
        jb = jj[b] % Nf; jb1 = jj[b+1] % Nf
        gxx = gx[a, jb]*(1-t) + gx[a, jb1]*t
        gyy = gy[a, jb]*(1-t) + gy[a, jb1]*t
        ang = np.arctan2(gxx*ny - gyy*nx, gxx*nx + gyy*ny)
        errs.append(ang); ys.append((jj[b]+t)/r - y0)
    errs = np.array(errs)
    out = np.max(np.abs(errs))
    if window > 0:
        w = max(1, int(round(window*r)))
        ker = np.ones(w)/w
        ew = np.convolve(np.concatenate([errs, errs[:w]]), ker, mode='valid')[:len(errs)]
        return out, np.max(np.abs(ew)), np.ptp(ys)
    return out, None, np.ptp(ys)

t0 = time.time()
slopes = [(1, 12), (1, 8), (1, 6), (1, 4), (1, 3), (2, 5), (1, 2), (2, 3), (1, 1)]
for ell in [0.7129, 1.0, 2.0, 3.0, 4.0, 6.0]:
    res = [tilt_error(p, q, ell, N=240*1, r=4, window=1.0) for p, q in slopes]
    mx = max(r_[0] for r_ in res); mw = max(r_[1] for r_ in res)
    print(f"ell/h={ell}: max local tilt {np.degrees(mx):.2f} deg, window-h avg {np.degrees(mw):.2f} deg, h/(pi ell)={np.degrees(1/(np.pi*ell)):.2f} deg;",
          ' '.join(f"{p}/{q}:{np.degrees(r_[0]):.1f}" for (p, q), r_ in zip(slopes, res)))
print('time', time.time()-t0)
