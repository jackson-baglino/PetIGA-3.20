import sys, time
sys.path.insert(0, 'scratch')
import check
t0 = time.time()
out = open('scratch/sim_out.txt', 'w')
for deg in [20, 45]:
    for Tend in [1500., 4500.]:
        r = check._cap_sim(deg, T_end=Tend)
        s = ('T=%5.0f %3d: theta_fit=%.3f dcos_fit/2=%.2e dcos_id/2=%.2e K/Kfit=%.4f ident=%.2e ytop=%.2f N=%d nst=%d t=%.0fs'
             % (Tend, deg, r['theta_fit'], (r['cos_fit']-r['cos'])/2, (r['cos_id']-r['cos'])/2, r['K']/r['Kfit'],
                r['ident'], r['ytop'], r['N'], r['nst'], time.time()-t0))
        print(s); out.write(s + '\n'); out.flush()
