import numpy as np
rho_i=919.; m_w=2.9915e-26; kB=1.380649e-23; gam=0.109
D0=2.178e-5; Tw=273.15; nw=1.81; W=1.5e-7; h=1.5e-7
a_e=0.5539003-np.pi*1e-5/4; dw=1e-6; da=1e-5
kp=[-5865.,22.24,0.01375,-3.403e-5,2.697e-8,0.6918]
def rvs(T):
    P=np.exp(kp[0]/T+kp[1]+kp[2]*T+kp[3]*T**2+kp[4]*T**3+kp[5]*np.log(T))
    return m_w*P/(kB*T)
def tau(T,al):
    b=np.sqrt(2*np.pi*m_w/(kB*T))/al; d0=gam*m_w/(rho_i*kB*T); Dv=D0*(T/Tw)**nw
    return W**2*(rho_i*b+a_e*(rho_i-rvs(T))*W/Dv)/(rvs(T)*d0)
for T in [193.15,233.15,263.15,273.15]:
    for al in [1,1e-3,1e-4]:
        Dv=D0*(T/Tw)**nw
        ta=tau(T,al)
        cphi=np.sqrt(3)/9+0.5*30/16+np.cos(np.radians(20))/(4*np.sqrt(dw))
        elo=1.5*rho_i*dw*cphi*h**2/(0.008*Dv*rvs(T)*ta)
        A=rho_i/rvs(T)
        print(f"T={T} al={al} rvs={rvs(T):.3e} tau={ta:.3e} cphi={cphi:.1f} eps_lo={elo:.3e} rho_i/rvs={A:.2e} amp(phi->1)={rho_i/(rvs(T)*(da/0.75)):.2e}")
print('eps_hi', 0.05*5e-6/9e-5)
