import numpy as np
l,m=12,6
def S(n):return np.roll(np.eye(n,dtype=int),1,axis=1)
x=np.kron(S(l),np.eye(m,dtype=int)); y=np.kron(np.eye(l,dtype=int),S(m))
mp=lambda M,k:np.linalg.matrix_power(M,k)%2
A=(mp(x,3)+mp(y,1)+mp(y,2))%2; B=(mp(y,3)+mp(x,1)+mp(x,2))%2
HX=np.hstack([A,B]); HZ=np.hstack([B.T,A.T])
print("HX HZ^T =0:",not ((HX@HZ.T)%2).any())
w=np.random.randint(0,2,l*m)
corr=np.concatenate([B@w,A@w])%2          # (Bw, Aw) = HZ^T w
star=np.concatenate([B.T@w,A.T@w])%2      # (B* w, A* w) as in eq.(5)
print("(Bw,Aw) in ker HX:",not ((HX@corr)%2).any(), " equals HZ^T w:", (corr==(HZ.T@w)%2).all())
print("(B*w,A*w) in ker HX:",not ((HX@star)%2).any())
def rk(M):
    M=M.copy()%2;r=0
    for c in range(M.shape[1]):
        p=[i for i in range(r,M.shape[0]) if M[i,c]]
        if not p:continue
        M[[r,p[0]]]=M[[p[0],r]]
        for i in range(M.shape[0]):
            if i!=r and M[i,c]:M[i]^=M[r]
        r+=1
    return r
print("k =",2*l*m-rk(HX)-rk(HZ))
