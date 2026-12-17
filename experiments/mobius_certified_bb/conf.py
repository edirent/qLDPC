from math import comb, log10
def miss_log10(n,f,w,T,p=2):
    # P(Hypergeom(n, f, w) <= p) = prob. one LB iteration finds a given weight-w vector
    P=sum(comb(f,i)*comb(n-f,w-i) for i in range(0,p+1))/comb(n,w)
    if P<=0: return 0.0
    import math
    return T*math.log10(1-P) if P<1 else -999
def certificate(n,k,d_ub,T):
    f=(n+k)//2   # free columns = n - rank(H_X), rank(H_X)=(n-k)/2
    return {w: round(miss_log10(n,f,w,T),1) for w in range(max(2,d_ub-4),d_ub)}
if __name__=="__main__":
    for (n,k,d,T) in [(144,12,12,20000),(288,12,18,20000),(254,14,16,20000),(180,8,16,20000)]:
        print(f"[[{n},{k},{d}]] T={T}: log10 P(miss a weight-w logical) ->",certificate(n,k,d,T))
