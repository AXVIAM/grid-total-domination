from mpmath import mp, mpf, sqrt, acos, cos, pi, nstr
mp.dps=30
vals = {
 8: mpf('1.915316463241082638744'),
10: mpf('1.915316592588829680652'),
12: mpf('1.915316676040735108667'),
14: mpf('1.915316674259748987229'),
16: mpf('1.915316674111542725621'),
18: mpf('1.915316674118285684785'),
20: mpf('1.915316674118533200335'),
22: mpf('1.915316674118510943507'),
24: mpf('1.915316674118510708994'),
26: mpf('1.915316674118510774914'),
}
def fitwin(ms):
    v=[vals[m] for m in ms]
    d=[v[i+1]-v[i] for i in range(4)]
    A=[[d[1],d[0]],[d[2],d[1]]]; B=[d[2],d[3]]
    det=A[0][0]*A[1][1]-A[0][1]*A[1][0]
    a=(B[0]*A[1][1]-B[1]*A[0][1])/det
    b=(A[0][0]*B[1]-A[1][0]*B[0])/det
    lam=(v[2]-a*v[1]-b*v[0])/(1-a-b)
    rho=(-b)**mpf('0.25')
    c2w=a/(2*rho**2)
    w=acos(c2w)/2
    period=2*pi/w
    return a,b,lam,rho,period
lams=[]
for ms in ([14,16,18,20,22],[16,18,20,22,24],[18,20,22,24,26]):
    a,b,lam,rho,per = fitwin(ms)
    lams.append(lam)
    print(f"window {ms[0]}-{ms[-1]}: lambda={nstr(lam,22)} rho={nstr(rho,4)} period={nstr(per,4)}")
print("max window disagreement:", nstr(max(lams)-min(lams),3), " (paper: 4e-17 across windows, 3e-18 for the two largest; our inputs carry ~1e-18 error)")
a,b,lam,rho,per=fitwin([18,20,22,24,26])
r={m:vals[m]-lam for m in vals}
# backcast: r_m=(r_{m+4}-a*r_{m+2})/b
pred16=(r[24]-a*r[22])/b
pred14=(r[22]-a*r[20])/b
print("backcast r16: pred",nstr(pred16,6)," actual",nstr(r[16],6)," relerr",nstr(abs(pred16/r[16]-1),3))
print("backcast r14: pred",nstr(pred14,6)," actual",nstr(r[14],6)," relerr",nstr(abs(pred14/r[14]-1),3))
print("model limit vs paper's 1.915316674118510774:", nstr(lam,22))
print("\nresiduals & signs vs model limit:")
for m in sorted(vals): print(m, nstr(vals[m]-lam,4))
