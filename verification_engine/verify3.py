from verify1 import brute_cover
print("=== count-level inequality checks (exact, small sizes) ===")
ok=True
# stacking: N_fix(m+m',n) >= N_fix(m,n)N_fix(m',n), even m,m',n
for m in (2,4):
    for mp in (2,4):
        for n in (2,4,6):
            L=brute_cover(m+mp,n,'fix'); R=brute_cover(m,n,'fix')*brute_cover(mp,n,'fix')
            if L<R: ok=False; print("stacking FAIL",m,mp,n,L,R)
# restriction: N_free(m+m',n) <= N_free(m,n)N_free(m',n)
for m in (2,4):
    for mp in (2,4):
        for n in (2,4,6):
            L=brute_cover(m+mp,n,'free'); R=brute_cover(m,n,'free')*brute_cover(mp,n,'free')
            if L>R: ok=False; print("restriction FAIL",m,mp,n,L,R)
# collar: N_free(m,n) <= N_fix(m+2,n), even m, even n>=2
for m in (2,4,6):
    for n in (2,4,6):
        L=brute_cover(m,n,'free'); R=brute_cover(m+2,n,'fix')
        if L>R: ok=False; print("collar FAIL",m,n,L,R)
# squeeze: N_fix <= N_per <= N_free, even m>=4, even n
for m in (4,6):
    for n in (2,4,6):
        a=brute_cover(m,n,'fix'); b=brute_cover(m,n,'per'); c=brute_cover(m,n,'free')
        if not(a<=b<=c): ok=False; print("squeeze FAIL",m,n,a,b,c)
print("all inequality checks passed" if ok else "FAILURES above")
