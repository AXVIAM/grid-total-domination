// Independent verification engine for the covering problem of the paper.
// Broken-profile DP, flavors: 0=fix strip, 1=free strip, 2=cylinder (m even).
// Modes: count (exact mod M + double with base-2 exponent), eigen (long double power iteration).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

typedef uint64_t u64;
typedef uint32_t u32;

static int m, nn, flavor, phase;
static u64 MOD;

// hash table slots
#ifdef EIG
typedef struct { u64 key; u64 rem; double d; long double ld; u32 epoch; } Slot;
#else
typedef struct { u64 key; u64 rem; double d; u32 epoch; } Slot;
#endif
#ifdef EIG
#define LDV(sl) ((sl)->ld)
#define SETLD(sl,v) ((sl)->ld=(v))
#define ADDLD(sl,v) ((sl)->ld+=(v))
#else
#define LDV(sl) (0.0L)
#define SETLD(sl,v) ((void)0)
#define ADDLD(sl,v) ((void)0)
#endif

typedef struct { Slot *s; u64 mask; u32 epoch; u64 count; } Table;

static inline u64 hashk(u64 k){ k*=0x9E3779B97F4A7C15ULL; k^=k>>29; k*=0xBF58476D1CE4E5B9ULL; k^=k>>32; return k; }

static void tinit(Table*t,u64 nslots){ // nslots power of 2
    t->s = malloc(nslots*sizeof(Slot));
    if(!t->s){fprintf(stderr,"alloc fail\n");exit(1);}
    memset(t->s,0,nslots*sizeof(Slot)); // epoch 0
    t->mask=nslots-1; t->epoch=1; t->count=0;
}
static inline void tclear(Table*t){ t->epoch++; t->count=0; }
static inline void tadd(Table*t,u64 key,u64 rem,double dv,long double lv){
    u64 i=hashk(key)&t->mask;
    for(;;){
        Slot*sl=&t->s[i];
        if(sl->epoch!=t->epoch){ sl->epoch=t->epoch; sl->key=key; sl->rem=rem; sl->d=dv; SETLD(sl,lv); t->count++; return; }
        if(sl->key==key){ sl->rem+= rem; if(sl->rem>=MOD) sl->rem-=MOD; sl->d+=dv; ADDLD(sl,lv); return; }
        i=(i+1)&t->mask;
    }
}

// process one cell (r,t) from table A to table B
static void cell(Table*A,Table*B,int r,int t){
    int chooser = ((r+t)%2==phase);
    int wrapA = 0, wrapB = 0; // cylinder: case A ((0,t) chooser), case B ((0,t) coveree)
    if(flavor==2){ if((0+t)%2==phase) wrapA=1; else wrapB=1; }
    u64 sparebit = 1ULL<<m; // spare for case A
    tclear(B);
    u64 nsl=A->mask+1;
    for(u64 i=0;i<nsl;i++){
        Slot*sl=&A->s[i];
        if(sl->epoch!=A->epoch) continue;
        u64 st=sl->key;
        if(chooser){
            int pend = (st>>r)&1;   // pending of (r,t-1), coveree
            // s=0 allowed only if !pend
            if(!pend){
                u64 ns = st & ~(1ULL<<r); // bit r = 0 (not selected)
                if(wrapA && r==0) ns &= ~sparebit;
                tadd(B,ns,sl->rem,sl->d,LDV(sl));
            }
            { // s=1
                u64 ns = st | (1ULL<<r);
                if(r>=1) ns &= ~(1ULL<<(r-1));       // cover coveree above
                if(wrapA && r==0) ns |= sparebit;     // remember selection of (0,t)
                if(wrapB && r==m-1) ns &= ~1ULL;      // wrap-cover coveree (0,t)
                tadd(B,ns,sl->rem,sl->d,LDV(sl));
            }
        } else {
            int w = (st>>r)&1;  // selection of (r,t-1), chooser
            int covered = w;
            if(r>=1) covered |= (st>>(r-1))&1;
            if(wrapA && r==m-1) covered |= (st&sparebit)?1:0;
            int pending = !covered;
            if(flavor==1 && (r==0||r==m-1)) pending=0;
            u64 ns = st;
            if(pending) ns |= (1ULL<<r); else ns &= ~(1ULL<<r);
            if(wrapA && r==m-1) ns &= ~sparebit; // spare consumed at end of column
            tadd(B,ns,sl->rem,sl->d,LDV(sl));
        }
    }
}

static int exp2acc = 0;
static void maybe_rescale(Table*T){
    // keep doubles in range; also rescale long doubles in eigen mode separately
    double mx=0;
    u64 nsl=T->mask+1;
    for(u64 i=0;i<nsl;i++) if(T->s[i].epoch==T->epoch && T->s[i].d>mx) mx=T->s[i].d;
    if(mx>1e260){
        for(u64 i=0;i<nsl;i++) if(T->s[i].epoch==T->epoch) T->s[i].d*=0x1p-512;
        exp2acc+=512;
    }
}

int main(int argc,char**argv){
    // usage: engine mode m n flavor phase [mod] [logslots]
    // mode: c=count e=eigen
    if(argc<6){fprintf(stderr,"usage\n");return 1;}
    char mode=argv[1][0];
    m=atoi(argv[2]); nn=atoi(argv[3]); flavor=atoi(argv[4]); phase=atoi(argv[5]);
    MOD = argc>6? strtoull(argv[6],0,10) : 100000000ULL;
    int logslots = argc>7? atoi(argv[7]) : 22;
    u64 nslots=1ULL<<logslots;
    Table A,B; tinit(&A,nslots); tinit(&B,nslots);
    tclear(&A); tadd(&A,0,1%MOD,1.0,1.0L);
    if(mode=='c'){
        u64 peak=0;
        for(int t=0;t<nn;t++){
            for(int r=0;r<m;r++){
                cell(&A,&B,r,t);
                Table tmp=A;A=B;B=tmp;
                if(A.count>peak)peak=A.count;
                if((double)A.count > 0.65*(double)(A.mask+1)){fprintf(stderr,"table too full: %llu\n",(unsigned long long)A.count);return 2;}
            }
            maybe_rescale(&A);
        }
        // accept: coveree rows of column nn-1 pending bits zero
        u64 pendmask=0;
        for(int r=0;r<m;r++) if(((r+nn-1)%2)!=phase) pendmask|=1ULL<<r;
        u64 rem=0; double dsum=0; u64 bstates=0;
        u64 nsl=A.mask+1;
        for(u64 i=0;i<nsl;i++){
            Slot*sl=&A.s[i];
            if(sl->epoch!=A.epoch)continue;
            bstates++;
            if(sl->key&pendmask)continue;
            rem=(rem+sl->rem)%MOD; dsum+=sl->d;
        }
        double l10 = log10(dsum)+exp2acc*log10(2.0);
        printf("COUNT m=%d n=%d flavor=%d phase=%d mod=%llu rem=%llu log10=%.10f boundary_states=%llu peak=%llu\n",
            m,nn,flavor,phase,(unsigned long long)MOD,(unsigned long long)rem,l10,
            (unsigned long long)bstates,(unsigned long long)peak);
    } else {
#ifdef EIG
        // eigen: warm up 16 columns from t=0, then composed (2-col) ratio iteration
        int t=0;
        for(;t<16;t++) for(int r=0;r<m;r++){ cell(&A,&B,r,t); Table tmp=A;A=B;B=tmp; }
        // normalize ld
        // iterate
        u64 nsl=A.mask+1;
        u64 *keys=0; long double *old=0; u64 nk=0;
        long double lo=0,hi=0;
        int it;
        for(it=0;it<4000;it++){
            // save current
            nk=A.count;
            keys=realloc(keys,nk*sizeof(u64)); old=realloc(old,nk*sizeof(long double));
            u64 j=0; long double mx=0;
            for(u64 i=0;i<nsl;i++) if(A.s[i].epoch==A.epoch){ keys[j]=A.s[i].key; old[j]=A.s[i].ld; if(A.s[i].ld>mx)mx=A.s[i].ld; j++; }
            // rescale to max 1
            for(u64 i=0;i<nsl;i++) if(A.s[i].epoch==A.epoch) A.s[i].ld/=mx;
            for(j=0;j<nk;j++) old[j]/=mx;
            // two columns
            for(int q=0;q<2;q++){ for(int r=0;r<m;r++){ cell(&A,&B,r,t); Table tmp=A;A=B;B=tmp; } t++; }
            if(A.count!=nk && it>4){ fprintf(stderr,"state count changed %llu -> %llu\n",(unsigned long long)nk,(unsigned long long)A.count); }
            // ratios
            lo=1e30L; hi=0;
            for(u64 i=0;i<nsl;i++) if(A.s[i].epoch==A.epoch){
                // find old value: linear search impossible; use hash of saved? build small map: since keys sorted? do lookup via table B? simplest: store old vals in a temp hash table
            }
            // (ratio computed below with temp table)
            // build temp map
            static Table Tmp; static int tmpinit=0;
            if(!tmpinit){ tinit(&Tmp,nslots); tmpinit=1; }
            tclear(&Tmp);
            for(j=0;j<nk;j++) tadd(&Tmp,keys[j],0,0,old[j]);
            lo=1e30L; hi=0;
            for(u64 i=0;i<nsl;i++) if(A.s[i].epoch==A.epoch){
                u64 key=A.s[i].key;
                u64 h=hashk(key)&Tmp.mask;
                long double ov=-1;
                for(;;){ Slot*sl=&Tmp.s[h]; if(sl->epoch!=Tmp.epoch){break;} if(sl->key==key){ov=sl->ld;break;} h=(h+1)&Tmp.mask; }
                if(ov<=0){ continue; } // newly appeared state (shouldn't after warmup)
                long double rat=A.s[i].ld/ov;
                if(rat<lo)lo=rat;
                if(rat>hi)hi=rat;
            }
            if(it>10 && (hi-lo)/hi < 1e-18L) { it++; break; }
        }
        long double lam_lo=powl(lo,1.0L/m), lam_hi=powl(hi,1.0L/m);
        printf("EIGEN m=%d flavor=%d phase=%d iters=%d states=%llu Lambda in [%.21Le, %.21Le] relw=%.2Le lambda in [%.21Lf, %.21Lf]\n",
            m,flavor,phase,it,(unsigned long long)A.count,lo,hi,(hi-lo)/hi,lam_lo,lam_hi);
#endif
    }
    return 0;
}
