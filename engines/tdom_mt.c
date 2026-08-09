// Total dominating sets of the n x n grid (A133793) via Howroyd's two-coverings
// decomposition. cover(n,parity) counts subsets of one color that cover the
// other color, by a row-by-row transfer DP. a(n) = cover(n,0)*cover(n,1);
// even n -> cover(n,0)==cover(n,1) (perfect square, a built-in checksum).
// State key = Wrow (n bits) | Prow (n bits): chosen-chooser pattern + pending
// coveree pattern of the current row.  Multithreaded, sharded-map merge.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <pthread.h>
typedef unsigned __int128 u128;
static int n, parity;
static uint64_t FULL;

static inline int chooser(int r,int c){ return ((r+c)&1)==parity; }

typedef struct { uint64_t *keys; u128 *vals; uint64_t mask, used; } HMap;
static uint64_t EMPTY=~0ULL;
static void hm_init(HMap*h,uint64_t cap){ h->mask=cap-1; h->used=0;
    h->keys=malloc(cap*8); h->vals=malloc(cap*16);
    for(uint64_t i=0;i<cap;i++) h->keys[i]=EMPTY; }
static void hm_clear(HMap*h){ for(uint64_t i=0;i<=h->mask;i++) h->keys[i]=EMPTY; h->used=0; }
static inline void hm_add(HMap*h,uint64_t k,u128 v){
    uint64_t x=k*0x9E3779B97F4A7C15ULL, i=(x^(x>>29))&h->mask;
    while(h->keys[i]!=EMPTY){ if(h->keys[i]==k){h->vals[i]+=v;return;} i=(i+1)&h->mask; }
    h->keys[i]=k; h->vals[i]=v; h->used++;
    if(h->used > h->mask-(h->mask>>3)){ fprintf(stderr,"FATAL overflow used=%llu cap=%llu\n",
        (unsigned long long)h->used,(unsigned long long)(h->mask+1)); exit(3);} }

// row r: chooser columns bitmask, coveree columns bitmask
static uint64_t CH[64], CV[64];

typedef struct { HMap*cur,*out; uint64_t s0,s1; int r; } Task;
static void* worker(void*arg){
    Task*T=arg; HMap*cur=T->cur,*out=T->out; int r=T->r;
    uint64_t chmask=CH[r], cvmask=CV[r];
    // enumerate chooser subsets of this row = submasks of chmask
    for(uint64_t idx=T->s0; idx<T->s1; idx++){
        if(cur->keys[idx]==EMPTY) continue;
        uint64_t key=cur->keys[idx]; u128 cnt=cur->vals[idx];
        uint64_t Wprev=key&FULL, Pprev=(key>>n)&FULL;
        // iterate all submasks W of chmask
        uint64_t W=chmask;
        while(1){
            // pending coveree from row r-1 must be covered by their down-neighbor now:
            // a pending column c (in Pprev) needs chooser (r,c) chosen -> bit c of W.
            if(!(Pprev & ~W)){
                // compute pending coveree of row r
                uint64_t P=0, cv=cvmask;
                while(cv){
                    int c=__builtin_ctzll(cv); cv&=cv-1;
                    int up=(Wprev>>c)&1;
                    int lf=(c-1>=0)?((W>>(c-1))&1):0;
                    int rt=(c+1<n)?((W>>(c+1))&1):0;
                    if(!(up||lf||rt)) P|=1ULL<<c;
                }
                uint64_t nkey=W | (P<<n);
                hm_add(out,nkey,cnt);
            }
            if(W==0) break;
            W=(W-1)&chmask;
        }
    }
    return NULL;
}

static u128 cover(int nn,int par,uint64_t cap,uint64_t tcap,int NT){
    n=nn; parity=par; FULL=(n<64)?((1ULL<<n)-1):~0ULL;
    for(int r=0;r<n;r++){ uint64_t ch=0,cv=0;
        for(int c=0;c<n;c++){ if(chooser(r,c)) ch|=1ULL<<c; else cv|=1ULL<<c; }
        CH[r]=ch; CV[r]=cv; }
    HMap cur; hm_init(&cur,cap);
    HMap*outs=malloc(NT*sizeof(HMap)); hm_init(&outs[0],cap);
    for(int i=1;i<NT;i++) hm_init(&outs[i],tcap);
    hm_add(&cur,0ULL,(u128)1);
    pthread_t th[64]; Task tk[64]; uint64_t peak=1;
    for(int r=0;r<n;r++){
        for(int i=0;i<NT;i++) hm_clear(&outs[i]);
        uint64_t tot=cur.mask+1, chunk=(tot+NT-1)/NT;
        for(int i=0;i<NT;i++){ tk[i].cur=&cur; tk[i].out=&outs[i];
            tk[i].s0=i*chunk; tk[i].s1=(i+1)*chunk; if(tk[i].s1>tot)tk[i].s1=tot; tk[i].r=r;
            pthread_create(&th[i],NULL,worker,&tk[i]); }
        for(int i=0;i<NT;i++) pthread_join(th[i],NULL);
        for(int i=1;i<NT;i++){ HMap*o=&outs[i];
            for(uint64_t s=0;s<=o->mask;s++) if(o->keys[s]!=EMPTY) hm_add(&outs[0],o->keys[s],o->vals[s]); }
        HMap tmp=cur; cur=outs[0]; outs[0]=tmp;
        if(cur.used>peak) peak=cur.used;
    }
    // sum states with no pending coveree (P==0)
    u128 tot=0;
    for(uint64_t i=0;i<=cur.mask;i++) if(cur.keys[i]!=EMPTY && (cur.keys[i]>>n)==0) tot+=cur.vals[i];
    fprintf(stderr,"    cover(par=%d) peak=%llu\n",par,(unsigned long long)peak);
    free(cur.keys); free(cur.vals);
    for(int i=0;i<NT;i++){ free(outs[i].keys); free(outs[i].vals);} free(outs);
    return tot;
}
static void pr(u128 x){ if(x==0){printf("0");return;} char b[48]; int p=48;
    while(x){b[--p]='0'+(int)(x%10);x/=10;} fwrite(b+p,1,48-p,stdout); }

/* OVERFLOW GUARD (comment 2026-08-06; enforced in code 2026-08-08):
   the final product f*g overflows u128 silently for n >= 12 (a(12)
   has 40 digits). This validator is for n <= 11 only; main() refuses
   larger n. */
int main(int argc,char**argv){
    int N=atoi(argv[1]);
    if(N>11){ fprintf(stderr,"n=%d refused: f*g overflows u128 for n>=12\n",N); return 2; }
    uint64_t cap=(argc>2)?(1ULL<<atoi(argv[2])):(1ULL<<20);
    int NT=(argc>3)?atoi(argv[3]):8;
    uint64_t tcap=(argc>4)?(1ULL<<atoi(argv[4])):cap;
    time_t t0=time(NULL);
    u128 f=cover(N,0,cap,tcap,NT);
    u128 g=((N*N)%2==0)? f : cover(N,1,cap,tcap,NT);   // even board: g==f
    printf("f(%d) = ",N); pr(f); printf("\n");
    printf("g(%d) = ",N); pr(g); printf("\n");
    printf("a(%d) = ",N); pr((u128)(f)*(u128)(g)); printf("\n");
    fprintf(stderr,"time=%lds threads=%d%s\n",(long)(time(NULL)-t0),NT,
        ((N*N)%2==0)?"  [even: g set = f]":"");
    return 0;
}
