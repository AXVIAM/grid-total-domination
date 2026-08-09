// Covering DP for A133793 two-coverings, computed MODULO a prime p.
// Counts stored as residues mod p (uint64), key widened to 128 bits (n up to 46).
// Outputs f mod p and g mod p; a CRT driver reconstructs the true f, g, a=f*g.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
typedef unsigned __int128 u128;
static int n, parity;
static uint64_t FULL, PRIME;

static inline int chooser(int r,int c){ return ((r+c)&1)==parity; }

typedef struct { u128 *keys; uint64_t *vals; uint64_t mask, used; } HMap;
static const u128 EMPTY = ~(u128)0;
static void hm_init(HMap*h,uint64_t cap){ h->mask=cap-1; h->used=0;
    h->keys=malloc(cap*sizeof(u128)); h->vals=malloc(cap*sizeof(uint64_t));
    for(uint64_t i=0;i<cap;i++) h->keys[i]=EMPTY; }
static void hm_clear(HMap*h){ for(uint64_t i=0;i<=h->mask;i++) h->keys[i]=EMPTY; h->used=0; }
static inline void hm_add(HMap*h,u128 k,uint64_t v){
    uint64_t x=((uint64_t)k ^ (uint64_t)(k>>64))*0x9E3779B97F4A7C15ULL;
    uint64_t i=(x^(x>>29))&h->mask;
    while(h->keys[i]!=EMPTY){ if(h->keys[i]==k){ h->vals[i]=(h->vals[i]+v)%PRIME; return;} i=(i+1)&h->mask; }
    h->keys[i]=k; h->vals[i]=v%PRIME; h->used++;
    if(h->used > h->mask-(h->mask>>3)){ fprintf(stderr,"FATAL overflow\n"); exit(3);} }

static uint64_t CH[64], CV[64];
typedef struct { HMap*cur,*out; uint64_t s0,s1; int r; } Task;
static void* worker(void*arg){
    Task*T=arg; HMap*cur=T->cur,*out=T->out; int r=T->r;
    uint64_t chmask=CH[r], cvmask=CV[r];
    for(uint64_t idx=T->s0; idx<T->s1; idx++){
        if(cur->keys[idx]==EMPTY) continue;
        u128 key=cur->keys[idx]; uint64_t cnt=cur->vals[idx];
        uint64_t Wprev=(uint64_t)(key&FULL), Pprev=(uint64_t)((key>>n)&FULL);
        uint64_t W=chmask;
        while(1){
            if(!(Pprev & ~W)){
                uint64_t P=0, cv=cvmask;
                while(cv){ int c=__builtin_ctzll(cv); cv&=cv-1;
                    int up=(Wprev>>c)&1;
                    int lf=(c-1>=0)?((W>>(c-1))&1):0;
                    int rt=(c+1<n)?((W>>(c+1))&1):0;
                    if(!(up||lf||rt)) P|=1ULL<<c; }
                u128 nkey=(u128)W | ((u128)P<<n);
                hm_add(out,nkey,cnt);
            }
            if(W==0) break; W=(W-1)&chmask;
        }
    }
    return NULL;
}
static uint64_t cover(int nn,int par,uint64_t cap,uint64_t tcap,int NT){
    n=nn; parity=par; FULL=(n<64)?((1ULL<<n)-1):~0ULL;
    for(int r=0;r<n;r++){ uint64_t ch=0,cv=0;
        for(int c=0;c<n;c++){ if(chooser(r,c)) ch|=1ULL<<c; else cv|=1ULL<<c;} CH[r]=ch; CV[r]=cv; }
    HMap cur; hm_init(&cur,cap);
    HMap*outs=malloc(NT*sizeof(HMap)); hm_init(&outs[0],cap);
    for(int i=1;i<NT;i++) hm_init(&outs[i],tcap);
    hm_add(&cur,(u128)0,1);
    pthread_t th[64]; Task tk[64];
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
    }
    uint64_t tot=0;
    for(uint64_t i=0;i<=cur.mask;i++) if(cur.keys[i]!=EMPTY && (cur.keys[i]>>n)==0) tot=(tot+cur.vals[i])%PRIME;
    free(cur.keys); free(cur.vals);
    for(int i=0;i<NT;i++){ free(outs[i].keys); free(outs[i].vals);} free(outs);
    return tot;
}
int main(int argc,char**argv){
    int N=atoi(argv[1]); PRIME=strtoull(argv[2],0,10);
    uint64_t cap=(argc>3)?(1ULL<<atoi(argv[3])):(1ULL<<20);
    int NT=(argc>4)?atoi(argv[4]):8;
    uint64_t tcap=(argc>5)?(1ULL<<atoi(argv[5])):cap;
    uint64_t f=cover(N,0,cap,tcap,NT);
    uint64_t g=((N*N)%2==0)? f : cover(N,1,cap,tcap,NT);
    printf("%llu %llu\n",(unsigned long long)f,(unsigned long long)g);
    return 0;
}
