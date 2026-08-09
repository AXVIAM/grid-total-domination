// Broken-profile covering DP for A133793 two-coverings, MOD p, THREADED.
// Same transition as tdom_bp.c (see that file's header for the frontier
// semantics), with two performance changes needed to reach the high n:
//   1. per-add reduction is a conditional subtract, not a division. All stored
//      values are < PRIME, so vals[i]+v < 2*PRIME < 2^63 and one subtract is
//      exact. (Requires PRIME < 2^62.)
//   2. each cell-step is sharded across NT threads over the used-slot list;
//      threads write private maps, then merge. Serial fallback below a
//      threshold so tiny early/late cells don't pay thread overhead.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
typedef unsigned __int128 u128;
static int n, parity;
static uint64_t PRIME;
static inline int is_chooser(int r,int c){ return ((r+c)&1)==parity; }

typedef struct { u128 *keys; uint64_t *vals; uint64_t *idxs; uint64_t mask, used; } HMap;
static const u128 EMPTY = ~(u128)0;
static void hm_init(HMap*h,uint64_t cap){ h->mask=cap-1; h->used=0;
    h->keys=malloc(cap*sizeof(u128)); h->vals=malloc(cap*sizeof(uint64_t));
    h->idxs=malloc(cap*sizeof(uint64_t));
    if(!h->keys||!h->vals||!h->idxs){ fprintf(stderr,"FATAL malloc cap=%llu\n",(unsigned long long)cap); exit(4);}
    for(uint64_t i=0;i<cap;i++) h->keys[i]=EMPTY; }
static void hm_clear(HMap*h){ for(uint64_t j=0;j<h->used;j++) h->keys[h->idxs[j]]=EMPTY; h->used=0; }
static inline void hm_add(HMap*h,u128 k,uint64_t v){
    uint64_t x=((uint64_t)k ^ (uint64_t)(k>>64))*0x9E3779B97F4A7C15ULL;
    uint64_t i=(x^(x>>29))&h->mask;
    while(h->keys[i]!=EMPTY){
        if(h->keys[i]==k){ uint64_t s=h->vals[i]+v; h->vals[i]=(s>=PRIME)?s-PRIME:s; return; }
        i=(i+1)&h->mask; }
    h->keys[i]=k; h->vals[i]=v; h->idxs[h->used++]=i;
    if(h->used > h->mask-(h->mask>>3)){ fprintf(stderr,"FATAL overflow\n"); exit(3);} }

// apply the transition of cell (r,c) for one source state into map `out`
static inline void step_one(HMap*out,int ch,int c,u128 bitc,u128 bitl,u128 F,uint64_t cnt){
    if(ch){
        int up_uncov=(int)((F>>c)&1);
        if(!up_uncov) hm_add(out, F & ~bitc, cnt);      // not chosen
        { u128 nF=F | bitc; if(c>0) nF &= ~bitl; hm_add(out,nF,cnt); } // chosen
    }else{
        int up_ch=(int)((F>>c)&1);
        int left_ch=(c>0)?(int)((F>>(c-1))&1):0;
        hm_add(out,(up_ch||left_ch)?(F&~bitc):(F|bitc),cnt);
    }
}

typedef struct { HMap*cur,*out; uint64_t j0,j1; int ch,c; u128 bitc,bitl; } Task;
static void* worker(void*arg){
    Task*T=arg; HMap*cur=T->cur,*out=T->out;
    for(uint64_t j=T->j0;j<T->j1;j++){ uint64_t idx=cur->idxs[j];
        step_one(out,T->ch,T->c,T->bitc,T->bitl,cur->keys[idx],cur->vals[idx]); }
    return NULL;
}

#define THREAD_MIN 20000ULL
static uint64_t cover_bpt(int nn,int par,uint64_t capbits,int NT){
    n=nn; parity=par;
    uint64_t cap=1ULL<<capbits;
    HMap cur; hm_init(&cur,cap);
    HMap*outs=malloc(NT*sizeof(HMap));
    for(int i=0;i<NT;i++) hm_init(&outs[i],cap);
    hm_add(&cur,(u128)0,1);
    pthread_t th[64]; Task tk[64];
    for(int r=0;r<n;r++){
        for(int c=0;c<n;c++){
            int ch=is_chooser(r,c);
            u128 bitc=(u128)1<<c, bitl=(c>0)?((u128)1<<(c-1)):0;
            uint64_t used=cur.used;
            if(NT>1 && used>=THREAD_MIN){
                for(int i=0;i<NT;i++) hm_clear(&outs[i]);
                uint64_t chunk=(used+NT-1)/NT;
                for(int i=0;i<NT;i++){ tk[i]=(Task){&cur,&outs[i],i*chunk,(i+1)*chunk>used?used:(i+1)*chunk,ch,c,bitc,bitl};
                    pthread_create(&th[i],NULL,worker,&tk[i]); }
                for(int i=0;i<NT;i++) pthread_join(th[i],NULL);
                for(int i=1;i<NT;i++){ HMap*o=&outs[i];
                    for(uint64_t j=0;j<o->used;j++){ uint64_t s=o->idxs[j]; hm_add(&outs[0],o->keys[s],o->vals[s]); } }
            }else{
                hm_clear(&outs[0]);
                for(uint64_t j=0;j<used;j++){ uint64_t idx=cur.idxs[j];
                    step_one(&outs[0],ch,c,bitc,bitl,cur.keys[idx],cur.vals[idx]); }
            }
            HMap tmp=cur; cur=outs[0]; outs[0]=tmp;
        }
    }
    u128 covmask=0;
    for(int c=0;c<n;c++) if(!is_chooser(n-1,c)) covmask|=(u128)1<<c;
    uint64_t tot=0;
    for(uint64_t j=0;j<cur.used;j++){ uint64_t i=cur.idxs[j];
        if((cur.keys[i]&covmask)==0){ tot+=cur.vals[i]; if(tot>=PRIME) tot-=PRIME; } }
    free(cur.keys); free(cur.vals); free(cur.idxs);
    for(int i=0;i<NT;i++){ free(outs[i].keys); free(outs[i].vals); free(outs[i].idxs); }
    free(outs);
    return tot;
}
int main(int argc,char**argv){
    if(argc<3){ fprintf(stderr,"usage: %s n prime [capbits] [NT]\n",argv[0]); return 1; }
    int N=atoi(argv[1]); PRIME=strtoull(argv[2],0,10);
    uint64_t capbits=(argc>3)?atoi(argv[3]):20;
    int NT=(argc>4)?atoi(argv[4]):8;
    uint64_t f=cover_bpt(N,0,capbits,NT);
    uint64_t g=((N*N)%2==0)? f : cover_bpt(N,1,capbits,NT);
    printf("%llu %llu\n",(unsigned long long)f,(unsigned long long)g);
    return 0;
}
