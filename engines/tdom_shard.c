// Broken-profile covering DP for A133793, MOD p, SHARDED across threads.
// Architecture: the state set is partitioned into NT shards by a hash of the
// key. Each cell-step, thread t streams ALL source shards, computes each output
// key, and writes ONLY the outputs whose shard is t into its own next-shard.
// No locks (each thread owns one output shard) and NO serial merge (each key
// lives in exactly one shard by construction, so counts never need combining
// across shards). Reads are redundant (every thread reads every source) but
// sequential and cheap; the expensive random-access writes are split NT ways.
//
// Frontier semantics identical to tdom_bp.c. Reduction is conditional-subtract
// (all values < PRIME < 2^62). Map cap should be ~4x the per-shard peak state
// count for cache-friendly probing; oversizing wastes cache, undersizing packs.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
typedef unsigned __int128 u128;
static int n, parity, NT, LGNT;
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
static inline uint64_t mix(u128 k){ return ((uint64_t)k ^ (uint64_t)(k>>64))*0x9E3779B97F4A7C15ULL; }
static inline void hm_add_h(HMap*h,u128 k,uint64_t v,uint64_t x){
    uint64_t i=(x^(x>>29))&h->mask;
    while(h->keys[i]!=EMPTY){
        if(h->keys[i]==k){ uint64_t s=h->vals[i]+v; h->vals[i]=(s>=PRIME)?s-PRIME:s; return; }
        i=(i+1)&h->mask; }
    h->keys[i]=k; h->vals[i]=v; h->idxs[h->used++]=i;
    if(h->used > h->mask-(h->mask>>3)){ fprintf(stderr,"FATAL overflow shard\n"); exit(3);} }
// shard index from the high bits of the mixed hash (decorrelated from slot bits)
static inline int shard_of(uint64_t x){ return LGNT ? (int)(x >> (64-LGNT)) : 0; }

static HMap *CUR, *NXT;   // arrays of NT shards
typedef struct { int t, ch, c; u128 bitc, bitl; } Task;
static void* worker(void*arg){
    Task*T=arg; int t=T->t, ch=T->ch, c=T->c; u128 bitc=T->bitc, bitl=T->bitl;
    HMap*out=&NXT[t];
    for(int s=0;s<NT;s++){
        HMap*M=&CUR[s]; uint64_t used=M->used;
        for(uint64_t j=0;j<used;j++){
            uint64_t idx=M->idxs[j]; u128 F=M->keys[idx]; uint64_t cnt=M->vals[idx];
            if(ch){
                int up_uncov=(int)((F>>c)&1);
                if(!up_uncov){ u128 o=F&~bitc; uint64_t x=mix(o); if(shard_of(x)==t) hm_add_h(out,o,cnt,x); }
                { u128 o=F|bitc; if(c>0) o&=~bitl; uint64_t x=mix(o); if(shard_of(x)==t) hm_add_h(out,o,cnt,x); }
            }else{
                int up_ch=(int)((F>>c)&1), left_ch=(c>0)?(int)((F>>(c-1))&1):0;
                u128 o=(up_ch||left_ch)?(F&~bitc):(F|bitc); uint64_t x=mix(o);
                if(shard_of(x)==t) hm_add_h(out,o,cnt,x);
            }
        }
    }
    return NULL;
}
static uint64_t cover_shard(int nn,int par,uint64_t shardcapbits){
    n=nn; parity=par;
    uint64_t scap=1ULL<<shardcapbits;
    HMap A[64], B[64];
    for(int i=0;i<NT;i++){ hm_init(&A[i],scap); hm_init(&B[i],scap); }
    CUR=A; NXT=B;
    { u128 z=0; uint64_t x=mix(z); hm_add_h(&CUR[shard_of(x)],z,1,x); }
    pthread_t th[64]; Task tk[64];
    for(int r=0;r<n;r++){
        for(int c=0;c<n;c++){
            int ch=is_chooser(r,c);
            u128 bitc=(u128)1<<c, bitl=(c>0)?((u128)1<<(c-1)):0;
            for(int i=0;i<NT;i++) hm_clear(&NXT[i]);
            if(NT>1){
                for(int t=0;t<NT;t++){ tk[t]=(Task){t,ch,c,bitc,bitl};
                    pthread_create(&th[t],NULL,worker,&tk[t]); }
                for(int t=0;t<NT;t++) pthread_join(th[t],NULL);
            }else{
                tk[0]=(Task){0,ch,c,bitc,bitl}; worker(&tk[0]);
            }
            HMap*tmp=CUR; CUR=NXT; NXT=tmp;
        }
    }
    u128 covmask=0;
    for(int c=0;c<n;c++) if(!is_chooser(n-1,c)) covmask|=(u128)1<<c;
    uint64_t tot=0;
    for(int s=0;s<NT;s++){ HMap*M=&CUR[s];
        for(uint64_t j=0;j<M->used;j++){ uint64_t i=M->idxs[j];
            if((M->keys[i]&covmask)==0){ tot+=M->vals[i]; if(tot>=PRIME) tot-=PRIME; } } }
    for(int i=0;i<NT;i++){ free(A[i].keys);free(A[i].vals);free(A[i].idxs);
                           free(B[i].keys);free(B[i].vals);free(B[i].idxs); }
    return tot;
}
int main(int argc,char**argv){
    if(argc<3){ fprintf(stderr,"usage: %s n prime [shardcapbits] [NT(pow2)]\n",argv[0]); return 1; }
    int N=atoi(argv[1]); PRIME=strtoull(argv[2],0,10);
    uint64_t shardcapbits=(argc>3)?atoi(argv[3]):18;
    NT=(argc>4)?atoi(argv[4]):8;
    LGNT=0; while((1<<LGNT)<NT) LGNT++;
    if((1<<LGNT)!=NT){ fprintf(stderr,"NT must be a power of 2\n"); return 1; }
    uint64_t f=cover_shard(N,0,shardcapbits);
    uint64_t g=((N*N)%2==0)? f : cover_shard(N,1,shardcapbits);
    printf("%llu %llu\n",(unsigned long long)f,(unsigned long long)g);
    return 0;
}
