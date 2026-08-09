// Broken-profile covering DP for A133793, MOD p, TWO-PHASE sharded.
// Fixes the redundant-read ceiling of tdom_shard.c (which capped ~2x on 16
// cores). Same frontier semantics and reduction as tdom_shard.c.
//
// State is held in NT persistent shards, keyed by hash(key). Each cell-step:
//   PHASE 1 (parallel over source shards): thread s streams ONLY its own shard
//     CUR[s], emits each output, and appends it to a per-(source,dest) buffer
//     buf[s][dest] with no hashing. No redundant reads; no locks (thread s owns
//     row s of buffers).
//   PHASE 2 (parallel over dest shards): thread d rebuilds NXT[d] by hashing in
//     every buffered entry destined for d, buf[0..NT-1][d]. Each dest touched by
//     exactly one thread, so no locks; the expensive random-access writes are
//     split NT ways with zero duplicated work.
// A key lives in exactly one shard (by hash), so counts never need cross-shard
// merging and the final answer is the sum over all shards.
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
static inline int shard_of(uint64_t x){ return LGNT ? (int)(x >> (64-LGNT)) : 0; }
static inline void hm_add(HMap*h,u128 k,uint64_t v){
    uint64_t x=mix(k), i=(x^(x>>29))&h->mask;
    while(h->keys[i]!=EMPTY){
        if(h->keys[i]==k){ uint64_t s=h->vals[i]+v; h->vals[i]=(s>=PRIME)?s-PRIME:s; return; }
        i=(i+1)&h->mask; }
    h->keys[i]=k; h->vals[i]=v; h->idxs[h->used++]=i;
    if(h->used > h->mask-(h->mask>>3)){ fprintf(stderr,"FATAL overflow shard\n"); exit(3);} }

typedef struct { u128 key; uint64_t cnt; } Ent;
static HMap *CUR, *NXT;
static Ent **buf;            // NT*NT buffers; buf[s*NT+d]
static uint64_t *bufn;       // NT*NT live counts (reset each cell)
static uint64_t *bufcap;     // NT*NT capacities (grow on demand, never shrink)
static int G_ch, G_c; static u128 G_bitc, G_bitl;

static void* phase1(void*arg){
    int s=(int)(intptr_t)arg; int ch=G_ch, c=G_c; u128 bitc=G_bitc, bitl=G_bitl;
    HMap*M=&CUR[s]; uint64_t used=M->used;
    uint64_t *cnts=&bufn[s*NT], *caps=&bufcap[s*NT]; Ent **row=&buf[s*NT];
    for(uint64_t j=0;j<used;j++){
        uint64_t idx=M->idxs[j]; u128 F=M->keys[idx]; uint64_t cnt=M->vals[idx];
        int k=0; u128 outs[2];
        if(ch){
            if(!((F>>c)&1)) outs[k++]=F&~bitc;
            { u128 nF=F|bitc; if(c>0) nF&=~bitl; outs[k++]=nF; }
        }else{
            int up=(int)((F>>c)&1), lf=(c>0)?(int)((F>>(c-1))&1):0;
            outs[k++]=(up||lf)?(F&~bitc):(F|bitc);
        }
        for(int e=0;e<k;e++){ u128 key=outs[e]; int d=shard_of(mix(key));
            uint64_t m=cnts[d];
            if(m>=caps[d]){ caps[d]<<=1; row[d]=realloc(row[d],caps[d]*sizeof(Ent));
                if(!row[d]){ fprintf(stderr,"FATAL buffer realloc\n"); exit(5);} }
            row[d][m].key=key; row[d][m].cnt=cnt; cnts[d]=m+1; }
    }
    return NULL;
}
static void* phase2(void*arg){
    int d=(int)(intptr_t)arg; HMap*out=&NXT[d]; hm_clear(out);
    for(int s=0;s<NT;s++){ Ent*B=buf[s*NT+d]; uint64_t m=bufn[s*NT+d];
        for(uint64_t k=0;k<m;k++) hm_add(out,B[k].key,B[k].cnt); }
    return NULL;
}
static uint64_t cover2(int nn,int par,uint64_t shardcapbits){
    n=nn; parity=par;
    uint64_t scap=1ULL<<shardcapbits;
    HMap A[64], B[64];
    for(int i=0;i<NT;i++){ hm_init(&A[i],scap); hm_init(&B[i],scap); }
    CUR=A; NXT=B;
    buf=malloc(NT*NT*sizeof(Ent*)); bufn=malloc(NT*NT*sizeof(uint64_t));
    bufcap=malloc(NT*NT*sizeof(uint64_t));
    uint64_t INIT=1ULL<<10;
    for(int i=0;i<NT*NT;i++){ bufcap[i]=INIT; buf[i]=malloc(INIT*sizeof(Ent));
        if(!buf[i]){ fprintf(stderr,"FATAL buffer malloc\n"); exit(4);} }
    { u128 z=0; hm_add(&CUR[shard_of(mix(z))],z,1); }
    pthread_t th[64];
    for(int r=0;r<n;r++){
        for(int c=0;c<n;c++){
            G_ch=is_chooser(r,c); G_c=c; G_bitc=(u128)1<<c; G_bitl=(c>0)?((u128)1<<(c-1)):0;
            for(int i=0;i<NT*NT;i++) bufn[i]=0;
            if(NT>1){
                for(int s=0;s<NT;s++) pthread_create(&th[s],NULL,phase1,(void*)(intptr_t)s);
                for(int s=0;s<NT;s++) pthread_join(th[s],NULL);
                for(int d=0;d<NT;d++) pthread_create(&th[d],NULL,phase2,(void*)(intptr_t)d);
                for(int d=0;d<NT;d++) pthread_join(th[d],NULL);
            }else{
                phase1((void*)(intptr_t)0); phase2((void*)(intptr_t)0);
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
    for(int i=0;i<NT*NT;i++) free(buf[i]); free(buf); free(bufn); free(bufcap);
    return tot;
}
int main(int argc,char**argv){
    if(argc<3){ fprintf(stderr,"usage: %s n prime [shardcapbits] [NT(pow2)] [bufcapbits]\n",argv[0]); return 1; }
    int N=atoi(argv[1]); PRIME=strtoull(argv[2],0,10);
    uint64_t shardcapbits=(argc>3)?atoi(argv[3]):18;
    NT=(argc>4)?atoi(argv[4]):8;
    LGNT=0; while((1<<LGNT)<NT) LGNT++;
    if((1<<LGNT)!=NT){ fprintf(stderr,"NT must be a power of 2\n"); return 1; }
    uint64_t f=cover2(N,0,shardcapbits);
    uint64_t g=((N*N)%2==0)? f : cover2(N,1,shardcapbits);
    printf("%llu %llu\n",(unsigned long long)f,(unsigned long long)g);
    return 0;
}
