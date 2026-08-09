// Broken-profile (cell-by-cell) covering DP for A133793 two-coverings, MOD p.
// Replaces the row-at-once 2^(n/2) submask enumeration with O(1) work per cell,
// removing the time wall. State = an n-bit frontier; value = count mod p.
//
// Frontier bit c, just before processing cell (r,c):
//   F[c] holds cell (r-1,c) (column c not yet touched this row).
//   If that cell is a CHOOSER: bit = chosen?   (1=chosen)
//   If that cell is a COVEREE: bit = uncovered? (1=still needs a neighbor)
// Chooser/coveree of (r,c) is fixed by ((r+c)&1)==parity.
//
// Processing cell (r,c):
//  CHOOSER: branch chosen in {0,1}.
//    - up-neighbor coveree (r-1,c)=F[c] is FINALIZED now (its down-neighbor is
//      (r,c)); if it is still uncovered and we are not chosen -> prune.
//    - if chosen, it covers its left coveree (r,c-1)=F[c-1]: clear that bit.
//    - write F[c] = chosen.
//  COVEREE: no choice.
//    - covered initially by up chooser F[c] or left chooser F[c-1].
//    - write F[c] = covered ? 0 : 1  (uncovered flag).
// Init frontier = 0 (row -1: choosers "not chosen", coverees "covered") so the
// top boundary never prunes. At the end, require every coveree slot = 0.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static int n, parity;
static uint64_t PRIME;
static inline int is_chooser(int r,int c){ return ((r+c)&1)==parity; }

typedef struct { u128 *keys; uint64_t *vals; uint64_t *idxs; uint64_t mask, used; } HMap;
static const u128 EMPTY = ~(u128)0;
static void hm_init(HMap*h,uint64_t cap){ h->mask=cap-1; h->used=0;
    h->keys=malloc(cap*sizeof(u128)); h->vals=malloc(cap*sizeof(uint64_t));
    h->idxs=malloc(cap*sizeof(uint64_t));
    for(uint64_t i=0;i<cap;i++) h->keys[i]=EMPTY; }
// clear only the slots we actually touched (used count is Fibonacci-small)
static void hm_clear(HMap*h){ for(uint64_t j=0;j<h->used;j++) h->keys[h->idxs[j]]=EMPTY; h->used=0; }
static inline void hm_add(HMap*h,u128 k,uint64_t v){
    uint64_t x=((uint64_t)k ^ (uint64_t)(k>>64))*0x9E3779B97F4A7C15ULL;
    uint64_t i=(x^(x>>29))&h->mask;
    while(h->keys[i]!=EMPTY){ if(h->keys[i]==k){ h->vals[i]=(h->vals[i]+v)%PRIME; return;} i=(i+1)&h->mask; }
    h->keys[i]=k; h->vals[i]=v%PRIME; h->idxs[h->used]=i; h->used++;
    if(h->used > h->mask-(h->mask>>3)){ fprintf(stderr,"FATAL overflow\n"); exit(3);} }

static uint64_t cover_bp(int nn,int par,uint64_t capbits){
    n=nn; parity=par;
    uint64_t cap=1ULL<<capbits;
    HMap A,B; hm_init(&A,cap); hm_init(&B,cap);
    HMap *cur=&A,*nxt=&B;
    hm_add(cur,(u128)0,1);
    for(int r=0;r<n;r++){
        for(int c=0;c<n;c++){
            hm_clear(nxt);
            int ch=is_chooser(r,c);
            u128 bitc=(u128)1<<c;
            u128 bitl=(c>0)?((u128)1<<(c-1)):0;
            uint64_t used=cur->used;
            for(uint64_t j=0; j<used; j++){
                uint64_t idx=cur->idxs[j];
                u128 F=cur->keys[idx]; uint64_t cnt=cur->vals[idx];
                if(ch){
                    int up_uncov=(int)((F>>c)&1);      // coveree (r-1,c) uncovered?
                    // branch not-chosen
                    if(!up_uncov){                      // else pruned (can't cover it)
                        u128 nF=F & ~bitc;              // F[c]=0 (not chosen)
                        hm_add(nxt,nF,cnt);
                    }
                    // branch chosen
                    {
                        u128 nF=F | bitc;               // F[c]=1 (chosen)
                        if(c>0) nF &= ~bitl;            // cover left coveree (r,c-1)
                        hm_add(nxt,nF,cnt);
                    }
                }else{
                    int up_ch=(int)((F>>c)&1);           // chooser (r-1,c) chosen?
                    int left_ch=(c>0)?(int)((F>>(c-1))&1):0; // chooser (r,c-1) chosen?
                    u128 nF;
                    if(up_ch||left_ch) nF=F & ~bitc;     // covered -> uncovered flag 0
                    else               nF=F | bitc;      // uncovered flag 1
                    hm_add(nxt,nF,cnt);
                }
            }
            HMap*t=cur; cur=nxt; nxt=t;
        }
    }
    // require every coveree slot in final frontier (row n-1) = 0 (covered)
    u128 covmask=0;
    for(int c=0;c<n;c++) if(!is_chooser(n-1,c)) covmask|=(u128)1<<c;
    uint64_t tot=0;
    for(uint64_t j=0;j<cur->used;j++){ uint64_t i=cur->idxs[j];
        if((cur->keys[i]&covmask)==0) tot=(tot+cur->vals[i])%PRIME; }
    free(A.keys); free(A.vals); free(B.keys); free(B.vals);
    return tot;
}
int main(int argc,char**argv){
    if(argc<3){ fprintf(stderr,"usage: %s n prime [capbits]\n",argv[0]); return 1; }
    int N=atoi(argv[1]); PRIME=strtoull(argv[2],0,10);
    uint64_t capbits=(argc>3)?atoi(argv[3]):20;
    uint64_t f=cover_bp(N,0,capbits);
    uint64_t g=((N*N)%2==0)? f : cover_bp(N,1,capbits);
    printf("%llu %llu\n",(unsigned long long)f,(unsigned long long)g);
    return 0;
}
