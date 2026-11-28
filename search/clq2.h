// max clique in Cayley graph Cay(F_2^d, A) (always contains 0, so = 1 + max clique inside A with a~b iff a^b in A). d<=8.
#include <stdint.h>
#include <string.h>
#ifndef W
#define W 4
#endif
#define NV (64*W)
typedef struct { uint64_t w[W]; } bs;
static inline int bs_test(const bs*a,int i){ return (a->w[i>>6]>>(i&63))&1; }
static inline void bs_set(bs*a,int i){ a->w[i>>6]|=1ULL<<(i&63); }
static inline void bs_clr(bs*a,int i){ a->w[i>>6]&=~(1ULL<<(i&63)); }
static inline int bs_cnt(const bs*a){ int c=0; for(int i=0;i<W;i++) c+=__builtin_popcountll(a->w[i]); return c; }
static inline int bs_empty(const bs*a){ for(int i=0;i<W;i++) if(a->w[i]) return 0; return 1; }
static inline int bs_first(const bs*a){ for(int i=0;i<W;i++) if(a->w[i]) return i*64+__builtin_ctzll(a->w[i]); return -1; }
static bs clq_adj[NV]; static int clq_best; static long clq_nodes, clq_limit;
static void clq_expand(bs P,int size){
  if(clq_limit && clq_nodes>clq_limit) return;
  clq_nodes++;
  // greedy colouring
  int order[NV],col[NV],m=0; bs U=P; int c=0;
  while(!bs_empty(&U)){ c++; bs Q=U;
    while(!bs_empty(&Q)){ int v=bs_first(&Q); bs_clr(&Q,v); bs_clr(&U,v); for(int i=0;i<W;i++) Q.w[i]&=~clq_adj[v].w[i]; order[m]=v; col[m]=c; m++; } }
  for(int i=m-1;i>=0;i--){
    if(size+col[i]<=clq_best) return;
    int v=order[i]; bs N; for(int k=0;k<W;k++) N.w[k]=P.w[k]&clq_adj[v].w[k];
    if(size+1>clq_best) clq_best=size+1;
    if(!bs_empty(&N)) clq_expand(N,size+1);
    bs_clr(&P,v); } }
static int cayley_clique(int n,const bs*A,int lb){
  for(int a=0;a<n;a++){ memset(&clq_adj[a],0,sizeof(bs)); if(!bs_test(A,a)) continue; for(int b=0;b<n;b++) if(b!=a && bs_test(A,b) && bs_test(A,a^b)) bs_set(&clq_adj[a],b); }
  clq_best=lb>1?lb:1; clq_nodes=0; if(!bs_empty(A)) clq_expand(*A,1); return clq_best; }
