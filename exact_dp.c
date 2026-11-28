// Exact maximum size of a non-mid-point reducible set in Z_4^d for d<=4, by DP over sets of parity classes.
// G(X) = max over c in X of  w(X+c) + G(X \ c),  w(Y) = max |C| with 0 in C, C+C inside Y  (Y contains 0).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static int d,n; static unsigned char *wY; static unsigned short *G;
static int best; 
static void clique(uint32_t Y,uint32_t cand,int size){ if(size>best) best=size;
  while(cand){ if(size+__builtin_popcount(cand)<=best) return; int c=__builtin_ctz(cand); cand&=cand-1;
    uint32_t nc=0, t=cand; while(t){ int x=__builtin_ctz(t); t&=t-1; if(Y>>(x^c)&1) nc|=1u<<x; } clique(Y,nc,size+1); } }
static uint32_t tr(uint32_t X,int c){ uint32_t r=0; while(X){ int x=__builtin_ctz(X); X&=X-1; r|=1u<<(x^c); } return r; }
int main(int argc,char**argv){ d=atoi(argv[1]); n=1<<d; uint32_t full=(n==32)?0xffffffffu:((1u<<n)-1);
  size_t N=(size_t)1<<n; wY=malloc(N); G=malloc(N*sizeof(short));
  for(uint32_t Y=0;Y<N;Y++){ if(!(Y&1)){ wY[Y]=0; continue; } best=1; clique(Y,Y&~1u,1); wY[Y]=best; }
  G[0]=0;
  for(uint32_t X=1;X<N;X++){ int g=0; uint32_t t=X; while(t){ int c=__builtin_ctz(t); t&=t-1; int v=wY[tr(X,c)]+G[X&~(1u<<c)]; if(v>g) g=v; } G[X]=g; }
  printf("d=%d: exact maximum = %d\n",d,G[full]);
  // count optimal top-down sequences' first choices and print one optimal sequence
  uint32_t X=full; printf("one optimal order (top first, class:size):");
  while(X){ uint32_t t=X; while(t){ int c=__builtin_ctz(t); t&=t-1; if(wY[tr(X,c)]+G[X&~(1u<<c)]==G[X]){ printf(" %d:%d",c,wY[tr(X,c)]); X&=~(1u<<c); break; } } }
  printf("\n"); return 0; }
