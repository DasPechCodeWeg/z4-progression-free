// Exact maximum size of a non-mid-point reducible set in Z_4^D (D<=5) by dynamic programming over affine-equivalence classes.
//   G(X) = max over c in X of  w(X+c) + G(X \ c)      (X = set of parity classes still present; c = the top one)
//   w(Y) = max |C| with 0 in C and C+C inside Y        (Y contains 0)
// G is invariant under affine maps of F_2^D, so it is memoised on a canonical form of X under AGL(D,2).
// For D=5 there are 382 classes of subsets (OEIS A000214) instead of 2^32 subsets.
// Canonical form: lexicographically best image of X over all affine frames, found by backtracking with prefix pruning.
// Self-test (D<=4): -DSELFTEST compares G against the plain DP over all subsets.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifndef D
#define D 5
#endif
#define N (1<<D)
typedef uint32_t u32;
static const u32 FULL = (N==32)? 0xffffffffu : ((1u<<N)-1);
// ---------- canonical form ----------
static u32 cX; static int bas[D+1]; static int pt[N]; static long long bestkey[D+1]; static u32 bestimg; static long nframes;
static void crec(int j,u32 img,int inspan_mask_valid, u32 spanmask){
  // j basis vectors chosen so far (pt[0..2^j-1] filled), img = image bits for idx<2^j, spanmask = set of points in the affine span
  if(j==D){ nframes++; bestimg=img; return; }   // reaching here means all levels equal the best so far (or improved)
  int half=1<<j;
  for(int b=1;b<N;b++){ int p=pt[0]^b; if(spanmask>>p&1) continue;
    long long key=0; u32 add=0; for(int idx=0;idx<half;idx++){ int q=pt[idx]^b; int bit=(cX>>q)&1; key=(key<<1)|bit; if(bit) add|=1u<<(half+idx); }
    if(key<bestkey[j+1]) continue;
    if(key>bestkey[j+1]){ bestkey[j+1]=key; for(int t=j+2;t<=D;t++) bestkey[t]=-1; }
    u32 nspan=spanmask; for(int idx=0;idx<half;idx++){ pt[half+idx]=pt[idx]^b; nspan|=1u<<(pt[idx]^b); }
    crec(j+1,img|add,1,nspan); } }
static u32 canon_raw(u32 X){ if(X==0) return 0; cX=X; for(int t=0;t<=D;t++) bestkey[t]=-1; bestimg=0;
  for(int p0=0;p0<N;p0++){ if(!(X>>p0&1)) continue; pt[0]=p0; crec(0,1u,1,1u<<p0); } return bestimg; }
// canonical key of X: bit 63 flags "complemented" (used when |X| > N/2)
static uint64_t canon(u32 X){ int k=__builtin_popcount(X); if(2*k>N) return (1ULL<<63)|canon_raw(FULL&~X); return canon_raw(X); }
// ---------- clique ----------
static int wbest;
static void wrec(u32 Y,u32 cand,int size){ if(size>wbest) wbest=size;
  while(cand){ if(size+__builtin_popcount(cand)<=wbest) return; int c=__builtin_ctz(cand); cand&=cand-1;
    u32 nc=0,t=cand; while(t){ int x=__builtin_ctz(t); t&=t-1; if(Y>>(x^c)&1) nc|=1u<<x; } wrec(Y,nc,size+1); } }
static int wY(u32 Y){ wbest=1; wrec(Y,Y&~1u,1); return wbest; }
static u32 tr(u32 X,int c){ u32 r=0; while(X){ int x=__builtin_ctz(X); X&=X-1; r|=1u<<(x^c); } return r; }
// ---------- memo ----------
#define HS (1<<22)
static uint64_t hk[HS]; static int hv[HS]; static char hu[HS]; static long nstates=0;
// raw-mask -> canonical key cache
#define RS (1<<22)
static u32 rk_[RS]; static uint64_t rv[RS]; static char ru[RS];
static uint64_t canon_cached(u32 X){ u32 h=(X*2654435761u)>>10; h&=RS-1; for(int t=0;t<8;t++){ u32 j=(h+t)&(RS-1); if(!ru[j]) break; if(rk_[j]==X) return rv[j]; }
  uint64_t c=canon(X); for(int t=0;t<8;t++){ u32 j=(h+t)&(RS-1); if(!ru[j]){ ru[j]=1; rk_[j]=X; rv[j]=c; break; } } return c; }
static int G(u32 X){ if(!X) return 0; uint64_t key=canon_cached(X);
  uint64_t h=key*0x9E3779B97F4A7C15ULL; h^=h>>29; unsigned i=h&(HS-1); while(hu[i]){ if(hk[i]==key) return hv[i]; i=(i+1)&(HS-1); }
  int g=0; u32 t=X; while(t){ int c=__builtin_ctz(t); t&=t-1; int v=wY(tr(X,c))+G(X&~(1u<<c)); if(v>g) g=v; }
  i=h&(HS-1); while(hu[i]) i=(i+1)&(HS-1); hu[i]=1; hk[i]=key; hv[i]=g; nstates++; return g; }
int main(void){
#ifdef SELFTEST
  // plain DP over all subsets (D<=4) and comparison with the orbit DP on every subset
  size_t NN=(size_t)1<<N; unsigned short*GG=malloc(NN*sizeof(short)); GG[0]=0; long bad=0;
  for(u32 X=1;X<NN;X++){ int g=0; u32 t=X; while(t){ int c=__builtin_ctz(t); t&=t-1; int v=wY(tr(X,c))+GG[X&~(1u<<c)]; if(v>g) g=v; } GG[X]=g; }
  for(u32 X=1;X<NN;X++) if(G(X)!=GG[X]) bad++;
  printf("D=%d selftest: plain DP max %d, orbit DP max %d, mismatches on all %zu subsets: %ld, classes used %ld\n",D,GG[NN-1],G(FULL),NN,bad,nstates);
#else
  int g=G(FULL);
  printf("D=%d: exact maximum = %d   (affine classes of subsets visited: %ld)\n",D,g,nstates);
  // one optimal sequence of class sizes, top first
  // optimal-path structure: canonical classes of remaining sets X reachable from FULL by optimal moves, per level
  { static uint64_t cur[4096],nxt[4096]; static u32 curX[4096],nxtX[4096]; int nc=1; cur[0]=canon_cached(FULL); curX[0]=FULL;
    for(int lev=0;lev<N;lev++){ int nn=0; long edges=0;
      for(int i=0;i<nc;i++){ u32 Xc=curX[i]; int gx=G(Xc); u32 t=Xc; while(t){ int c=__builtin_ctz(t); t&=t-1; u32 Xn=Xc&~(1u<<c); if(wY(tr(Xc,c))+G(Xn)!=gx) continue; edges++;
          uint64_t k=Xn?canon_cached(Xn):0; int f=0; for(int q=0;q<nn;q++) if(nxt[q]==k){ f=1; break; } if(!f&&nn<4096){ nxt[nn]=k; nxtX[nn]=Xn; nn++; } } }
      printf("level %2d: %d class(es) of remaining set on optimal paths; optimal moves out: %ld\n",lev,nc,edges);
      nc=nn; memcpy(cur,nxt,sizeof(uint64_t)*nn); memcpy(curX,nxtX,sizeof(u32)*nn); if(!nc) break; } }
  u32 X=FULL; printf("one optimal sequence of class sizes (top first):"); while(X){ u32 t=X; while(t){ int c=__builtin_ctz(t); t&=t-1; if(wY(tr(X,c))+G(X&~(1u<<c))==G(X)){ printf(" %d",wY(tr(X,c))); X&=~(1u<<c); break; } } } printf("\n");
#endif
  return 0; }
