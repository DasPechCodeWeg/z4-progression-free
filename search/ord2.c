// Simulated annealing on the order of parity classes of Z_4^d (d<=8), exact clique numbers with a hash cache.
// usage: ord2 d seconds seed T0 [orderfile lowest..highest]
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "clq.h"
static uint64_t rs; static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
#define HS (1<<22)
static bs hk[HS]; static short hv[HS];
static int d,n; static int rk[256],ord[256],wt[256];
static int cliq(const bs*A){
  uint64_t h=A->w[0]*0x9E3779B97F4A7C15ULL^A->w[1]*0xC2B2AE3D27D4EB4FULL^A->w[2]*0x165667B19E3779F9ULL^A->w[3]*0x27D4EB2F165667C5ULL; h^=h>>29; 
  unsigned i=h&(HS-1);
  for(int t=0;t<8;t++){ unsigned j=(i+t)&(HS-1); if(hv[j]==0) { int v=cayley_clique(n,A,1); hk[j]=*A; hv[j]=v; return v; } if(!memcmp(&hk[j],A,sizeof(bs))) return hv[j]; }
  int v=cayley_clique(n,A,1); hk[i]=*A; hv[i]=v; return v; }
static int weight(int pi){ bs A; memset(&A,0,sizeof A); for(int e=1;e<n;e++) if(rk[pi^e]<rk[pi]) bs_set(&A,e); return cliq(&A); }
int main(int argc,char**argv){
  d=atoi(argv[1]); n=1<<d; double secs=atof(argv[2]); rs=strtoull(argv[3],0,10)*0x9E3779B97F4A7C15ULL+7; double T0=atof(argv[4]); if(getenv("CLQLIM")) clq_limit=atol(getenv("CLQLIM"));
  if(argc>5){ FILE*f=fopen(argv[5],"r"); if(!f) return 3; char buf[64]; if(!fgets(buf,64,f)) return 3; for(int i=0;i<n;i++) if(fscanf(f,"%d",&ord[i])!=1) return 2; fclose(f); }
  else { int k=0; for(int w=d;w>=0;w--) for(int p=0;p<n;p++) if(__builtin_popcount(p)==w) ord[k++]=p; }
  for(int i=0;i<n;i++) rk[ord[i]]=i;
  long cur=0; for(int p=0;p<n;p++){ wt[p]=weight(p); cur+=wt[p]; }
  long bst=cur; int bord[256]; memcpy(bord,ord,sizeof ord); time_t t0=time(0); long it=0; double el=0;
  while(el<secs){
    it++; if((it&255)==0) el=difftime(time(0),t0);
    double T=T0*(1-el/secs)+0.05;
    int i=rnd()%n, j; int mv=rnd()%4;
    if(mv<2){ j=i+1; if(j>=n) continue; } else j=rnd()%n;
    if(i==j) continue; if(i>j){ int t=i;i=j;j=t; }
    int so[256],sw[256]; memcpy(so,ord,sizeof(int)*n); memcpy(sw,wt,sizeof(int)*n);
    if(mv<3){ int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
    else if(rnd()&1){ int t=ord[i]; for(int k=i;k<j;k++) ord[k]=ord[k+1]; ord[j]=t; }
    else { int t=ord[j]; for(int k=j;k>i;k--) ord[k]=ord[k-1]; ord[i]=t; }
    for(int k=i;k<=j;k++) rk[ord[k]]=k;
    long v=cur;
    // only classes whose lower-set changed: those in positions i..j (their relation to others in i..j changed)
    for(int k=i;k<=j;k++){ int p=ord[k]; int w=weight(p); v+=w-wt[p]; wt[p]=w; }
    if(v>=cur || exp((v-cur)/T)*18446744073709551615.0>(double)rnd()){ cur=v; if(v>bst){ bst=v; memcpy(bord,ord,sizeof(int)*n); fprintf(stderr,"  d=%d total %ld (it %ld, %.0fs)\n",d,bst,it,el); } }
    else { memcpy(ord,so,sizeof(int)*n); memcpy(wt,sw,sizeof(int)*n); for(int k=i;k<=j;k++) rk[ord[k]]=k; } }
  printf("%ld\n",bst); for(int i=0;i<n;i++) printf("%d ",bord[i]); printf("\n"); fprintf(stderr,"iterations %ld\n",it); return 0; }
