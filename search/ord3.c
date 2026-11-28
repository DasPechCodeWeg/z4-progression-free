// Orbit-symmetric version: classes in one orbit of a coordinate-permutation group G share a height (ties are NOT lower).
// SA on the order of orbits.  usage: ord3 d seconds seed T0 group   group: c = cyclic shift, r = cyclic+reflection, b = two blocks of d/2 swapped, n = none
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "clq2.h"
static uint64_t rs; static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
#define HS (1<<20)
static bs *hk; static short *hv;
static int d,n; static int orb[NV],rep[NV],osz[NV],no; static int rk[NV],ord[NV],wt[NV];
static int cliq(const bs*A){
  uint64_t h=0; for(int i=0;i<W;i++) h=(h^A->w[i])*0x9E3779B97F4A7C15ULL+(h>>31); h^=h>>29;
  unsigned i=h&(HS-1);
  for(int t=0;t<8;t++){ unsigned j=(i+t)&(HS-1); if(hv[j]==0) { int v=cayley_clique(n,A,1); hk[j]=*A; hv[j]=v; return v; } if(!memcmp(&hk[j],A,sizeof(bs))) return hv[j]; }
  int v=cayley_clique(n,A,1); hk[i]=*A; hv[i]=v; return v; }
static int weight(int o){ int pi=rep[o]; bs A; memset(&A,0,sizeof A); for(int e=1;e<n;e++) if(rk[orb[pi^e]]<rk[o]) bs_set(&A,e); return cliq(&A); }
static int perm_apply(int x,const int*p){ int y=0; for(int i=0;i<d;i++) if(x>>i&1) y|=1<<p[i]; return y; }
int main(int argc,char**argv){
  d=atoi(argv[1]); n=1<<d; double secs=atof(argv[2]); rs=strtoull(argv[3],0,10)*0x9E3779B97F4A7C15ULL+7; double T0=atof(argv[4]); char g=argv[5][0];
  if(getenv("CLQLIM")) clq_limit=atol(getenv("CLQLIM"));
  hk=calloc(HS,sizeof(bs)); hv=calloc(HS,sizeof(short));
  int gens[8][16],ng=0;
  if(g=='c'||g=='r'){ for(int i=0;i<d;i++) gens[ng][i]=(i+1)%d; ng++; }
  if(g=='r'){ for(int i=0;i<d;i++) gens[ng][i]=(d-i)%d; ng++; }
  if(g=='b'){ for(int i=0;i<d;i++) gens[ng][i]=(i+d/2)%d; ng++; }
  if(g=='g'){ for(int a=6;a<argc;a++){ char*t=argv[a]; for(int i=0;i<d;i++){ gens[ng][i]=strtol(t,&t,10); if(*t==',') t++; } ng++; } }
  if(g=='B'){ for(int i=0;i<d;i++) gens[ng][i]=(i+d/2)%d; ng++; for(int i=0;i<d;i++) gens[ng][i]=(i<d/2)?(i+1)%(d/2):d/2+((i-d/2)+1)%(d/2); ng++; }
  for(int x=0;x<n;x++) orb[x]=-1; no=0;
  for(int x=0;x<n;x++) if(orb[x]<0){ int st[NV],sp=0; st[sp++]=x; orb[x]=no; rep[no]=x; osz[no]=0;
    while(sp){ int y=st[--sp]; osz[no]++; for(int k=0;k<ng;k++){ int z=perm_apply(y,gens[k]); if(orb[z]<0){ orb[z]=no; st[sp++]=z; } } } no++; }
  // initial: by weight, heavy = low
  { int k=0; for(int w=d;w>=0;w--) for(int o=0;o<no;o++) if(__builtin_popcount(rep[o])==w) ord[k++]=o; }
  for(int i=0;i<no;i++) rk[ord[i]]=i;
  long cur=0; for(int o=0;o<no;o++){ wt[o]=weight(o); cur+=(long)wt[o]*osz[o]; }
  fprintf(stderr,"d=%d group %c orbits %d start %ld\n",d,g,no,cur);
  long bst=cur; int bord[NV]; memcpy(bord,ord,sizeof(int)*no); time_t t0=time(0); long it=0; double el=0;
  while(el<secs){
    it++; if((it&63)==0) el=difftime(time(0),t0);
    double T=T0*(1-el/secs)+0.05;
    int i=rnd()%no, j; int mv=rnd()%4;
    if(mv<2){ j=i+1; if(j>=no) continue; } else j=rnd()%no;
    if(i==j) continue; if(i>j){ int t=i;i=j;j=t; }
    int so[NV],sw[NV]; memcpy(so,ord,sizeof(int)*no); memcpy(sw,wt,sizeof(int)*no);
    if(mv<3){ int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
    else if(rnd()&1){ int t=ord[i]; for(int k=i;k<j;k++) ord[k]=ord[k+1]; ord[j]=t; }
    else { int t=ord[j]; for(int k=j;k>i;k--) ord[k]=ord[k-1]; ord[i]=t; }
    for(int k=i;k<=j;k++) rk[ord[k]]=k;
    long v=cur;
    for(int k=i;k<=j;k++){ int o=ord[k]; int w=weight(o); v+=(long)(w-wt[o])*osz[o]; wt[o]=w; }
    if(v>=cur || exp((v-cur)/T)*18446744073709551615.0>(double)rnd()){ cur=v; if(v>bst){ bst=v; memcpy(bord,ord,sizeof(int)*no); fprintf(stderr,"  d=%d total %ld rate %.5f (it %ld, %.0fs)\n",d,bst,exp(log((double)bst)/d),it,el); } }
    else { memcpy(ord,so,sizeof(int)*no); memcpy(wt,sw,sizeof(int)*no); for(int k=i;k<=j;k++) rk[ord[k]]=k; } }
  printf("%ld\n",bst); for(int i=0;i<no;i++) for(int x=0;x<n;x++) if(orb[x]==bord[i]) printf("%d ",x); printf("\n");
  for(int i=0;i<no;i++) printf("%d ",osz[bord[i]]); printf("\n"); fprintf(stderr,"iterations %ld\n",it); return 0; }
