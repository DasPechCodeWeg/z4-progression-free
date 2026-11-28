// Non-mid-point reducible sets in Z_m^d via a permutation decoder: scan a permutation of all points and add a point iff it is not
// the mid-point of two points already added.  The result is reducible (remove in reverse order of addition), and every reducible
// set arises this way.  Simulated annealing on the permutation.
// usage: perm m d seconds seed T0 [initfile: indices in ADDITION order (= reverse removal order)]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <stdint.h>
static uint64_t rs; static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
int m,d,n,H; int *halves,*hcnt,*dig; int *mc,*P,*pos,*S,*bestP; unsigned char *inS;
static inline int sumidx(int i,int j){ int s=0,mul=1; for(int c=0;c<d;c++){ s+=((dig[i*d+c]+dig[j*d+c])%m)*mul; mul*=m; } return s; }
static int *sumtab;
static int decode(void){ memset(mc,0,sizeof(int)*n); int k=0;
  for(int t=0;t<n;t++){ int y=P[t]; inS[y]=0; if(mc[y]) continue; 
    for(int a=0;a<k;a++){ int s=sumtab[(size_t)y*n+S[a]]; for(int h=0;h<hcnt[s];h++) mc[halves[s*H+h]]++; }
    S[k++]=y; inS[y]=1; }
  return k; }
int main(int argc,char**argv){
  m=atoi(argv[1]); d=atoi(argv[2]); double secs=atof(argv[3]); rs=strtoull(argv[4],0,10)*0x9E3779B97F4A7C15ULL+12345; double T0=atof(argv[5]);
  n=1; for(int i=0;i<d;i++) n*=m; H=1; if(m%2==0) for(int i=0;i<d;i++) H*=2;
  dig=malloc(sizeof(int)*(size_t)n*d); for(int i=0;i<n;i++){ int t=i; for(int c=0;c<d;c++){ dig[i*d+c]=t%m; t/=m; } }
  sumtab=malloc(sizeof(int)*(size_t)n*n); for(int i=0;i<n;i++) for(int j=0;j<n;j++) sumtab[(size_t)i*n+j]=sumidx(i,j);
  halves=malloc(sizeof(int)*(size_t)n*H); hcnt=calloc(n,sizeof(int));
  for(int y=0;y<n;y++){ int s=sumtab[(size_t)y*n+y]; halves[s*H+hcnt[s]++]=y; }
  mc=malloc(sizeof(int)*n); P=malloc(sizeof(int)*n); pos=malloc(sizeof(int)*n); S=malloc(sizeof(int)*n); bestP=malloc(sizeof(int)*n); inS=calloc(n,1);
  for(int i=0;i<n;i++) P[i]=i;
  for(int i=n-1;i>0;i--){ int j=rnd()%(i+1); int t=P[i]; P[i]=P[j]; P[j]=t; }
  if(argc>6){ FILE*f=fopen(argv[6],"r"); int x,k=0; unsigned char*seen=calloc(n,1); int *Q=malloc(sizeof(int)*n);
    while(f && fscanf(f,"%d",&x)==1) if(x>=0&&x<n&&!seen[x]){ seen[x]=1; Q[k++]=x; }
    for(int i=0;i<n;i++) if(!seen[P[i]]) Q[k++]=P[i]; memcpy(P,Q,sizeof(int)*n); }
  int cur=decode(), best=cur; memcpy(bestP,P,sizeof(int)*n);
  time_t t0=time(0); double el=0; long it=0; int *save=malloc(sizeof(int)*n);
  while(el<secs){ it++; if((it&127)==0) el=difftime(time(0),t0);
    double T=T0*(1-el/secs)+0.02;
    memcpy(save,P,sizeof(int)*n);
    int mv=rnd()%3;
    if(mv==0){ int i=rnd()%n,j=rnd()%n; int t=P[i]; P[i]=P[j]; P[j]=t; }
    else { // move a point that is currently OUT to an earlier position (mv==1: random earlier slot, mv==2: just before a random member)
      int tries=0,i; do { i=rnd()%n; } while(inS[P[i]] && ++tries<50);
      int j=(mv==1)? (int)(rnd()%(i+1)) : 0; if(mv==2){ j=rnd()%(i+1); }
      int y=P[i]; for(int k=i;k>j;k--) P[k]=P[k-1]; P[j]=y; }
    int v=decode();
    if(v>=cur || exp((v-cur)/T)*18446744073709551615.0>(double)rnd()){ cur=v; if(v>best){ best=v; memcpy(bestP,P,sizeof(int)*n); fprintf(stderr,"  Z_%d^%d: %d (it %ld, %.0fs)\n",m,d,best,it,el); } }
    else { memcpy(P,save,sizeof(int)*n); decode(); } }
  memcpy(P,bestP,sizeof(int)*n); int k=decode(); printf("%d\n",k); for(int a=k-1;a>=0;a--) printf("%d ",S[a]); printf("\n");   // removal order
  fprintf(stderr,"Z_%d^%d: %d (iterations %ld)\n",m,d,k,it); return 0; }
