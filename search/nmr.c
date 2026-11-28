// Local search for large non-mid-point reducible subsets of Z_m^d (any m>=2).
// usage: nmr m d seconds seed [initfile with point indices]   output: size, then removal order as indices
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
static uint64_t rs; static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
int m,d,n,H; int *sumidx; int *halves,*hcnt; // halves[s*H + k]
int *cnt,*ord,*stk; unsigned char *in;
static int peel(const int*S,int k,int*order){
  for(int a=0;a<k;a++){ cnt[S[a]]=0; in[S[a]]=1; }
  for(int a=0;a<k;a++) for(int b=a+1;b<k;b++){ int s=sumidx[S[a]*n+S[b]]; for(int h=0;h<hcnt[s];h++){ int y=halves[s*H+h]; if(in[y]) cnt[y]++; } }
  int sp=0,left=k,no=0; for(int a=0;a<k;a++) if(cnt[S[a]]==0) stk[sp++]=S[a];
  while(sp){ int y=stk[--sp]; if(!in[y]) continue; in[y]=0; left--; if(order) order[no++]=y;
    for(int a=0;a<k;a++){ int x=S[a]; if(!in[x]) continue; int s=sumidx[x*n+y]; for(int h=0;h<hcnt[s];h++){ int w=halves[s*H+h]; if(in[w]){ if(--cnt[w]==0) stk[sp++]=w; } } } }
  for(int a=0;a<k;a++) in[S[a]]=0;
  return left==0; }
int main(int argc,char**argv){
  m=atoi(argv[1]); d=atoi(argv[2]); double secs=atof(argv[3]); rs=strtoull(argv[4],0,10)*0x9E3779B97F4A7C15ULL+12345;
  n=1; for(int i=0;i<d;i++) n*=m; H=1; if(m%2==0) for(int i=0;i<d;i++) H*=2;
  sumidx=malloc(sizeof(int)*(size_t)n*n); halves=malloc(sizeof(int)*(size_t)n*H); hcnt=calloc(n,sizeof(int));
  int *dig=malloc(sizeof(int)*(size_t)n*d);
  for(int i=0;i<n;i++){ int t=i; for(int c=0;c<d;c++){ dig[i*d+c]=t%m; t/=m; } }
  for(int i=0;i<n;i++) for(int j=0;j<n;j++){ int s=0,mul=1; for(int c=0;c<d;c++){ s+=((dig[i*d+c]+dig[j*d+c])%m)*mul; mul*=m; } sumidx[i*n+j]=s; }
  for(int y=0;y<n;y++){ int s=sumidx[y*n+y]; halves[s*H+hcnt[s]++]=y; }
  cnt=calloc(n,sizeof(int)); ord=malloc(sizeof(int)*n); stk=malloc(sizeof(int)*(size_t)n*4); in=calloc(n,1);
  int *cur=malloc(sizeof(int)*n),*best=malloc(sizeof(int)*n),*T=malloc(sizeof(int)*n),*perm=malloc(sizeof(int)*n); int kc=0,kb=0;
  unsigned char *mem=calloc(n,1);
  if(argc>5){ FILE*f=fopen(argv[5],"r"); int v; while(f&&fscanf(f,"%d",&v)==1) if(v>=0&&v<n&&!mem[v]){ cur[kc++]=v; mem[v]=1; } if(f)fclose(f); if(!peel(cur,kc,0)){ fprintf(stderr,"init not reducible\n"); kc=0; } }
  time_t t0=time(0); long it=0; int first=1;
  while(first || difftime(time(0),t0)<secs){
    int kt=0; memset(mem,0,n);
    if(first){ for(int a=0;a<kc;a++){ T[kt++]=cur[a]; mem[cur[a]]=1; } first=0; }
    else { int rem=1+rnd()%( (kc/6>2)?kc/6:2 ); for(int a=0;a<kc;a++) perm[a]=cur[a]; for(int a=kc-1;a>0;a--){ int b=rnd()%(a+1); int t=perm[a];perm[a]=perm[b];perm[b]=t; }
      for(int a=0;a<kc-rem && a<kc;a++){ T[kt++]=perm[a]; mem[perm[a]]=1; } }
    for(int a=0;a<n;a++) perm[a]=a; for(int a=n-1;a>0;a--){ int b=rnd()%(a+1); int t=perm[a];perm[a]=perm[b];perm[b]=t; }
    for(int a=0;a<n;a++){ int p=perm[a]; if(mem[p]) continue; T[kt]=p; if(peel(T,kt+1,0)){ kt++; mem[p]=1; } }
    if(kt>=kc){ kc=kt; memcpy(cur,T,sizeof(int)*kt); }
    if(kt>kb){ kb=kt; memcpy(best,T,sizeof(int)*kt); }
    it++; }
  peel(best,kb,ord); printf("%d\n",kb); for(int a=0;a<kb;a++) printf("%d ",ord[a]); printf("\n"); fprintf(stderr,"Z_%d^%d: %d (iterations %ld)\n",m,d,kb,it); return 0; }
