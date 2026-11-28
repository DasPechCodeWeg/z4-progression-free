// Independent from-scratch check that a point set in Z_m^d is non-mid-point reducible
// (Elsholtz-Proske-Sauermann, arXiv:2401.12802, Def. 2.1/2.3; convention: y is a mid-point of S if x+z=2y for DISTINCT x,z in S).
// Method: cnt[y] = number of unordered pairs {x,z} of remaining points with x+z=2y.  Repeatedly delete a point with cnt 0 and
// subtract the pairs it was part of.  Deleting points never creates mid-points, so the greedy deletion is complete.
// Input: the repo JSON {"q":m,"d":d,"removal_order":[[..],..]}; the stored order is ignored.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); if(!f){ printf("cannot open\n"); return 2; }
  fseek(f,0,SEEK_END); long sz=ftell(f); fseek(f,0,SEEK_SET); char*buf=malloc(sz+1); if(fread(buf,1,sz,f)!=(size_t)sz) return 2; buf[sz]=0; fclose(f);
  char*pq=strstr(buf,"\"q\""); char*pd=strstr(buf,"\"d\""); char*pr=strstr(buf,"\"removal_order\""); if(!pq||!pd||!pr){ printf("bad json\n"); return 2; }
  int m=atoi(strchr(pq,':')+1), d=atoi(strchr(pd,':')+1);
  long cap=sz/2+8; int*num=malloc(sizeof(int)*cap); long k=0; { int depth=0; for(char*p=strchr(pr,':')+1;*p;p++){ if(*p=='[') depth++; else if(*p==']'){ depth--; if(depth==0) break; } else if(isdigit((unsigned char)*p)){ num[k++]=strtol(p,&p,10); p--; } } }   // only the removal_order array
  if(k%d){ printf("coordinate count not divisible by d\n"); return 2; } long n=k/d;
  long M=1; for(int i=0;i<d;i++) M*=m; if(M>(1L<<28)){ printf("group too large\n"); return 2; }
  int*id=malloc(sizeof(int)*M); for(long i=0;i<M;i++) id[i]=-1;
  for(long i=0;i<n;i++){ long x=0; for(int c=d-1;c>=0;c--){ int v=num[i*d+c]; if(v<0||v>=m){ printf("coordinate out of range\n"); return 2; } x=x*m+v; } if(id[x]>=0){ printf("duplicate point\n"); return 2; } id[x]=i; }
  int*P=num; long*cnt=calloc(n,sizeof(long)); char*alive=malloc(n); memset(alive,1,n);
  int nh = (m%2==0)? (1<<d) : 1; int half=m/2, inv=(m+1)/2;
  // pass sign=+1 over all pairs builds counts; later removal of x subtracts pairs (x,z) for alive z
  #define FORMID(x,z,ACTION) { int ok=1; int s[32]; for(int c=0;c<d;c++){ s[c]=(P[(x)*d+c]+P[(z)*d+c])%m; if(m%2==0 && (s[c]&1)){ ok=0; break; } } \
    if(ok){ for(int h=0;h<nh;h++){ long y=0; for(int c=d-1;c>=0;c--){ int v = (m%2==0)? (s[c]/2 + ((h>>c&1)?half:0))%m : (int)((long)s[c]*inv%m); y=y*m+v; } int yi=id[y]; if(yi>=0){ ACTION; } } } }
  for(long x=0;x<n;x++) for(long z=x+1;z<n;z++) FORMID(x,z, cnt[yi]++ )
  long removed=0; long*stack=malloc(sizeof(long)*n); long sp=0; char*queued=calloc(n,1);
  for(long i=0;i<n;i++) if(cnt[i]==0){ stack[sp++]=i; queued[i]=1; }
  while(sp){ long x=stack[--sp]; if(cnt[x]!=0){ printf("internal error\n"); return 3; } alive[x]=0; removed++;
    for(long z=0;z<n;z++) if(alive[z]) FORMID(x,z, if(alive[yi]){ cnt[yi]--; if(cnt[yi]==0&&!queued[yi]){ queued[yi]=1; stack[sp++]=yi; } } ) }
  if(removed==n) printf("%s: |S|=%ld in Z_%d^%d is non-mid-point reducible; rate %.6f\n",argv[1],n,m,d,floor(pow((double)n,1.0/d)*1e5)/1e5);
  else { printf("%s: NOT reducible, stuck with %ld of %ld points\n",argv[1],n-removed,n); return 1; }
  return 0; }
