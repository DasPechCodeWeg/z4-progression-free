// zmx: class-level search for non-mid-point reducible sets in Z_m^d (m divisible by 4) with an EXACT best response.
// h=m/4; class = x mod m/2, point = (class, u), u in F_2^d.  For points of two classes of the same parity all mid-points lie in
// one target class (base(mu,nu) toggled by u^v).  Fix an order on the classes (top first) and a set E of classes allowed to be
// non-empty.  Two points conflict iff their target class is in E and ranked above both of their classes.  Then the best point set
// is, for every parity group separately, a maximum independent set in the conflict graph on the points of that group.
// (If the independent set leaves a class of E empty, the constraints were only stricter than needed; the set is still valid.)
// Annealing over (order, E); independent sets by branch and bound with a node limit (exact when the limit is not hit).
// usage: zmx m d seconds seed T0 outfile [initfile: zmc/zmx solution file]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
#define MW 8
typedef struct { uint64_t w[MW]; } bs;
static int NWd;
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int bt(const bs*a,int i){ return (a->w[i>>6]>>(i&63))&1; }
static inline void bset(bs*a,int i){ a->w[i>>6]|=1ULL<<(i&63); }
static inline void bclr(bs*a,int i){ a->w[i>>6]&=~(1ULL<<(i&63)); }
static inline int bcnt(const bs*a){ int c=0; for(int i=0;i<NWd;i++) c+=__builtin_popcountll(a->w[i]); return c; }
static inline int bempty(const bs*a){ for(int i=0;i<NWd;i++) if(a->w[i]) return 0; return 1; }
static inline int bfirst(const bs*a){ for(int i=0;i<NWd;i++) if(a->w[i]) return i*64+__builtin_ctzll(a->w[i]); return -1; }
static int m,d,h,Q,NC,NL,G,K,NV;       // G parity groups, K classes per group, NV=K*Q points per group
static int *ord,*pos,*grp,*idx,*gcls; static char *inE;
static int *base;                      // base[g][i][j] target class id for classes i,j of group g
static bs *sol; static int *gval;      // per group: chosen points, value
static void coords(int id,int*c){ int t=id&(Q-1),lam=id/Q; for(int i=0;i<d;i++){ c[i]=lam%h + h*((t>>i)&1); lam/=h; } }
static int idof(const int*c){ int lam=0,t=0; for(int i=d-1;i>=0;i--){ lam=lam*h+c[i]%h; } for(int i=0;i<d;i++) if(c[i]>=h) t|=1<<i; return lam*Q+t; }
// ---- max clique (in the compatibility graph) ----
static bs *adj; static int qbest; static bs qbestset,qcur; static long qnodes,qlimit=20000,nlim=0,neval=0;
static void qexpand(bs P,int size){
  if(qnodes>qlimit) return; qnodes++;
  short order[MW*64],col[MW*64]; int mm=0; bs U=P; int c=0;
  while(!bempty(&U)){ c++; bs Qs=U;
    while(!bempty(&Qs)){ int v=bfirst(&Qs); bclr(&Qs,v); bclr(&U,v); for(int k=0;k<NWd;k++) Qs.w[k]&=~adj[v].w[k]; order[mm]=v; col[mm]=c; mm++; } }
  for(int i=mm-1;i>=0;i--){
    if(size+col[i]<=qbest) return;
    int v=order[i]; bs Nn; for(int k=0;k<NWd;k++) Nn.w[k]=P.w[k]&adj[v].w[k];
    bset(&qcur,v);
    if(size+1>qbest){ qbest=size+1; qbestset=qcur; }
    if(!bempty(&Nn)) qexpand(Nn,size+1);
    bclr(&qcur,v); bclr(&P,v); } }
static void solve_group(int g){ neval++;
  const int*cl=gcls+(size_t)g*K; const int*bb=base+(size_t)g*K*K;
  bs V; memset(&V,0,sizeof V);
  for(int i=0;i<K;i++) if(inE[cl[i]]) for(int u=0;u<Q;u++) bset(&V,i*Q+u);
  for(int x=0;x<NV;x++) memset(&adj[x],0,sizeof(bs));
  for(int i=0;i<K;i++){ if(!inE[cl[i]]) continue; int pi=pos[cl[i]];
    for(int j=i;j<K;j++){ if(!inE[cl[j]]) continue; int pj=pos[cl[j]]; int top= pi<pj?pi:pj; int b=bb[i*K+j]; int bl=b&~(Q-1), btg=b&(Q-1);
      // conflict mask over e=u^v: target (bl | (btg^e)) in E and ranked above both
      unsigned bad=0; for(int e=0;e<Q;e++){ int tc=bl|(btg^e); if(inE[tc]&&pos[tc]<top) bad|=1u<<e; }
      for(int u=0;u<Q;u++) for(int v=(i==j?u+1:0);v<Q;v++) if(!(bad>>(u^v)&1)){ bset(&adj[i*Q+u],j*Q+v); bset(&adj[j*Q+v],i*Q+u); } } }
  // incumbent: previous solution restricted to V, greedily made compatible
  bs inc; memset(&inc,0,sizeof inc); int isz=0; { bs T=sol[g]; for(int k=0;k<NWd;k++) T.w[k]&=V.w[k]; bs C=V;
    while(1){ bs X; for(int k=0;k<NWd;k++) X.w[k]=T.w[k]&C.w[k]; int v=bfirst(&X); if(v<0) break; bset(&inc,v); isz++; bclr(&T,v); for(int k=0;k<NWd;k++) C.w[k]&=adj[v].w[k]; }
    // greedy completion
    while(1){ int v=bfirst(&C); if(v<0) break; bset(&inc,v); isz++; for(int k=0;k<NWd;k++) C.w[k]&=adj[v].w[k]; } }
  qbest=isz; qbestset=inc; memset(&qcur,0,sizeof qcur); qnodes=0; qexpand(V,0); if(qnodes>qlimit) nlim++;
  sol[g]=qbestset; gval[g]=qbest; }
static void dump(const char*fn,int total,const int*o,const bs*s){ FILE*f=fopen(fn,"w"); if(!f) return; fprintf(f,"%d %d %d\n",m,d,total);
  for(int i=0;i<NC;i++){ int mu=o[i]; int g=grp[mu],k=idx[mu]; int cc[8]; coords(mu,cc); int w=0; for(int u=0;u<Q;u++) w+=bt(&s[g],k*Q+u); fprintf(f,"%d %d:",mu,w);
    for(int u=0;u<Q;u++) if(bt(&s[g],k*Q+u)){ fprintf(f," "); for(int c=0;c<d;c++) fprintf(f,"%s%d",c?",":"",cc[c]+2*h*((u>>c)&1)); } fprintf(f,"\n"); } fclose(f); }
int main(int argc,char**argv){
  m=atoi(argv[1]); d=atoi(argv[2]); double secs=atof(argv[3]); rs=strtoull(argv[4],0,10)*0x9E3779B97F4A7C15ULL+99; double T0=atof(argv[5]); const char*outfn=argv[6];
  if(m%4||d>5) return 1; h=m/4; Q=1<<d; NL=1; for(int i=0;i<d;i++) NL*=h; NC=NL*Q;
  double Tend=0.03; if(getenv("TEND")) Tend=atof(getenv("TEND")); if(getenv("QLIM")) qlimit=atol(getenv("QLIM"));
  ord=malloc(sizeof(int)*NC); pos=malloc(sizeof(int)*NC); grp=malloc(sizeof(int)*NC); idx=malloc(sizeof(int)*NC); inE=malloc(NC);
  // parity groups
  G=Q; K=NC/G; NV=K*Q; NWd=(NV+63)/64; if(NWd>MW){ fprintf(stderr,"group too large (%d points)\n",NV); return 1; }
  gcls=malloc(sizeof(int)*(size_t)G*K); int*cntg=calloc(G,sizeof(int));
  for(int c=0;c<NC;c++){ int cc[8]; coords(c,cc); int p=0; for(int i=0;i<d;i++) p|=(cc[i]&1)<<i; grp[c]=p; idx[c]=cntg[p]; gcls[(size_t)p*K+cntg[p]++]=c; }
  for(int g=0;g<G;g++) if(cntg[g]!=K) return 5;
  base=malloc(sizeof(int)*(size_t)G*K*K);
  for(int g=0;g<G;g++) for(int i=0;i<K;i++) for(int j=0;j<K;j++){ int a[8],b[8],c[8]; coords(gcls[(size_t)g*K+i],a); coords(gcls[(size_t)g*K+j],b); for(int t=0;t<d;t++) c[t]=((a[t]+b[t])/2)%(2*h); base[((size_t)g*K+i)*K+j]=idof(c); }
  adj=malloc(sizeof(bs)*NV); sol=calloc(G,sizeof(bs)); gval=calloc(G,sizeof(int));
  for(int i=0;i<NC;i++){ ord[i]=i; inE[i]=1; }
  for(int i=NC-1;i>0;i--){ int j=rnd()%(i+1); int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
  if(argc>7){ FILE*f=fopen(argv[7],"r"); if(!f) return 3; char line[8192]; int k=0; char*seen=calloc(NC,1); int*tmp=malloc(sizeof(int)*NC);
    if(!fgets(line,sizeof line,f)) return 3;
    while(fgets(line,sizeof line,f)){ int id,w; if(sscanf(line,"%d %d:",&id,&w)!=2||id<0||id>=NC||seen[id]) continue; seen[id]=1; tmp[k++]=id; inE[id]= w>0;
      char*p=strchr(line,':')+1; int g=grp[id],ki=idx[id];
      while(*p){ while(*p==' ') p++; if(*p<'0'||*p>'9') break; int u=0; for(int c=0;c<d;c++){ int v=strtol(p,&p,10); if(*p==',') p++; if(v>=2*h) u|=1<<c; } bset(&sol[g],ki*Q+u); } }
    for(int i=0;i<NC;i++) if(!seen[ord[i]]){ tmp[k++]=ord[i]; inE[ord[i]]=0; } memcpy(ord,tmp,sizeof(int)*NC); fclose(f); }
  for(int i=0;i<NC;i++) pos[ord[i]]=i;
  int cur=0; for(int g=0;g<G;g++){ solve_group(g); cur+=gval[g]; }
  fprintf(stderr,"Z_%d^%d: %d classes, %d parity groups of %d points, start %d\n",m,d,NC,G,NV,cur);
  int best=cur; int*bord=malloc(sizeof(int)*NC); bs*bsol=malloc(sizeof(bs)*G); memcpy(bord,ord,sizeof(int)*NC); memcpy(bsol,sol,sizeof(bs)*G);
  int*so=malloc(sizeof(int)*NC); bs*ssol=malloc(sizeof(bs)*G); int*sval=malloc(sizeof(int)*G); char*touch=malloc(G);
  time_t t0=time(0); double el=0,lastdump=0; long it=0; int dirty=1;
  while(el<secs){ it++; if((it&15)==0){ el=difftime(time(0),t0); if(dirty&&el-lastdump>=30){ dump(outfn,best,bord,bsol); dirty=0; lastdump=el; } }
    double T=T0*(1-el/secs)+Tend;
    int mv=rnd()%12; int i=rnd()%NC,j=i,ec=-1; memset(touch,0,G);
    if(mv>=10){ ec=ord[i]; inE[ec]^=1; memset(touch,1,G); }
    else { if(mv<6) j=i+1; else if(mv<9) j=i+2+rnd()%5; else j=rnd()%NC; if(j>=NC||j==i) continue; if(i>j){ int t=i;i=j;j=t; }
      memcpy(so+i,ord+i,sizeof(int)*(j-i+1)); int kind=rnd()%3;
      if(j==i+1||kind==0){ int t=ord[i]; ord[i]=ord[j]; ord[j]=t; if(j==i+1){ touch[grp[ord[i]]]=touch[grp[ord[j]]]=1; } else memset(touch,1,G); }
      else { if(kind==1){ int t=ord[i]; for(int k=i;k<j;k++) ord[k]=ord[k+1]; ord[j]=t; } else { int t=ord[j]; for(int k=j;k>i;k--) ord[k]=ord[k-1]; ord[i]=t; }
        for(int k=i;k<=j;k++) touch[grp[ord[k]]]=1; }
      for(int k=i;k<=j;k++) pos[ord[k]]=k; }
    memcpy(ssol,sol,sizeof(bs)*G); memcpy(sval,gval,sizeof(int)*G);
    int v=cur; for(int g=0;g<G;g++) if(touch[g]){ v-=gval[g]; solve_group(g); v+=gval[g]; }
    if(v>=cur || exp((v-cur)/T)*18446744073709551615.0>(double)rnd()){ cur=v; if(v>best){ best=v; memcpy(bord,ord,sizeof(int)*NC); memcpy(bsol,sol,sizeof(bs)*G); dirty=1; fprintf(stderr,"  Z_%d^%d: %d (it %ld, %.0fs)\n",m,d,best,it,el); } }
    else { memcpy(sol,ssol,sizeof(bs)*G); memcpy(gval,sval,sizeof(int)*G); if(ec>=0) inE[ec]^=1; else { memcpy(ord+i,so+i,sizeof(int)*(j-i+1)); for(int k=i;k<=j;k++) pos[ord[k]]=k; } } }
  dump(outfn,best,bord,bsol); fprintf(stderr,"Z_%d^%d final %d, iterations %ld, group solves %ld, node-limit hits %ld\n",m,d,best,it,neval,nlim); printf("%d\n",best); return 0; }
