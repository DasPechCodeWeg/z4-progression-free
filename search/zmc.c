// zmc: class-level search for non-mid-point reducible sets in Z_m^d, m divisible by 4, d<=5.
// h=m/4.  Point x = c + 2h*u with class c in [0,2h)^d (= x mod m/2) and u in F_2^d.  2y=2y' iff y,y' are in the same class, so all
// points of a class are mid-points of the same pairs.  For x=(mu,u), z=(nu,v) with mu=nu mod 2 the mid-points are exactly the points
// of the class base(mu,nu) toggled by u^v, where base_i=(mu_i+nu_i)/2 mod 2h and toggling coordinate i adds h mod 2h.
// Reducible  <=>  some order on the classes makes every such target class empty or strictly below the higher of the two classes.
// Decoder: given an order (top first) and a mask per class, choose the sets greedily from the top (allowed u = compatible with all
// higher classes and inside the mask; then a maximum clique for the internal condition, ties broken by per-class weights).
// Order, masks and weights are annealed.  Every solution is reachable (take masks = its sets).
// usage: zmc m d seconds seed T0 outfile [initfile from a previous outfile]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static const uint32_t MK[5]={0x55555555u,0x33333333u,0x0f0f0f0fu,0x00ff00ffu,0x0000ffffu};
static int m,d,h,Q,NC,NL;      // Q=2^d, NL=h^d lambda-classes, NC=NL*Q classes; class id = lam*Q + t
static inline uint32_t xl(uint32_t x,int a){ for(int i=0;i<d;i++) if(a>>i&1){ int s=1<<i; x=((x&MK[i])<<s)|((x>>s)&MK[i]); } return x; }
static int *ord,*pos; static uint32_t *C,*MSK,FULL; static unsigned char *wgt;
static int *sp_cnt,*sp_list,*sp_base;   // for each class: same-parity classes nu (nu != mu) and base target class id of the pair
static int SPMAX;
static uint32_t cadj[32]; static int cbest_sz,cbest_sc; static uint32_t cbest; static const unsigned char*cw;
static void cl_rec(uint32_t cur,uint32_t cand,int sz,int sc){
  if(sz>cbest_sz||(sz==cbest_sz&&sc>cbest_sc)){ cbest_sz=sz; cbest_sc=sc; cbest=cur; }
  while(cand){ if(sz+__builtin_popcount(cand)<cbest_sz) return; int v=__builtin_ctz(cand); cand&=cand-1; cl_rec(cur|1u<<v,cand&cadj[v],sz+1,sc+cw[v]); } }
static int decode(int from){
  for(int ps=from;ps<NC;ps++){ int mu=ord[ps]; uint32_t U=MSK[mu];
    const int*sl=sp_list+(size_t)mu*SPMAX,*sb=sp_base+(size_t)mu*SPMAX; int sc=sp_cnt[mu];
    for(int k=0;k<sc&&U;k++){ int nu=sl[k]; int pn=pos[nu]; if(pn>ps||!C[nu]) continue;
      int base=sb[k]; int bl=base&~(Q-1), bt=base&(Q-1); uint32_t L=0;
      for(int t=0;t<Q;t++){ int tc=bl|t; if(pos[tc]>pn||!C[tc]) L|=1u<<t; }        // below nu, or already decoded and empty
      if(L==FULL) continue;
      uint32_t cv=C[nu]; while(cv){ int v=__builtin_ctz(cv); cv&=cv-1; U&=xl(L,bt^v); } }
    if(!U){ C[mu]=0; continue; }
    int ml=mu&~(Q-1), mt=mu&(Q-1);
    uint32_t A=0; for(int e=1;e<Q;e++){ int tc=ml|(mt^e); if(pos[tc]>ps||!C[tc]) A|=1u<<e; }
    uint32_t T=U; while(T){ int u=__builtin_ctz(T); T&=T-1; cadj[u]=xl(A,u)&U; }
    cbest_sz=0; cbest_sc=-1; cbest=0; cw=wgt+(size_t)mu*Q; cl_rec(0,U,0,0); C[mu]=cbest; }
  int tot=0; for(int i=0;i<NC;i++) tot+=__builtin_popcount(C[i]); return tot; }
static void coords(int id,int*c){ int t=id&(Q-1),lam=id/Q; for(int i=0;i<d;i++){ c[i]=lam%h + h*((t>>i)&1); lam/=h; } }
static int idof(const int*c){ int lam=0,t=0; for(int i=d-1;i>=0;i--){ lam=lam*h+c[i]%h; } for(int i=0;i<d;i++) if(c[i]>=h) t|=1<<i; return lam*Q+t; }
static void dump(const char*fn,int total,const int*o,const uint32_t*c){ FILE*f=fopen(fn,"w"); if(!f) return; fprintf(f,"%d %d %d\n",m,d,total);
  for(int i=0;i<NC;i++){ int mu=o[i]; int cc[8]; coords(mu,cc); fprintf(f,"%d %d:",mu,__builtin_popcount(c[mu]));
    for(int u=0;u<Q;u++) if(c[mu]>>u&1){ fprintf(f," "); for(int k=0;k<d;k++) fprintf(f,"%s%d",k?",":"",cc[k]+2*h*((u>>k)&1)); } fprintf(f,"\n"); } fclose(f); }
int main(int argc,char**argv){
  m=atoi(argv[1]); d=atoi(argv[2]); double secs=atof(argv[3]); rs=strtoull(argv[4],0,10)*0x9E3779B97F4A7C15ULL+99; double T0=atof(argv[5]); const char*outfn=argv[6];
  if(m%4||d>5) return 1; h=m/4; Q=1<<d; NL=1; for(int i=0;i<d;i++) NL*=h; NC=NL*Q;
  double Tend=0.03; if(getenv("TEND")) Tend=atof(getenv("TEND"));
  FULL = Q==32? 0xffffffffu : (1u<<Q)-1;
  ord=malloc(sizeof(int)*NC); pos=malloc(sizeof(int)*NC); C=calloc(NC,4); MSK=malloc(4*NC); wgt=malloc((size_t)NC*Q);
  // same-parity tables
  SPMAX=0; { int c0[8]; for(int nu=0;nu<NC;nu++){ coords(nu,c0); int ok=1; for(int i=0;i<d;i++) if(c0[i]&1) ok=0; SPMAX+=ok; } }
  sp_cnt=calloc(NC,sizeof(int)); sp_list=malloc(sizeof(int)*(size_t)NC*SPMAX); sp_base=malloc(sizeof(int)*(size_t)NC*SPMAX);
  for(int mu=0;mu<NC;mu++){ int a[8],b[8],g[8]; coords(mu,a);
    for(int nu=0;nu<NC;nu++){ if(nu==mu) continue; coords(nu,b); int ok=1; for(int i=0;i<d;i++) if((a[i]^b[i])&1) ok=0; if(!ok) continue;
      for(int i=0;i<d;i++) g[i]=((a[i]+b[i])/2)%(2*h); int k=sp_cnt[mu]++; sp_list[(size_t)mu*SPMAX+k]=nu; sp_base[(size_t)mu*SPMAX+k]=idof(g); } }
  for(int i=0;i<NC;i++) ord[i]=i;
  for(int i=NC-1;i>0;i--){ int j=rnd()%(i+1); int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
  for(int i=0;i<NC;i++){ MSK[i]=FULL; for(int u=0;u<Q;u++) wgt[(size_t)i*Q+u]=rnd()&7; }
  if(argc>7){ FILE*f=fopen(argv[7],"r"); if(!f) return 3; char line[4096]; int k=0; char*seen=calloc(NC,1); int*tmp=malloc(sizeof(int)*NC);
    if(!fgets(line,sizeof line,f)) return 3;
    while(fgets(line,sizeof line,f)){ int id,w; if(sscanf(line,"%d %d:",&id,&w)!=2||id<0||id>=NC||seen[id]) continue; seen[id]=1; tmp[k++]=id;
      // mask = stored set
      uint32_t M=0; char*p=strchr(line,':')+1; int cc[8]; coords(id,cc);
      while(*p){ while(*p==' ') p++; if(*p<'0'||*p>'9') break; int u=0; for(int c=0;c<d;c++){ int v=strtol(p,&p,10); if(*p==',') p++; if(v>=2*h) u|=1<<c; } M|=1u<<u; }
      MSK[id]= M? M : FULL; }
    for(int i=0;i<NC;i++) if(!seen[ord[i]]) tmp[k++]=ord[i]; memcpy(ord,tmp,sizeof(int)*NC); fclose(f); }
  for(int i=0;i<NC;i++) pos[ord[i]]=i;
  int cur=decode(0); cur=decode(0);
  fprintf(stderr,"Z_%d^%d: %d classes, start %d\n",m,d,NC,cur);
  int best=cur; int*bord=malloc(sizeof(int)*NC); uint32_t*bC=malloc(4*NC); memcpy(bord,ord,sizeof(int)*NC); memcpy(bC,C,4*NC);
  int*so=malloc(sizeof(int)*NC); uint32_t*sC=malloc(4*NC); unsigned char swg[32];
  time_t t0=time(0); double el=0,lastdump=0; long it=0; int dirty=0;
  while(el<secs){ it++; if((it&63)==0){ el=difftime(time(0),t0); if(dirty&&el-lastdump>=30){ dump(outfn,best,bord,bC); dirty=0; lastdump=el; } }
    double T=T0*(1-el/secs)+Tend;
    int mv=rnd()%12; int i=rnd()%NC,j=i,wc=-1; uint32_t smask=0;
    if(mv==0||mv>=10){ wc=ord[i]; if(mv>=10 && !C[wc] && (rnd()&3)) continue; smask=MSK[wc]; memcpy(swg,wgt+(size_t)wc*Q,Q);
      if(mv==0) for(int u=0;u<Q;u++) wgt[(size_t)wc*Q+u]=rnd()&7;
      else if(MSK[wc]!=FULL && (rnd()&1)) MSK[wc]=FULL; else MSK[wc]^=1u<<(rnd()%Q); }
    else { if(mv<5) j=i+1; else if(mv<9) j=i+2+rnd()%6; else j=rnd()%NC; if(j>=NC||j==i) continue; if(i>j){ int t=i;i=j;j=t; }
      memcpy(so+i,ord+i,sizeof(int)*(j-i+1)); int kind=rnd()%3;
      if(j==i+1||kind==0){ int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
      else if(kind==1){ int t=ord[i]; for(int k=i;k<j;k++) ord[k]=ord[k+1]; ord[j]=t; }
      else { int t=ord[j]; for(int k=j;k>i;k--) ord[k]=ord[k-1]; ord[i]=t; }
      for(int k=i;k<=j;k++) pos[ord[k]]=k; }
    memcpy(sC+i,C+i,0); memcpy(sC,C,4*(size_t)NC);
    int v=decode(i);
    if(v>=cur || exp((v-cur)/T)*18446744073709551615.0>(double)rnd()){ cur=v; if(v>best){ best=v; memcpy(bord,ord,sizeof(int)*NC); memcpy(bC,C,4*NC); dirty=1; fprintf(stderr,"  Z_%d^%d: %d (it %ld, %.0fs)\n",m,d,best,it,el); } }
    else { memcpy(C,sC,4*(size_t)NC); if(wc>=0){ memcpy(wgt+(size_t)wc*Q,swg,Q); MSK[wc]=smask; } else { memcpy(ord+i,so+i,sizeof(int)*(j-i+1)); for(int k=i;k<=j;k++) pos[ord[k]]=k; } } }
  dump(outfn,best,bord,bC); fprintf(stderr,"Z_%d^%d final %d, iterations %ld\n",m,d,best,it); printf("%d\n",best); return 0; }
