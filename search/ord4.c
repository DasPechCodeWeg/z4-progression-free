// ord4: simulated annealing on the order of parity classes of Z_4^D with STRUCTURED clique evaluation.
// For a class c the allowed differences are A_c = { e != 0 : c+e ranked below c }.  We need a large C (0 in C) with C+C inside A_c + {0}.
// Evaluation (lower bound, not exact): take a flat W inside A_c (hinted by the stabiliser of the previous clique of this class),
// drop to a sub-flat W', and solve the clique problem exactly (node-limited) in the quotient by W'.  Result C = W' + S.
// Every clique kept is explicitly valid, so the final point set is certified by construction (and re-checked by an external checker).
// usage: ord4 seconds seed T0 outfile [orderfile lowest..highest (first line skipped)]
// env: VMAX (max quotient vertices, default 72), QLIM (node limit, default 4000), TDROP (max dims dropped from hint flat, default 3)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
#ifndef D
#define D 8
#endif
#define N (1<<D)
#define NW (N>64?(N>>6):1)
typedef struct { uint64_t w[NW]; } bs;
typedef struct { int k; int b[D]; } basis;
static const uint64_t MK[6]={0x5555555555555555ULL,0x3333333333333333ULL,0x0f0f0f0f0f0f0f0fULL,0x00ff00ff00ff00ffULL,0x0000ffff0000ffffULL,0x00000000ffffffffULL};
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int bt(const bs*a,int i){ return (a->w[i>>6]>>(i&63))&1; }
static inline void bset(bs*a,int i){ a->w[i>>6]|=1ULL<<(i&63); }
static inline void bclr(bs*a,int i){ a->w[i>>6]&=~(1ULL<<(i&63)); }
static inline int bcnt(const bs*a){ int c=0; for(int i=0;i<NW;i++) c+=__builtin_popcountll(a->w[i]); return c; }
static inline int bempty(const bs*a){ for(int i=0;i<NW;i++) if(a->w[i]) return 0; return 1; }
static inline int bfirst(const bs*a){ for(int i=0;i<NW;i++) if(a->w[i]) return i*64+__builtin_ctzll(a->w[i]); return -1; }
static inline int beq(const bs*a,const bs*b){ return !memcmp(a,b,sizeof(bs)); }
static inline int bsub(const bs*a,const bs*b){ for(int i=0;i<NW;i++) if(a->w[i]&~b->w[i]) return 0; return 1; }   // a subset of b
static inline void xl(bs*o,const bs*x,int a){ bs t=*x;
  for(int i=0;i<6;i++) if(a>>i&1){ int s=1<<i; uint64_t M=MK[i]; for(int k=0;k<NW;k++) t.w[k]=((t.w[k]&M)<<s)|((t.w[k]>>s)&M); }
  int hi=a>>6; if(hi){ bs u; for(int k=0;k<NW;k++) u.w[k]=t.w[k^hi]; t=u; } *o=t; }
static inline int bas_red(const basis*B,int v){ for(int i=0;i<B->k;i++) if((v^B->b[i])<v) v^=B->b[i]; return v; }
static inline int bas_ins(basis*B,int v){ v=bas_red(B,v); if(!v) return 0; int i=B->k++; while(i>0&&B->b[i-1]<v){ B->b[i]=B->b[i-1]; i--; } B->b[i]=v; return 1; }
static void rmask(const basis*B,bs*R){ memset(R,0xff,sizeof(bs));
  for(int i=0;i<B->k;i++){ int p=31-__builtin_clz(B->b[i]); if(p<6){ for(int k=0;k<NW;k++) R->w[k]&=MK[p]; } else { for(int k=0;k<NW;k++) if((k>>(p-6))&1) R->w[k]=0; } } }
// ---- node-limited clique search on an arbitrary vertex set ----
static bs qadj[N]; static int qbest; static bs qbestset,qcur; static long qnodes,qlimit=4000;
static void qexpand(bs P,int size){
  if(qnodes>qlimit) return; qnodes++;
  short order[N],col[N]; int m=0; bs U=P; int c=0;
  while(!bempty(&U)){ c++; bs Q=U;
    while(!bempty(&Q)){ int v=bfirst(&Q); bclr(&Q,v); bclr(&U,v); for(int k=0;k<NW;k++) Q.w[k]&=~qadj[v].w[k]; order[m]=v; col[m]=c; m++; } }
  for(int i=m-1;i>=0;i--){
    if(size+col[i]<=qbest) return;
    int v=order[i]; bs Nn; for(int k=0;k<NW;k++) Nn.w[k]=P.w[k]&qadj[v].w[k];
    bset(&qcur,v);
    if(size+1>qbest){ qbest=size+1; qbestset=qcur; }
    if(!bempty(&Nn)) qexpand(Nn,size+1);
    bclr(&qcur,v); bclr(&P,v); } }
static int VMAX=72, TDROP=3, HSAMP=12;
static long n_eval=0,n_hit=0,n_lim=0;
static inline void tflat(const bs*Abar,const int*b,int k,bs*T){ *T=*Abar; for(int i=0;i<k;i++){ bs X; xl(&X,T,b[i]); for(int q=0;q<NW;q++) T->w[q]&=X.w[q]; } }
// Abar: allowed differences plus bit 0.  hint: basis of a (possibly no longer valid) flat.  Output clique (bitset incl 0) and its stabiliser basis.
static int eval(const bs*Abar,const basis*hint,bs*clique,basis*stab){
  n_eval++;
  int cb[D]; int k=0; bs T=*Abar; basis W; W.k=0;
  int hb[D]; int hk=hint->k; for(int i=0;i<hk;i++) hb[i]=hint->b[i];
  for(int t=0;t<2*hk;t++){ int i=rnd()%hk,j=rnd()%hk; if(i!=j){ if(rnd()&1) hb[i]^=hb[j]; else { int x=hb[i]; hb[i]=hb[j]; hb[j]=x; } } }
  for(int i=0;i<hk;i++){ int v=hb[i]; if(!bt(&T,v)) continue; if(!bas_ins(&W,v)) continue; cb[k++]=v; bs X; xl(&X,&T,v); for(int q=0;q<NW;q++) T.w[q]&=X.w[q]; }
  // up phase: greedy extension while the quotient is too large
  while(k<D){ int cnt=bcnt(&T)>>k; if(cnt-1<=VMAX) break;
    int bestg=-1,bestc=-1; bs bestT;
    for(int t=0;t<10;t++){ int r=rnd()%N,g=-1; for(int s=0;s<N;s++){ int x=(r+s)&(N-1); if(bt(&T,x)&&bas_red(&W,x)){ g=x; break; } } if(g<0) break;
      bs X,T2; xl(&X,&T,g); for(int q=0;q<NW;q++) T2.w[q]=T.w[q]&X.w[q]; int c2=bcnt(&T2); if(c2>bestc){ bestc=c2; bestg=g; bestT=T2; } }
    if(bestg<0) break; bas_ins(&W,bestg); cb[k++]=bestg; T=bestT; }
  // the top flat as a set (known clique)
  int ktop=k; bs Ws; memset(&Ws,0,sizeof Ws); bset(&Ws,0); for(int i=0;i<k;i++){ bs X; xl(&X,&Ws,cb[i]); for(int q=0;q<NW;q++) Ws.w[q]|=X.w[q]; }
  // guided descent: repeatedly pass to the hyperplane of the current flat with the largest quotient that is still feasible
  for(int t=0;t<TDROP && k>0;t++){
    int nf=(1<<k)-1; int bestphi=0,bestc=-1; bs bestT; int nb[D];
    int ns = nf<=HSAMP? nf : HSAMP; int off=rnd()%nf;
    for(int s=0;s<ns;s++){ int phi = nf<=HSAMP? 1+(s+off)%nf : 1+(int)(rnd()%nf);
      int p=__builtin_ctz(phi); int m=0; for(int i=0;i<k;i++) if(i!=p) nb[m++]= (phi>>i&1)? cb[i]^cb[p] : cb[i];
      bs Th; tflat(Abar,nb,k-1,&Th); int cnt=bcnt(&Th)>>(k-1); if(cnt-1>VMAX) continue;
      if(cnt>bestc || (cnt==bestc && (rnd()&1))){ bestc=cnt; bestphi=phi; bestT=Th; } }
    if(!bestphi) break;
    int p=__builtin_ctz(bestphi); int m=0; for(int i=0;i<k;i++) if(i!=p) nb[m++]= (bestphi>>i&1)? cb[i]^cb[p] : cb[i];
    k--; for(int i=0;i<k;i++) cb[i]=nb[i]; T=bestT; }
  basis Wj; Wj.k=0; for(int i=0;i<k;i++) bas_ins(&Wj,cb[i]);
  bs R; rmask(&Wj,&R); bs Aq,V; for(int q=0;q<NW;q++){ Aq.w[q]=T.w[q]&R.w[q]; } V=Aq; bclr(&V,0);
  bs S; for(int q=0;q<NW;q++) S.w[q]=Ws.w[q]&R.w[q];
  qbest=1<<(ktop-k); qbestset=S;
  if(bcnt(&V)>=qbest){
    { bs TT=V; while(!bempty(&TT)){ int v=bfirst(&TT); bclr(&TT,v); bs X; xl(&X,&Aq,v); for(int q=0;q<NW;q++) qadj[v].w[q]=X.w[q]&V.w[q]; bclr(&qadj[v],v); } }
    memset(&qcur,0,sizeof qcur); bset(&qcur,0); qnodes=0; qexpand(V,1); if(qnodes>qlimit) n_lim++; S=qbestset; }
  // stabiliser of S within the quotient, then full clique
  *stab=Wj; { bs TT=S; bclr(&TT,0); while(!bempty(&TT)){ int v=bfirst(&TT); bclr(&TT,v); bs X; xl(&X,&S,v); if(beq(&X,&S)) bas_ins(stab,v); } }
  bs C=S; for(int i=0;i<k;i++){ bs X; xl(&X,&C,cb[i]); for(int q=0;q<NW;q++) C.w[q]|=X.w[q]; }
  *clique=C; return bcnt(&C); }
static int is_clique(const bs*C,const bs*Abar){ bs T=*C; while(!bempty(&T)){ int v=bfirst(&T); bclr(&T,v); bs X; xl(&X,C,v); if(!bsub(&X,Abar)) return 0; } return 1; }
// ---- cache ----
#ifndef HBITS
#define HBITS 20
#endif
#define HS (1<<HBITS)
typedef struct { bs key; bs cl; basis st; int val; } ent;
static ent *H;
static inline uint64_t hsh(const bs*A){ uint64_t h=0x9E3779B97F4A7C15ULL; for(int i=0;i<NW;i++){ h^=A->w[i]; h*=0xC2B2AE3D27D4EB4FULL; h^=h>>31; } return h; }
// ---- state ----
static int rk[N],ord[N],wt[N]; static bs cl[N]; static basis st[N];
static void mkA(int p,bs*A){ memset(A,0,sizeof(bs)); bset(A,0); int r=rk[p]; for(int e=1;e<N;e++) if(rk[p^e]<r) bset(A,e); }
static int NTRY=3;
static void reweigh(int p){ bs A; mkA(p,&A);
  uint64_t h=hsh(&A); ent*E=0; for(int t=0;t<4;t++){ ent*F=&H[(h+t)&(HS-1)]; if(F->val&&beq(&F->key,&A)){ E=F; break; } }
  int oldok = wt[p]>0 && is_clique(&cl[p],&A);
  if(E && (rnd()&31)){ n_hit++; if(oldok && wt[p]>E->val){ E->val=wt[p]; E->cl=cl[p]; E->st=st[p]; } else { wt[p]=E->val; cl[p]=E->cl; st[p]=E->st; } return; }
  bs C,C2; basis S,S2; const basis*hint = E? &E->st : &st[p]; int v=eval(&A,hint,&C,&S);
  if(!oldok) for(int t=1;t<NTRY;t++){ int v2=eval(&A,(t&1)?&S:hint,&C2,&S2); if(v2>v){ v=v2; C=C2; S=S2; } }
  if(E && E->val>v){ v=E->val; C=E->cl; S=E->st; }
  if(oldok && wt[p]>=v){ v=wt[p]; C=cl[p]; S=st[p]; }
  wt[p]=v; cl[p]=C; st[p]=S;
  if(!E){ E=&H[h&(HS-1)]; for(int t=0;t<4;t++){ ent*F=&H[(h+t)&(HS-1)]; if(!F->val){ E=F; break; } } E->key=A; }
  E->val=v; E->cl=C; E->st=S; }
// deep re-evaluation of every class for the current order (R randomised restarts each); returns the new total
static long sweep(int R){ long tot=0; basis empty; empty.k=0;
  for(int p=0;p<N;p++){ bs A; mkA(p,&A); if(!(wt[p]>0 && is_clique(&cl[p],&A))) wt[p]=0;
    for(int r=0;r<R;r++){ bs C; basis S; int v=eval(&A,(r%3==2||wt[p]==0)?&empty:&st[p],&C,&S); if(v>wt[p]){ wt[p]=v; cl[p]=C; st[p]=S; } }
    tot+=wt[p]; } return tot; }
static void dump(const char*fn,long total,const int*o,const int*w,const bs*c){ FILE*f=fopen(fn,"w"); if(!f) return; fprintf(f,"%d %ld\n",D,total);
  for(int i=0;i<N;i++) fprintf(f,"%d ",o[i]); fprintf(f,"\n");
  for(int i=0;i<N;i++){ int p=o[i]; fprintf(f,"%d %d:",p,w[p]); for(int u=0;u<N;u++) if(bt(&c[p],u)) fprintf(f," %d",u); fprintf(f,"\n"); } fclose(f); }
int main(int argc,char**argv){
  double secs=atof(argv[1]); rs=strtoull(argv[2],0,10)*0x9E3779B97F4A7C15ULL+7; double T0=atof(argv[3]); const char*outfn=argv[4];
  if(getenv("VMAX")) VMAX=atoi(getenv("VMAX")); if(getenv("QLIM")) qlimit=atol(getenv("QLIM")); if(getenv("TDROP")) TDROP=atoi(getenv("TDROP"));
  double Tend=0.05; if(getenv("TEND")) Tend=atof(getenv("TEND"));
  H=calloc(HS,sizeof(ent)); if(!H) return 9;
  int have_sol=0;
  if(argc>5){ FILE*f=fopen(argv[5],"r"); if(!f) return 3; char buf[256]; if(!fgets(buf,256,f)) return 3; for(int i=0;i<N;i++) if(fscanf(f,"%d",&ord[i])!=1) return 2;
    // optional: per-class cliques "c size: u u u ..." (a full solution file written by dump)
    for(int i=0;i<N;i++){ int c,w; if(fscanf(f,"%d %d:",&c,&w)!=2) break; memset(&cl[c],0,sizeof(bs)); for(int k=0;k<w;k++){ int u; if(fscanf(f,"%d",&u)!=1) return 2; bset(&cl[c],u); } wt[c]=w; if(i==N-1) have_sol=1; }
    fclose(f); }
  else { int k=0; for(int w=D;w>=0;w--) for(int p=0;p<N;p++) if(__builtin_popcount(p)==w) ord[k++]=p; }
  for(int i=0;i<N;i++){ rk[ord[i]]=i; st[i].k=0; if(!have_sol) wt[i]=0; }
  if(have_sol) for(int p=0;p<N;p++){ // normalise each clique to contain 0 and compute its stabiliser as hint
    int u0=bfirst(&cl[p]); if(u0<0){ wt[p]=0; continue; } bs X; xl(&X,&cl[p],u0); cl[p]=X;
    bs TT=cl[p]; bclr(&TT,0); while(!bempty(&TT)){ int v=bfirst(&TT); bclr(&TT,v); xl(&X,&cl[p],v); if(beq(&X,&cl[p])) bas_ins(&st[p],v); } }
  int SWR=4; double SWT=15; if(getenv("SWR")) SWR=atoi(getenv("SWR")); if(getenv("SWT")) SWT=atof(getenv("SWT")); if(getenv("NTRY")) NTRY=atoi(getenv("NTRY")); if(getenv("HSAMP")) HSAMP=atoi(getenv("HSAMP"));
  int FAR=1; if(getenv("FAR")) FAR=atoi(getenv("FAR"));
  long cur=sweep(40);
  fprintf(stderr,"D=%d initial total %ld\n",D,cur);
  long bst=cur; static int bord[N],bw[N]; static bs bcl[N]; memcpy(bord,ord,sizeof ord); memcpy(bw,wt,sizeof wt); memcpy(bcl,cl,sizeof cl);
  time_t t0=time(0); long it=0; double el=0, lastdump=-100, lastsweep=0; int dirty=1;
  static int so[N],sw[N]; static bs sc[N]; static basis ss[N];
  while(el<secs){
    it++; if((it&63)==0){ el=difftime(time(0),t0);
      if(el-lastsweep>=SWT){ lastsweep=el; long c2=sweep(SWR); if(c2>cur){ cur=c2; if(cur>bst){ bst=cur; memcpy(bord,ord,sizeof ord); memcpy(bw,wt,sizeof wt); memcpy(bcl,cl,sizeof cl); dirty=1; fprintf(stderr,"  D=%d total %ld (sweep, %.0fs)\n",D,bst,el); } } } if(dirty && el-lastdump>=20){ dump(outfn,bst,bord,bw,bcl); lastdump=el; dirty=0; } }
    double T=T0*(1-el/secs)+Tend;
    int i=rnd()%N,j; int mv=rnd()%20;
    if(mv<10) j=i+1; else if(mv<20-FAR) j=i+2+rnd()%7; else j=rnd()%N;
    if(j>=N||i==j) continue; if(i>j){ int t=i;i=j;j=t; }
    int len=j-i+1;
    for(int k=0;k<len;k++){ int p=ord[i+k]; so[k]=p; sw[k]=wt[p]; sc[k]=cl[p]; ss[k]=st[p]; }
    int kind=rnd()%3;
    if(len==2||kind==0){ int t=ord[i]; ord[i]=ord[j]; ord[j]=t; }
    else if(kind==1){ int t=ord[i]; for(int k=i;k<j;k++) ord[k]=ord[k+1]; ord[j]=t; }
    else { int t=ord[j]; for(int k=j;k>i;k--) ord[k]=ord[k-1]; ord[i]=t; }
    for(int k=i;k<=j;k++) rk[ord[k]]=k;
    long v=cur; for(int k=0;k<len;k++){ int p=so[k]; v-=wt[p]; reweigh(p); v+=wt[p]; }
    if(v>=cur || exp((v-cur)/T)*18446744073709551615.0>(double)rnd()){ cur=v;
      if(v>bst){ bst=v; memcpy(bord,ord,sizeof ord); memcpy(bw,wt,sizeof wt); memcpy(bcl,cl,sizeof cl); dirty=1; fprintf(stderr,"  D=%d total %ld (it %ld, %.0fs)\n",D,bst,it,el); } }
    else { for(int k=0;k<len;k++){ int p=so[k]; ord[i+k]=p; rk[p]=i+k; wt[p]=sw[k]; cl[p]=sc[k]; st[p]=ss[k]; } } }
  dump(outfn,bst,bord,bw,bcl);
  fprintf(stderr,"final %ld; iterations %ld, evals %ld, cache hits %ld, node-limit hits %ld\n",bst,it,n_eval,n_hit,n_lim); printf("%ld\n",bst); return 0; }
