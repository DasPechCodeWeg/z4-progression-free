// Exact maximum size of a non-mid-point reducible set in Z_8^D (D<=2) by memoised search over class orders.
// Classes (p,a) = x mod 4, points (p,a,u) = p + 2a + 4u.  Classes are placed from the top; every placed class is non-empty.
// State: for every class either "placed" or its set U of still-allowed u.  Placing class mu with a set C (a clique for the
// internal condition) forbids, for every unplaced class rho of the same parity, the u for which some v in C sends the pair to a
// target class that is already placed (placed = above mu and non-empty).  Targets that are unplaced are below mu, which is allowed.
// G(state) = max over (mu, C) of |C| + G(next state); unplaced classes left at the end are empty.
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <vector>
#ifndef D
#define D 2
#endif
#define Q (1<<D)
#define NC (Q*Q)
typedef unsigned __int128 u128;
struct St { uint8_t U[NC]; };   // 0xFF = placed, else mask of allowed u (Q bits)
struct H { size_t operator()(const u128&k) const { return (size_t)(k*0x9E3779B97F4A7C15ULL ^ (uint64_t)(k>>64)*0xC2B2AE3D27D4EB4FULL); } };
static std::unordered_map<u128,int,H> memo;
static inline u128 key(const St&s){ u128 k=0; for(int i=0;i<NC;i++) k=(k<<5)|(s.U[i]==0xFF?16+15: s.U[i]); return k; }   // 5 bits per class (Q<=4)
static long nodes=0;
static int G(const St&s){
  u128 k=key(s); auto it=memo.find(k); if(it!=memo.end()) return it->second;
  nodes++;
  int best=0;
  for(int mu=0;mu<NC;mu++){ if(s.U[mu]==0xFF||s.U[mu]==0) continue; int p=mu&(Q-1),a=mu>>D;
    // internal: allowed differences e: class (p,a^e) unplaced
    unsigned A=0; for(int e=1;e<Q;e++) if(s.U[p|((a^e)<<D)]!=0xFF) A|=1u<<e;
    for(unsigned C=1;C<(1u<<Q);C++){ if(C&~s.U[mu]) continue; bool ok=true;
      for(int u=0;u<Q&&ok;u++) if(C>>u&1) for(int v=u+1;v<Q;v++) if((C>>v&1)&&!(A>>(u^v)&1)){ ok=false; break; }
      if(!ok) continue;
      St t=s; t.U[mu]=0xFF;
      for(int b=0;b<Q;b++){ if(b==a) continue; int rho=p|(b<<D); if(t.U[rho]==0xFF) continue;
        int q=p^a^b, m=(p&a)|(p&b)|(a&b); unsigned keep=0;
        for(int u=0;u<Q;u++){ if(!(t.U[rho]>>u&1)) continue; bool good=true;
          for(int v=0;v<Q;v++) if(C>>v&1){ int tc=q|((m^u^v)<<D); if(s.U[tc]==0xFF){ good=false; break; } }   // target placed before mu: above and non-empty
          if(good) keep|=1u<<u; }
        t.U[rho]=keep; }
      int val=__builtin_popcount(C)+G(t); if(val>best) best=val; } }
  memo.emplace(k,best); return best; }
int main(){ St s; for(int i=0;i<NC;i++) s.U[i]=Q==4?15:(1<<Q)-1;
  // symmetry: translations act transitively on classes, so the top class may be fixed to class 0 (and the result is the same)
  int g=G(s); printf("Z_8^%d: exact maximum = %d   (states %zu)\n",D,g,memo.size()); return 0; }
