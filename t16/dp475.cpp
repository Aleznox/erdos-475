// DP por subconjuntos para Erdős #475 (motor propio hito10).
// E_mask(u_1..u_R), R=K-|mask|: D_mask = prod_t(u_t-S_mask) * E_mask,
// D_mask = sum_{ordenes de mask} sign * internal * prod_t prod_a(u_t-y_a).
// Transicion (ultimo hueco d, oldmask -> mask):
//   E_mask += sign_append(d) * prod_t(u_t-S_old) * E_old(u_1..u_{R}, S_mask)
// Base e-monomial prod_j e_j^{a_j}, sum a_j <= |mask|-1
// (grado por variable de E_mask <= |mask|-1).
// Uso: dp475 K MODIDX   (MODIDX 0 = 2^64 overflow; 1..6 primos 2^64-c)
#include <bits/stdc++.h>
using namespace std;
using u64 = uint64_t;
using u128 = unsigned __int128;

static const u64 PRIMES[8] = {
  18446744073709551557ULL, 18446744073709551533ULL,
  18446744073709551521ULL, 18446744073709551437ULL,
  18446744073709551427ULL, 18446744073709551359ULL,
  18446744073709551337ULL, 18446744073709551293ULL};
static const u64 CSUB[8] = {59,83,95,179,189,257,279,323};

template<int MODE> // MODE=0 overflow 2^64; MODE=1..5 prime index MODE-1
struct Mod {
  static inline u64 mul(u64 a, u64 b){
    if (MODE==0) return a*b;
    const u64 p = PRIMES[MODE-1]; const u64 c = CSUB[MODE-1];
    u128 x = (u128)a*b;
    u64 hi=(u64)(x>>64), lo=(u64)x;
    u128 y=(u128)hi*c+lo;
    u64 hi2=(u64)(y>>64), lo2=(u64)y;
    u128 w=(u128)hi2*c+lo2;
    u64 r=(u64)w;
    if (w>>64) r+=c;
    if (r>=p) r-=p;
    return r;
  }
  static inline u64 add(u64 a, u64 b){
    if (MODE==0) return a+b;
    u64 s=a+b; if (s<a || s>=PRIMES[MODE-1]) s-=PRIMES[MODE-1]; return s;
  }
  static inline u64 sub(u64 a, u64 b){
    if (MODE==0) return a-b;
    return a>=b ? a-b : a+PRIMES[MODE-1]-b;
  }
  static inline u64 from_int(long long v){
    if (MODE==0) return (u64)v;
    u64 p=PRIMES[MODE-1];
    long long r=v%(long long)1000000007LL; (void)r;
    if (v>=0) return (u64)v % p;
    u64 a=(u64)(-v)%p; return a? p-a:0;
  }
  static u64 powmod(u64 a, long long e){
    u64 r=from_int(1);
    while(e){ if(e&1) r=mul(r,a); a=mul(a,a); e>>=1; }
    return r;
  }
};
// modular inverse for prime modes via extended Eucldiean with __int128 (p<2^64, a<p)
static u64 modinv_prime(u64 a, u64 p){
  // Fermat with binary exponent p-2 using mulmod generic
  auto mul=[&](u64 x,u64 y){
    u128 v=(u128)x*y; return (u64)(v%p);
  };
  u64 r=1%p, base=a%p; u64 e=p-2;
  while(e){ if(e&1) r=mul(r,base); base=mul(base,base); e>>=1; }
  return r;
}

struct Basis {
  int R, maxsum;
  vector<vector<int>> exps; // each length R
  unordered_map<u64,int> index;
  static u64 key(const vector<int>& e){
    u64 k=0; for(size_t i=0;i<e.size();i++) k |= (u64)(e[i]&15)<<(4*i); return k;
  }
};
static Basis make_basis(int R,int maxsum){
  Basis b; b.R=R; b.maxsum=maxsum;
  vector<int> cur(R,0);
  function<void(int,int,int)> rec=[&](int i,int rem,int deg){
    if(i==R){
      (void)deg;
      b.index[Basis::key(cur)]=(int)b.exps.size();
      b.exps.push_back(cur);
      return;
    }
    for(int a=0;a<=rem;a++){
      cur[i]=a;
      rec(i+1,rem-a,deg+(i+1)*a);
    }
    cur[i]=0;
  };
  rec(0,maxsum,0);
  return b;
}

struct SweepEntry{int src,tgt; int binom; int power;};
struct MultEntry{int src,tgt; int j;};

template<int MODE>
int run(int K){
  using M=Mod<MODE>;
  vector<int> gaps;
  for(int d=1;d<K;d++) gaps.push_back(d);
  int G=(int)gaps.size(); // K-1
  // masks by size: bitmask over gaps index
  vector<vector<int>> masks_by_size(G+1);
  for(int mask=0;mask<(1<<G);mask++) masks_by_size[__builtin_popcount(mask)].push_back(mask);
  auto mask_sum=[&](int mask){int s=0; for(int i=0;i<G;i++) if(mask>>i&1) s+=gaps[i]; return s;};
  // level m=1
  int m=1;
  Basis basis_cur = make_basis(K-m, m-1);
  vector<int> cur_masks = masks_by_size[m];
  unordered_map<int,int> cur_pos;
  for(int i=0;i<(int)cur_masks.size();i++) cur_pos[cur_masks[i]]=i;
  vector<vector<u64>> dp(cur_masks.size(), vector<u64>(basis_cur.exps.size(),0));
  for(auto &v:dp) v[basis_cur.index[Basis::key(vector<int>(K-m,0))]]=M::from_int(1);
  // save level m=K-2 (mask size K-2, R=2) for coef_second
  vector<vector<u64>> dp_second; vector<int> masks_second; Basis basis_second;
  auto save_second=[&](){
    if(m==K-2){ dp_second=dp; masks_second=cur_masks; basis_second=basis_cur; }
  };
  save_second();
  for(m=2;m<=K-1;m++){
    int Rold=K-(m-1), Rnew=K-m;
    Basis basis_old=basis_cur;
    Basis basis_full=make_basis(Rnew,m-1);
    Basis basis_new=basis_full;
    // sweep entries per j
    vector<vector<SweepEntry>> sweeps(Rold+1);
    for(int j=1;j<=Rold;j++){
      for(int idx=0;idx<(int)basis_old.exps.size();idx++){
        auto e=basis_old.exps[idx];
        int aj=e[j-1];
        int tmin = (j==Rold? aj:0); // wait: j==Rold only t=0
        if(j==Rold) tmin=0;
        int tmax = (j==Rold?0:aj);
        for(int t=tmin;t<=tmax;t++){
          vector<int> ne=e; ne[j-1]=t;
          if(j>1) ne[j-2]+=aj-t;
          auto it=basis_old.index.find(Basis::key(ne));
          if(it==basis_old.index.end()){ fprintf(stderr,"sweep target missing m=%d j=%d\n",m,j); return 1; }
          int binom=1; for(int i=1;i<=aj-t;i++) binom=binom*(t+i)/i; // C(aj,aj-t)
          sweeps[j].push_back({idx,it->second,binom,aj-t});
        }
      }
    }
    // multiply entries
    vector<MultEntry> mult;
    for(int idx=0;idx<(int)basis_old.exps.size();idx++){
      auto e=basis_old.exps[idx];
      if(e[Rold-1]!=0) continue;
      vector<int> base(e.begin(),e.begin()+Rnew);
      for(int j=0;j<=Rnew;j++){
        vector<int> ne=base;
        if(j>=1) ne[j-1]+=1;
        auto it=basis_full.index.find(Basis::key(ne));
        if(it==basis_full.index.end()){ fprintf(stderr,"mult target missing m=%d\n",m); return 1; }
        mult.push_back({idx,it->second,j});
      }
    }
    // factor tables: sweep factors per w (0..200), mult factors per Sold
    int WMAX=220;
    vector<vector<vector<u64>>> sweep_factors(WMAX+1);
    for(int w=0;w<=WMAX;w++){
      sweep_factors[w].resize(Rold+1);
      u64 wp[20]; wp[0]=M::from_int(1); for(int i=1;i<20;i++) wp[i]=M::mul(wp[i-1],M::from_int(w));
      for(int j=1;j<=Rold;j++){
        sweep_factors[w][j].resize(sweeps[j].size());
        for(size_t i=0;i<sweeps[j].size();i++)
          sweep_factors[w][j][i]=M::mul(M::from_int(sweeps[j][i].binom), wp[sweeps[j][i].power]);
      }
    }
    vector<vector<u64>> mult_factors(WMAX+1, vector<u64>(Rnew+1));
    for(int s=0;s<=WMAX;s++){
      for(int j=0;j<=Rnew;j++){
        u64 v=M::from_int(1);
        for(int i=0;i<Rnew-j;i++) v=M::mul(v,M::from_int(-s));
        mult_factors[s][j]=v;
      }
    }
    vector<int> new_masks=masks_by_size[m];
    vector<vector<u64>> ndp(new_masks.size(), vector<u64>(basis_new.exps.size(),0));
    #pragma omp parallel
    {
      vector<u64> cur(basis_old.exps.size()), nxt(basis_old.exps.size()), acc(basis_full.exps.size());
      #pragma omp for schedule(dynamic,4)
      for(int mi=0;mi<(int)new_masks.size();mi++){
        int mask=new_masks[mi]; int Snew=mask_sum(mask);
        fill(acc.begin(),acc.end(),0);
        for(int gi=0;gi<G;gi++) if(mask>>gi&1){
          int d=gaps[gi]; int oldmask=mask^(1<<gi); int Sold=Snew-d;
          int sign = (__builtin_popcount(oldmask & (~0u<<(gi+1)))&1)? -1:1;
          // note: oldmask bits >gi correspond gaps >d since gaps increasing
          cur=dp[cur_pos[oldmask]];
          for(int j=1;j<=Rold;j++){
            fill(nxt.begin(),nxt.end(),0);
            auto &entries=sweeps[j];
            auto &factors=sweep_factors[Snew][j];
            for(size_t ei=0;ei<entries.size();ei++){
              u64 val=cur[entries[ei].src];
              if(!val) continue;
              u64 term=M::mul(val,factors[ei]);
              nxt[entries[ei].tgt]=M::add(nxt[entries[ei].tgt],term);
            }
            cur.swap(nxt);
          }
          for(auto &en:mult){
            u64 val=cur[en.src];
            if(!val) continue;
            u64 term=M::mul(val,mult_factors[Sold][en.j]);
            if(sign>0) acc[en.tgt]=M::add(acc[en.tgt],term);
            else acc[en.tgt]=M::sub(acc[en.tgt],term);
          }
        }
        ndp[mi]=acc;
      }
    }
    fprintf(stderr,"m=%d masks=%zu basis_old=%zu basis_new=%zu\n",
      m,new_masks.size(),basis_old.exps.size(),basis_new.exps.size());
    dp.swap(ndp); cur_masks=new_masks; basis_cur=basis_new;
    cur_pos.clear(); for(int i=0;i<(int)cur_masks.size();i++) cur_pos[cur_masks[i]]=i;
    save_second();
  }
  // final mask all gaps, R=1, E constant
  u64 Efinal=dp[0][basis_cur.index[Basis::key(vector<int>(1,0))]];
  printf("K=%d MODE=%d E_final=%llu\n",K,MODE,(unsigned long long)Efinal);
  // coef_second via level m=K-2
  // S_second = sum_d -(-1)^{#{x in M:x>d}} * d * E_M(S_M,S_M+d)
  u64 Ssecond=0;
  if(K>=4){
    for(int gi=0;gi<G;gi++){
      int d=gaps[gi];
      int mask=((1<<G)-1)^(1<<gi);
      int SM=mask_sum(mask);
      int pos=-1; for(int i=0;i<(int)masks_second.size();i++) if(masks_second[i]==mask) pos=i;
      // evaluate E_M(u=SM, v=SM+d): e1=u+v, e2=u*v
      u64 e1=M::from_int(2*SM+d);
      u64 e2=M::mul(M::from_int(SM),M::from_int(SM+d));
      u64 eval=0;
      for(int i=0;i<(int)basis_second.exps.size();i++){
        u64 coeff=dp_second[pos][i]; if(!coeff) continue;
        u64 term=coeff;
        for(int t=0;t<basis_second.exps[i][0];t++) term=M::mul(term,e1);
        for(int t=0;t<basis_second.exps[i][1];t++) term=M::mul(term,e2);
        eval=M::add(eval,term);
      }
      int greater=0; for(int i=0;i<G;i++) if((mask>>i&1)&&gaps[i]>d) greater++;
      int sign = (((K-2)&1)?-1:1) * ((greater&1)?-1:1);
      u64 contrib=M::mul(M::from_int(d),eval);
      if(sign>0) Ssecond=M::add(Ssecond,contrib); else Ssecond=M::sub(Ssecond,contrib);
    }
    printf("S_second=%llu\n",(unsigned long long)Ssecond);
  }
  if(MODE>=1){
    u64 p=PRIMES[MODE-1];
    // coef_last = sign_Ck * (-1)^{K-1} * E_final / V(1..K-1)
    // V(1..n), n=K-1
    u64 V=1%p;
    for(int a=1;a<K;a++) for(int b=a+1;b<K;b++) V=M::mul(V,M::from_int(b-a));
    int sign_exp=((K-1)*(K-2)/2)+(K-1);
    u64 coef_last=M::mul(Efinal,modinv_prime(V,p));
    if(sign_exp&1) coef_last=M::sub(0,coef_last);
    printf("coef_last_mod=%llu\n",(unsigned long long)coef_last);
    // coef_second = Ck_signed * S_second, Ck = (-1)^{(K-1)(K-2)/2} Vgrid/Dden
    u64 Vgrid=1%p;
    for(int a=0;a<K;a++) for(int b=a+1;b<K;b++) Vgrid=M::mul(Vgrid,M::from_int(b-a));
    u64 Dden=1%p;
    for(int v=1;v<K;v++){
      u64 fv=1%p; for(int i=2;i<=v;i++) fv=M::mul(fv,M::from_int(i));
      u64 fw=1%p; for(int i=2;i<=K-1-v;i++) fw=M::mul(fw,M::from_int(i));
      Dden=M::mul(Dden,M::mul(fv,fw));
    }
    u64 Ck=M::mul(Vgrid,modinv_prime(Dden,p));
    if((((K-1)*(K-2)/2))&1) Ck=M::sub(0,Ck);
    u64 coef_second=M::mul(Ck,Ssecond);
    printf("coef_second_mod=%llu\n",(unsigned long long)coef_second);
  }
  return 0;
}

int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"uso: dp475 K MODIDX\n");return 1;}
  int K=atoi(argv[1]); int mode=atoi(argv[2]);
  switch(mode){
    case 0: return run<0>(K);
    case 1: return run<1>(K);
    case 2: return run<2>(K);
    case 3: return run<3>(K);
    case 4: return run<4>(K);
    case 5: return run<5>(K);
    case 6: return run<6>(K);
    case 7: return run<7>(K);
    case 8: return run<8>(K);
  }
  return 1;
}
