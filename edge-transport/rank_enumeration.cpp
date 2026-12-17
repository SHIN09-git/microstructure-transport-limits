// Exhaust 3^3 cube occupations by face/edge/vertex winding rank.
// Graph-only finite check. C++20 and optional OpenMP.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using U=uint32_t;using N=uint64_t;
struct V {int x=0,y=0,z=0;};
V operator+(V a,V b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
V operator-(V a,V b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
bool nonzero(V a){return a.x||a.y||a.z;}
V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
int dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
struct Basis {
  int r=0;V a,b;
  void add(V z) {
    if (r==0 && nonzero(z)){a=z;r=1;}
    else if (r==1 && nonzero(cross(a,z))){b=z;r=2;}
    else if (r==2 && dot(cross(a,b),z)){r=3;}
  }
};
struct Step{int q;V d;};
template<int L> struct Board {
  static constexpr int M=L*L*L;
  static_assert(L==2||L==3);
  U all=(U(1)<<M)-1;
  std::array<std::array<U,M>,3> neigh{};
  std::array<std::array<V,M>,M> move{};
  std::array<std::array<std::vector<Step>,M>,3> path;
  std::array<std::array<U,L*L>,3> line{};
  std::array<std::vector<std::pair<int,Step>>,3> physical;
  static int idx(int x,int y,int z) {return (x*L+y)*L+z;}
  static int red(int x){return (x+L)%L;}
  Board(){
    for(int x=0;x<L;x++)for(int y=0;y<L;y++)for(int z=0;z<L;z++){
      int i=idx(x,y,z);
      line[0][y*L+z] |= U(1)<<i;
      line[1][x*L+z] |= U(1)<<i;
      line[2][x*L+y] |= U(1)<<i;
      for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++){
        int g=std::abs(a)+std::abs(b)+std::abs(c);
        if(g==0)continue;
        int j=idx(red(x+a),red(y+b),red(z+c));
        if (a>0 || (a==0 && (b>0 || (b==0 && c>0)))) physical[g-1].emplace_back(i,Step{j,{a,b,c}});
        if constexpr(L==3) move[i][j]={a,b,c};
        for(int k=g-1;k<3;k++) {
          neigh[k][i]|=U(1)<<j;
          if constexpr(L==2) path[k][i].push_back({j,{a,b,c}});
        }
      }
    }
  }
  Basis grow(U mask,int g,Basis w) const{
    if(w.r==3)return w;
    std::array<V,M> pos;
    U unseen=mask;
    while(unseen) {
      int root=std::countr_zero(unseen);
      U pending=U(1)<<root;
      unseen^=pending;
      pos[root]={0,0,0};
      while(pending) {
        int i=std::countr_zero(pending);pending &= pending-1;
        if constexpr(L==3) {
          U cand=neigh[g][i]&mask;
          while(cand){
            int j=std::countr_zero(cand);cand &= cand-1;
            U p=U(1)<<j;V v=pos[i]+move[i][j];
            if(unseen&p){unseen^=p;pending|=p;pos[j]=v;}
            else {w.add(v-pos[j]);if(w.r==3)return w;}
          }
        } else {
          for(Step s:path[g][i]) {
            U p=U(1)<<s.q;if(!(mask&p))continue;
            V v=pos[i]+s.d;
            if(unseen&p){unseen^=p;pending|=p;pos[s.q]=v;}
            else {w.add(v-pos[s.q]);if(w.r==3)return w;}
          }
        }
      }
    }
    return w;
  }
  int bits(U mask,bool seed) const {
    Basis b;
    if(seed) for(int k=0;k<3;k++)for(U q:line[k])if((q&mask)==q){
      b.add({int(k==0),int(k==1),int(k==2)});break;
    }
    b=grow(mask,0,b);int f=b.r;
    b=grow(mask,1,b);int g=b.r;
    b=grow(mask,2,b);
    return (f<<4)|(g<<2)|b.r;
  }
  int union_find_bits(U mask) const{
    // Independent edge iteration; displacements to tree parents, not BFS.
    std::array<int,M> pa,sz;
    std::array<V,M> dparent;
    for(int i=0;i<M;i++){pa[i]=i;sz[i]=1;}
    auto find=[&](auto&& self,int u)->std::pair<int,V>{
      int v=pa[u];
      if(u==v)return {u,{0,0,0}};
      auto [r,d]=self(self,v);
      pa[u]=r;dparent[u]=dparent[u]+d;
      return {r,dparent[u]};
    };
    Basis w;int cur=0;
    for(int g=0;g<3;g++){
      if(w.r<3)for(const auto &[u,s]:physical[g]){
        if(((mask>>u)&1)==0 || ((mask>>s.q)&1)==0)continue;
        auto [a,x]=find(find,u);
        auto [b,y]=find(find,s.q);
        V q=x+s.d-y;
        if(a==b){w.add(q);if(w.r==3)break;}
        else if(sz[a]>=sz[b]){pa[b]=a;sz[a]+=sz[b];dparent[b]=q;}
        else {pa[a]=b;sz[b]+=sz[a];dparent[a]={-q.x,-q.y,-q.z};}
      }
      cur=(cur<<2)|w.r;
    }
    return cur;
  }
};
struct Row {N count=0;U least=UINT32_MAX;};
using Stats=std::array<Row,64*28>;

template<int L> int exact(U lo,U hi,int nthreads,int compare){
  Board<L> G;
  if(hi>G.all+1 || lo>=hi) throw std::runtime_error("bad range");
  std::vector<Stats> stats(nthreads);
#ifdef _OPENMP
  #pragma omp parallel num_threads(nthreads)
#endif
  {
    int t=0;
#ifdef _OPENMP
    t=omp_get_thread_num();
#endif
    auto &out=stats[t];
#ifdef _OPENMP
    #pragma omp for schedule(dynamic,32768)
#endif
    for(U w=lo;w<hi;w++){
      int i=G.bits(w,true);
      if(compare==1 && i!=G.bits(w,false)) std::abort();
      if(compare==2 && i!=G.union_find_bits(w)) std::abort();
      auto &row=out[28*i+std::popcount(w)];
      row.count++;row.least=std::min(row.least,w);
    }
  }
  Stats total{};
  for(const auto &s:stats)for(unsigned j=0;j<s.size();j++){
    total[j].count+=s[j].count;total[j].least=std::min(total[j].least,s[j].least);
  }
  std::cout << "L " << L << " lo " << lo << " hi " << hi << '\n';
  std::cout << "# face edge vertex occupied count smallest_integer_mask\n";
  N n=0;
  for(unsigned j=0;j<total.size();j++)if(total[j].count){
    unsigned s=j/28; n+=total[j].count;
    std::cout << (s>>4) << ' ' << ((s>>2)&3) << ' ' << (s&3) << ' '
              << (j%28) << ' ' << total[j].count << ' ' << total[j].least << '\n';
  }
  assert(n==hi-lo);
  std::cout << "total " << n << '\n';
  return 0;
}
int main(int argc,char *argv[]){
  if(argc!=6) {std::cerr<<"usage L LO HI THREADS CHECK_MODE(0=none,1=unseeded,2=union-find)\n";return 2;}
  int L=std::stoi(argv[1]);
  const auto aa=std::stoull(argv[2]),bb=std::stoull(argv[3]);
  if(aa>UINT32_MAX||bb>UINT32_MAX) return 2;
  U lo=static_cast<U>(aa),hi=static_cast<U>(bb);
  int n=std::stoi(argv[4]);int compare=std::stoi(argv[5]);
  if(n<1||n>10||compare<0||compare>2) return 2;
  if(L==2) return exact<2>(lo,hi,n,compare);
  if(L==3) return exact<3>(lo,hi,n,compare);
  return 2;
}
