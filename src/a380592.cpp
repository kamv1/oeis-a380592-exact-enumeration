#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U = __uint128_t;
using Key = uint64_t;
constexpr int MAXN=10;
constexpr int A[6]={0,1,2,3,4,6};
constexpr int B[6]={6,4,2,3,1,0};
constexpr unsigned W[6]={1,2,1,2,2,1};
constexpr unsigned FAC[11]={1,1,2,6,24,120,720,5040,40320,362880,3628800};
string dec(U x){ if(!x)return "0"; string s; while(x){s+=char('0'+x%10); x/=10;} reverse(s.begin(),s.end());return s;}
U checked_add(U a,U b){U c; if(__builtin_add_overflow(a,b,&c))throw overflow_error("128-bit addition overflow");return c;}
U checked_mul(U a,U b){U c; if(__builtin_mul_overflow(a,b,&c))throw overflow_error("128-bit multiplication overflow");return c;}
struct Tran { int a; unsigned w; array<uint8_t,MAXN> t; };
struct Group { int count; const vector<Tran>* tr; int lo,hi; };
struct Solver {
  array<unordered_map<Key,U>,MAXN+1> memo;
  map<array<int,3>,vector<Tran>> cache;
  uint64_t hits=0,misses=0;
  static unsigned ipow(unsigned x,int a){unsigned p=1;while(a--)p*=x;return p;}
  void build_group(vector<Tran>& out,int m,int r,int count,int o,int left,int ap,unsigned mult,array<uint8_t,MAXN>& t,int used){
    if(o==6){if(!left)out.push_back({ap,mult,t});return;}
    const int v=r-B[o]; int kmax=(v>=0 && v<=6*(m-2))?left:0;
    for(int k=0;k<=kmax;k++){
      for(int j=0;j<k;j++)t[used+j]=uint8_t(v);
      unsigned choose=FAC[left]/(FAC[k]*FAC[left-k]);
      build_group(out,m,r,count,o+1,left-k,ap+k*A[o],mult*choose*ipow(W[o],k),t,used+k);
    }
  }
  const vector<Tran>& group(int m,int r,int c){
    auto [it,new_item]=cache.try_emplace({m,r,c}); if(new_item){
      array<uint8_t,MAXN> t{};
      build_group(it->second,m,r,c,0,c,0,1,t,0);
      sort(it->second.begin(),it->second.end(),[](const Tran& a,const Tran& b){return a.a<b.a;});
    }return it->second;
  }
  bool feasible(const uint8_t* t,int m){
    int sum=0;
    for(int i=0;i<m;i++){if(t[i]>6*(m-1))return false;sum+=t[i]; if(sum<2*(i+1)*i)return false;}
    if(sum>3*m*(m-1)) return false;
    int tail=0;for(int k=1;k<=m;k++){tail+=t[m-k]; if(tail>3*k*(k-1)+6*k*(m-k))return false;}
    return true;
  }
  U rec(uint8_t* t,int m){
    if(m==1)return t[0]==0;
    if(m==2){for(int i=0;i<6;i++)if(A[i]==t[0]&&B[i]==t[1])return W[i];return 0;}
    sort(t,t+m);
    if(!feasible(t,m))return 0;
    Key key=0;for(int i=0;i<m;i++)key=(key<<6)|t[i];
    auto& mp=memo[m];auto hit=mp.find(key);if(hit!=mp.end()){++hits;return hit->second;}++misses;
    // Choose the extreme target furthest from the midpoint of its possible range.
    int pivot=t[0] <= 6*(m-1)-t[m-1] ? 0 : m-1;
    int target=t[pivot];
    array<Group,MAXN> g{};int ng=0;
    for(int i=0;i<m;){if(i==pivot){i++;continue;}int r=t[i],c=0;
      while(i<m && t[i]==r){if(i!=pivot)c++;i++;}if(!c)continue;
      const auto& tr=group(m,r,c);
      if(tr.empty()){mp.emplace(key,0);return 0;}
      g[ng++]={c,&tr,tr.front().a,tr.back().a};
    }
    // Explore branching groups with the fewest choices first.
    sort(g.begin(),g.begin()+ng,[](const Group& a,const Group& b){return a.tr->size()<b.tr->size();});
    array<int,MAXN+1> lo{},hi{};for(int i=ng-1;i>=0;i--){lo[i]=lo[i+1]+g[i].lo;hi[i]=hi[i+1]+g[i].hi;}
    array<uint8_t,MAXN> next{};
    U result=dfs(m,g.data(),ng,lo.data(),hi.data(),0,0,target,1,next.data());
    mp.emplace(key,result);return result;
  }
  U dfs(int m,const Group* g,int ng,const int* lo,const int* hi,int k,int used,int remaining,uint64_t weight,uint8_t* t){
    if(remaining<lo[k]||remaining>hi[k])return 0;
    if(k==ng){ // rec sorts its input; use a copy to preserve positions of parent groups.
      array<uint8_t,MAXN> tmp{};copy(t,t+used,tmp.begin());
      return checked_mul(rec(tmp.data(),m-1),weight);
    }
    U sum=0; const auto& tr=*g[k].tr;
    int minA=remaining-hi[k+1],maxA=remaining-lo[k+1];
    auto it=lower_bound(tr.begin(),tr.end(),minA,[](const Tran& t,int a){return t.a<a;});
    for(;it!=tr.end()&&it->a<=maxA;++it){
      copy(it->t.begin(),it->t.begin()+g[k].count,t+used);
      sum=checked_add(sum,dfs(m,g,ng,lo,hi,k+1,used+g[k].count,remaining-it->a,weight*it->w,t));
    }return sum;
  }
  U count(int n,int p){array<uint8_t,MAXN> t{};fill(t.begin(),t.begin()+n,p);return rec(t.data(),n);}
  size_t states()const{size_t z=0;for(auto& m:memo)z+=m.size();return z;}
};
int main(int argc,char**argv){
  if(argc<2||argc>4){cerr<<"Usage: ./a380592 n [min_score [max_score]]\n";return 2;}
  int n=stoi(argv[1]);if(n<1||n>MAXN)return 2;
  int l=argc>=3?stoi(argv[2]):2*(n-1),h=argc==4?stoi(argv[3]):argc==3?l:3*(n-1);
  if(l<2*(n-1)||h>3*(n-1)||l>h)return 2;
  Solver s;U total=0;
  auto start=chrono::steady_clock::now();
  for(int p=l;p<=h;p++){
    U x=s.count(n,p);total=checked_add(total,x);
    double sec=chrono::duration<double>(chrono::steady_clock::now()-start).count();
    cout<<"n="<<n<<" score="<<p<<" count="<<dec(x)<<" states="<<s.states()<<" elapsed="<<sec<<"s"<<endl;
  }
  cout<<"TOTAL "<<dec(total)<<endl;
}