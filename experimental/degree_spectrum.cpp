// Degree-spectrum exact enumerator for OEIS A380592, n<=14.
// Independently parameterizes residual states by each team's (wins, losses).
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U128=__uint128_t;
constexpr int N=14, R=2*(N-1);
// pair outcomes: two A wins, two B wins, split, A win+draw,
// B win+draw, two draws. Draw count is implied by games minus W-L.
constexpr int AW[]={2,0,1,1,0,0}, AL[]={0,2,1,0,1,0};
constexpr int W[]={1,1,2,2,2,1};
U128 choose[N+1][N+1]{};
using Vec=array<uint16_t,N>;
int code(int w,int l){return 32*w+l;}
int wins(int x){return x/32;}
int losses(int x){return x%32;}
int rank_type(int x,int L){int w=wins(x),l=losses(x);return w*(L+1)-w*(w-1)/2+l;}
U128 pow_small(int x,int k){U128 a=1;while(k--)a*=x;return a;}
struct Hash {
    size_t operator()(U128 x) const {
        uint64_t a=uint64_t(x),b=uint64_t(x>>64);
        a^=b+0x9e3779b97f4a7c15ULL+(a<<6)+(a>>2);
        a^=a>>30;a*=0xbf58476d1ce4e5b9ULL;a^=a>>27;
        a*=0x94d049bb133111ebULL;return a^(a>>31);
    }
};
template<int L> struct Big {
    array<uint64_t,L> x{};
    Big()=default;
    Big(uint64_t v){x[0]=v;}
    bool zero()const{for(auto v:x)if(v)return false;return true;}
    void add(const Big& b){
        U128 c=0;
        for(int i=0;i<L;++i){c+=U128(x[i])+b.x[i];x[i]=uint64_t(c);c>>=64;}
        if(c)throw overflow_error("count addition overflow");
    }
    void muladd64(const Big& b,uint64_t w,int shift){
        if(!w)return;
        U128 c=0;
        for(int i=0;i<L-shift;++i){
            c+=U128(b.x[i])*w+x[i+shift];x[i+shift]=uint64_t(c);c>>=64;
        }
        if(c)throw overflow_error("count multiplication overflow");
        for(int i=L-shift;i<L;++i)
            if(b.x[i])throw overflow_error("count multiplication overflow (high limb)");
    }
    Big scaled(U128 w)const{
        Big z;
        z.muladd64(*this,uint64_t(w),0);
        if(uint64_t(w>>64))z.muladd64(*this,uint64_t(w>>64),1);
        return z;
    }
    string dec()const{
        if(zero())return "0";
        auto v=x;string s;
        for(;;){
            U128 rem=0;bool any=false;
            for(int i=L-1;i>=0;--i){
                U128 a=(rem<<64)|v[i];
                v[i]=uint64_t(a/10);rem=a%10;any|=v[i]!=0;
            }
            s+=char('0'+unsigned(rem));if(!any)break;
        }
        reverse(s.begin(),s.end());return s;
    }
};
using C=Big<5>; // 3^182 < 2^289, five 64-bit limbs.
struct Dense {
    int m=0,L=0,base=0;
    vector<uint32_t> v;
    vector<pair<int,int>> edges;
    uint64_t key(const uint16_t*t)const{
        uint64_t k=0;
        for(int i=m-1;i>=0;--i){
            if(wins(t[i])+losses(t[i])>L)return UINT64_MAX;
            k=k*base+rank_type(t[i],L);
        }
        return k;
    }
    void build(int n){
        m=n;L=2*(m-1);base=(L+1)*(L+2)/2;
        size_t len=1;for(int i=0;i<m;++i)len*=base;v.assign(len,0);
        for(int i=0;i<m;++i)for(int j=i+1;j<m;++j)edges.push_back({i,j});
        Vec t{};gen(0,t,1);
    }
    void gen(size_t k,Vec&t,uint32_t weight){
        if(k==edges.size()){v[key(t.data())]+=weight;return;}
        auto [i,j]=edges[k];
        for(int o=0;o<6;++o){
            int x=code(AW[o],AL[o]),y=code(AL[o],AW[o]);
            t[i]+=x;t[j]+=y;gen(k+1,t,weight*W[o]);t[i]-=x;t[j]-=y;
        }
    }
    uint32_t get(const uint16_t*t)const{auto k=key(t);return k==UINT64_MAX?0:v[k];}
};
struct Tran {int w,l;U128 mult;Vec next;};
struct GroupData{vector<Tran>tr;vector<pair<int,int>>poss;};
struct Group{int count;const GroupData*d;};
using Suffix=array<array<uint32_t,R+1>,N+1>;
struct Solver{
    array<unordered_map<U128,C,Hash>,N+1> memo;
    map<array<int,3>,GroupData> cache;
    array<Dense,5> dense;
    double lnfac[R+1]{};
    uint64_t calls=0,states=0,hits=0;
    chrono::steady_clock::time_point start=chrono::steady_clock::now();
    Solver(){
        for(int m=1;m<=4;++m)dense[m].build(m);
        for(int k=1;k<=R;++k)lnfac[k]=lnfac[k-1]+log(double(k));
    }
    void build_group(vector<Tran>&v,int m,int r,int o,int left,int w,int l,U128 weight,Vec&t,int used){
        if(o==6){if(!left)v.push_back({w,l,weight,t});return;}
        int rw=wins(r)-AL[o],rl=losses(r)-AW[o];
        int kmax=(rw>=0&&rl>=0&&rw+rl<=2*(m-2))?left:0;
        for(int k=0;k<=kmax;++k){
            for(int j=0;j<k;++j)t[used+j]=code(rw,rl);
            build_group(v,m,r,o+1,left-k,w+k*AW[o],l+k*AL[o],
                        weight*choose[left][k]*pow_small(W[o],k),t,used+k);
        }
    }
    const GroupData& group(int m,int r,int c){
        auto[it,fresh]=cache.try_emplace({m,r,c});auto& d=it->second;
        if(fresh){
            Vec t{};build_group(d.tr,m,r,0,c,0,0,1,t,0);
            sort(d.tr.begin(),d.tr.end(),[](const Tran&a,const Tran&b){return a.w<b.w;});
            bool seen[R+1][R+1]{};
            for(auto&u:d.tr)if(!seen[u.w][u.l]){seen[u.w][u.l]=true;d.poss.emplace_back(u.w,u.l);}
        }
        return d;
    }
    bool feasible(const uint16_t*t,int m,int& sw){
        int sl=0, L=2*(m-1);sw=0;
        array<int,N>draw{};
        for(int i=0;i<m;++i){
            int w=wins(t[i]),l=losses(t[i]);
            if(w+l>L)return false;
            sw+=w;sl+=l;draw[i]=L-w-l;
        }
        if(sw!=sl)return false;
        for(int i=0;i<m;++i)
            if(wins(t[i])+losses(t[i])>sw)return false; // no self match
        // Necessary loopless draw multigraph bound with at most two
        // draw fixtures per unordered pair.
        sort(draw.begin(),draw.begin()+m,greater<int>());
        int left=0;
        for(int k=1;k<m;++k){
            left+=draw[k-1];int right=2*k*(k-1);
            for(int j=k;j<m;++j)right+=min(draw[j],2*k);
            if(left>right)return false;
        }
        return true;
    }
    C rec(uint16_t*t,int m){
        ++calls;
        if(m<=4)return C(dense[m].get(t));
        int sw=0;
        if(!feasible(t,m,sw))return C(0);
        if(sw==0)return C(1);
        sort(t,t+m);
        // Reversing every decisive result exchanges wins and losses
        // and preserves count. Choose the smaller canonical sequence.
        Vec rev{};
        for(int i=0;i<m;++i)rev[i]=code(losses(t[i]),wins(t[i]));
        sort(rev.begin(),rev.begin()+m);
        if(lexicographical_compare(rev.begin(),rev.begin()+m,t,t+m))copy(rev.begin(),rev.begin()+m,t);
        U128 key=0;
        int L=2*(m-1);
        for(int i=0;i<m;++i)key=(key<<9)|rank_type(t[i],L);
        auto&mp=memo[m];auto it=mp.find(key);
        if(it!=mp.end()){++hits;return it->second;}
        ++states;
        int pivot=0;double best=1e100;
        for(int i=0;i<m;++i){
            double score=lnfac[L]-lnfac[wins(t[i])]-lnfac[losses(t[i])]-lnfac[L-wins(t[i])-losses(t[i])];
            if(score<best){best=score;pivot=i;}
        }
        int tw=wins(t[pivot]),tl=losses(t[pivot]);
        array<Group,N>g{};int ng=0;
        for(int i=0;i<m;){
            int r=t[i],c=0;
            while(i<m&&t[i]==r){if(i!=pivot)++c;++i;}
            if(!c)continue;
            const auto&d=group(m,r,c);
            if(d.tr.empty()){mp.emplace(key,C(0));return C(0);}
            g[ng++]={c,&d};
        }
        sort(g.begin(),g.begin()+ng,[](const Group&a,const Group&b){return a.d->tr.size()<b.d->tr.size();});
        Suffix suffix{};
        suffix[ng][0]=1;
        for(int i=ng-1;i>=0;--i){
            for(auto [w,l]:g[i].d->poss)if(w<=tw&&l<=tl){
                for(int a=0;a+w<=tw;++a)suffix[i][a+w]|=suffix[i+1][a]<<l;
            }
        }
        Vec next{};
        C z=dfs(g.data(),suffix,ng,0,0,tw,tl,1,next.data(),m);
        mp.emplace(key,z);return z;
    }
    C dfs(const Group*g,const Suffix&s,int ng,int k,int used,int w,int l,U128 weight,uint16_t*t,int m){
        ++calls;
        if(w<0||l<0||!(s[k][w]&(uint32_t(1)<<l)))return C(0);
        if(k==ng){
            Vec tmp{};copy(t,t+used,tmp.begin());
            return rec(tmp.data(),m-1).scaled(weight);
        }
        C z;
        for(auto&u:g[k].d->tr){
            if(u.w>w)break;
            if(u.l>l||!(s[k+1][w-u.w]&(uint32_t(1)<<(l-u.l))))continue;
            copy(u.next.begin(),u.next.begin()+g[k].count,t+used);
            z.add(dfs(g,s,ng,k+1,used+g[k].count,w-u.w,l-u.l,weight*u.mult,t,m));
        }
        return z;
    }
    void degree_multisets(int n,int k,int low,int high,int w,int left,int needed,U128 weight,Vec&t,int used,C&total,uint64_t&sets){
        if(w>high){
            if(left||needed)return;
            Vec tmp=t;
            C z=rec(tmp.data(),n).scaled(weight);total.add(z);++sets;
            return;
        }
        if(needed<w*left||needed>high*left)return;
        for(int c=0;c<=left;++c){
            int rem=needed-c*w;
            if(rem<(w+1)*(left-c)||rem>high*(left-c))continue;
            for(int j=0;j<c;++j)t[used+j]=code(w,2*w-k);
            degree_multisets(n,k,low,high,w+1,left-c,rem,weight*choose[left][c],t,used+c,total,sets);
        }
    }
    C count(int n,int p,uint64_t&sets){
        int k=p-2*(n-1),low=(k+1)/2,high=p/3;
        C total;Vec t{};
        degree_multisets(n,k,low,high,low,n,n*k,1,t,0,total,sets);return total;
    }
};
int main(int argc,char**argv){
    try{
        if(argc<2||argc>4)throw invalid_argument("usage: degree_spectrum n [score [max_score]]");
        int n=stoi(argv[1]);if(n<1||n>N)throw invalid_argument("n outside 1..14");
        int lo=argc>2?stoi(argv[2]):2*(n-1),hi=argc>3?stoi(argv[3]):(argc>2?lo:3*(n-1));
        if(lo<2*(n-1)||hi>3*(n-1)||lo>hi)throw invalid_argument("score interval");
        for(int i=0;i<=N;++i){choose[i][0]=1;for(int j=1;j<=i;++j)choose[i][j]=(j==i?1:choose[i-1][j-1]+choose[i-1][j]);}
        Solver s;C total;
        for(int p=lo;p<=hi;++p){
            uint64_t sets=0;C z=s.count(n,p,sets);total.add(z);
            cout<<"n="<<n<<" score="<<p<<" count="<<z.dec()<<" degree_multisets="<<sets
                <<" states="<<s.states<<" elapsed="<<chrono::duration<double>(chrono::steady_clock::now()-s.start).count()<<"s"<<endl;
        }
        cout<<"TOTAL "<<total.dec()<<endl;
        cerr<<"calls="<<s.calls<<" hits="<<s.hits<<endl;
    }catch(const exception&e){cerr<<"ERROR "<<e.what()<<endl;return 1;}
}
