// Experimental hybrid exact enumeration, OEIS A380592.
// Standard C++17 with GCC/Clang unsigned __int128; no external libraries.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U128=__uint128_t;
constexpr int MAXN=23, MAXP=6*(MAXN-1), MAXR=7*MAXN;
constexpr int A[]={0,1,2,3,4,6}, B[]={6,4,2,3,1,0}, W[]={1,2,1,2,2,1};
U128 choose[MAXR+1][MAXN+1]{};
void init_choose(){
    for(int n=0;n<=MAXR;++n){
        choose[n][0]=1;
        for(int k=1;k<=min(n,MAXN);++k)
            choose[n][k]=(k==n?1:choose[n-1][k-1]+choose[n-1][k]);
    }
}
U128 pow_small(unsigned a,int n){U128 v=1;while(n--)v*=a;return v;}
struct Hash {
    size_t operator()(U128 x) const {
        uint64_t a=uint64_t(x),b=uint64_t(x>>64);
        a^=b+0x9e3779b97f4a7c15ULL+(a<<6)+(a>>2);
        a^=a>>30;a*=0xbf58476d1ce4e5b9ULL;a^=a>>27;
        a*=0x94d049bb133111ebULL;return a^(a>>31);
    }
};
// 13 limbs accommodate 3^506 (< 2^803), a rigorous bound for n<=23.
// Smaller instantiations use the fewest convenient limbs. Every arithmetic
// overflow is an error, even when a narrower fast path is selected.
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
// Alternative arithmetic backend: residues, not exact decimal counts. Used
// with CRT as a numerical cross-check of multi-limb arithmetic. The same
// combinatorial recurrence is used, so this is NOT algorithm-independent.
uint64_t count_modulus=0;
struct ModCount {
    uint64_t x=0;
    ModCount()=default;
    ModCount(uint64_t v):x(v%count_modulus){}
    void add(const ModCount& b){x=(x+b.x)%count_modulus;}
    ModCount scaled(U128 w)const{return ModCount(uint64_t(U128(x)*(w%count_modulus)%count_modulus));}
    string dec()const{return to_string(x);}
};
using Vec=array<uint8_t,MAXN>;
struct Dense {
    // Full labeled score-vector coefficient table, rather than a sorted cache.
    // For m<=5, 3^(m(m-1)) <= 3^20 < 2^32, so uint32_t is sufficient.
    int m=0, base=0;
    vector<uint32_t> v;
    vector<array<size_t,6>> delta;
    void build(int n){
        m=n;base=6*(m-1)+1;
        size_t pow[6]={1};for(int i=1;i<=m;++i)pow[i]=pow[i-1]*base;
        v.assign(pow[m],0);delta.clear();
        for(int i=0;i<m;++i)for(int j=i+1;j<m;++j){
            array<size_t,6> d{};
            for(int o=0;o<6;++o)d[o]=pow[i]*A[o]+pow[j]*B[o];
            delta.push_back(d);
        }
        gen(0,0,1);
    }
    void gen(size_t k,size_t key,uint32_t weight){
        if(k==delta.size()){v[key]+=weight;return;}
        for(int o=0;o<6;++o)gen(k+1,key+delta[k][o],weight*W[o]);
    }
    uint32_t get(const uint8_t*t)const{
        size_t key=0;
        for(int i=m-1;i>=0;--i){if(t[i]>=base)return 0;key=key*base+t[i];}
        return v[key];
    }
};
struct Tran{int a,b;U128 w;Vec t;};
struct GroupData{
    vector<Tran> tr;
    array<int,MAXP+1> minB,maxB;
    vector<int> possibleA;
};
struct Group {int count;const GroupData*d;};
struct Stop:runtime_error{using runtime_error::runtime_error;};
template<class C> struct Solver {
    array<unordered_map<U128,C,Hash>,MAXN+1> memo;
    map<array<int,4>,GroupData> cache;
    array<Dense,6> dense;
    int baseM=4; uint64_t calls=0,misses=0,hits=0,leaves=0;
    uint64_t maxStates=0;
    double seconds=0;
    chrono::steady_clock::time_point start;
    explicit Solver(int n,double cap,uint64_t states,bool useDense5):maxStates(states),seconds(cap),start(chrono::steady_clock::now()){
        baseM=min(n,useDense5?5:4);
        for(int m=1;m<=baseM;++m)dense[m].build(m);
    }
    void tick(){
        if((++calls&16383)!=0)return;
        if(maxStates&&misses>=maxStates)throw Stop("state budget exhausted");
        if(seconds>0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>seconds)
            throw Stop("time budget exhausted");
    }
    U128 key(const uint8_t*t,int m){
        // 6-bit packed key when safe; collision-free multiset combinadic otherwise.
        U128 k=0;
        if(m<=10){for(int i=0;i<m;++i)k=(k<<6)|t[i];}
        else {for(int i=0;i<m;++i)k+=choose[t[i]+i][i+1];}
        return k;
    }
    void build_group(vector<Tran>&out,int m,int r,int mode,int o,int left,int ap,int bp,U128 w,Vec&t,int used){
        if(o==6){if(!left)out.push_back({ap,bp,w,t});return;}
        int v=r-B[o];
        bool ok=v>=0&&v<=6*(m-2);
        if(mode==1&&(o==1||o==2||o==4))ok=false; // no draws anywhere in residual state
        if(mode==1&&v%3)ok=false;
        int kmax=ok?left:0;
        for(int k=0;k<=kmax;++k){
            for(int j=0;j<k;++j)t[used+j]=uint8_t(v);
            build_group(out,m,r,mode,o+1,left-k,ap+k*A[o],bp+k*B[o],
                        w*choose[left][k]*pow_small(W[o],k),t,used+k);
        }
    }
    const GroupData& group(int m,int r,int c,int mode){
        auto[it,fresh]=cache.try_emplace({m,r,c,mode});
        auto& g=it->second;
        if(fresh){
            Vec t{};
            build_group(g.tr,m,r,mode,0,c,0,0,1,t,0);
            sort(g.tr.begin(),g.tr.end(),[](const Tran&a,const Tran&b){return a.a<b.a;});
            g.minB.fill(10000);g.maxB.fill(-1);
            for(const auto& u:g.tr){
                g.minB[u.a]=min(g.minB[u.a],u.b);
                g.maxB[u.a]=max(g.maxB[u.a],u.b);
            }
            for(int a=0;a<=MAXP;++a)if(g.maxB[a]>=0)g.possibleA.push_back(a);
        }
        return g;
    }
    bool feasible(const uint8_t*t,int m,int& sum){
        sum=0;int loww=0,highw=0,Lm=2*(m-1);
        for(int i=0;i<m;++i){
            if(t[i]>6*(m-1))return false;
            sum+=t[i];if(sum<2*(i+1)*i)return false;
            loww+=max(0,(int(t[i])-Lm+1)/2);
            highw+=t[i]/3;
        }
        int decisive=sum-2*m*(m-1);
        if(sum>3*m*(m-1)||decisive<loww||decisive>highw)return false;
        int tail=0;for(int k=1;k<=m;++k){tail+=t[m-k];if(tail>3*k*(k-1)+6*k*(m-k))return false;}
        return true;
    }
    C rec(uint8_t*t,int m){
        tick();
        if(m<=baseM)return C(dense[m].get(t));
        sort(t,t+m);
        int total=0;
        if(!feasible(t,m,total))return C(0);
        if(total==2*m*(m-1))return C(t[0]==2*(m-1)&&t[m-1]==2*(m-1));
        int mode=(total==3*m*(m-1));
        if(mode)for(int i=0;i<m;++i)if(t[i]%3)return C(0);
        U128 k=key(t,m);auto& mp=memo[m];
        auto it=mp.find(k);if(it!=mp.end()){++hits;return it->second;}
        ++misses;
        if(maxStates&&misses>maxStates)throw Stop("state budget exhausted");
        int pivot=t[0]<=6*(m-1)-t[m-1]?0:m-1;
        int target=t[pivot];array<Group,MAXN> g{};int ng=0;
        for(int i=0;i<m;){
            int r=t[i],c=0;
            while(i<m&&t[i]==r){if(i!=pivot)++c;++i;}
            if(!c)continue;
            const auto& d=group(m,r,c,mode);
            if(d.tr.empty()){mp.emplace(k,C(0));return C(0);}
            g[ng++]={c,&d};
        }
        sort(g.begin(),g.begin()+ng,[](const Group&a,const Group&b){return a.d->tr.size()<b.d->tr.size();});
        // Suffix DP: for exact remaining pivot score, bound the opponents'
        // combined awarded points. Impossible scores have maxB == -1.
        array<array<int16_t,MAXP+1>,MAXN+1> lo{},hi{};
        for(int i=0;i<=ng;++i){lo[i].fill(32767);hi[i].fill(-1);}
        lo[ng][0]=hi[ng][0]=0;
        for(int i=ng-1;i>=0;--i){
            const auto& d=*g[i].d;
            for(int a:d.possibleA){
                if(a>target)break;
                for(int b=0;b<=target-a;++b)if(hi[i+1][b]>=0){
                    lo[i][a+b]=min<int>(lo[i][a+b],d.minB[a]+lo[i+1][b]);
                    hi[i][a+b]=max<int>(hi[i][a+b],d.maxB[a]+hi[i+1][b]);
                }
            }
        }
        Vec next{};
        int lowB=total-target-3*(m-1)*(m-2),highB=total-target-2*(m-1)*(m-2);
        auto z=dfs(m,g.data(),ng,lo,hi,0,0,target,lowB,highB,1,next.data());
        mp.emplace(k,z);return z;
    }
    C dfs(int m,const Group*g,int ng,const array<array<int16_t,MAXP+1>,MAXN+1>&lo,
          const array<array<int16_t,MAXP+1>,MAXN+1>&hi,int k,int used,int a,int lowB,int highB,U128 w,uint8_t*t){
        tick();
        if(a<0||hi[k][a]<0||hi[k][a]<lowB||lo[k][a]>highB)return C(0);
        if(k==ng){
            ++leaves;Vec tmp{};copy(t,t+used,tmp.begin());
            return rec(tmp.data(),m-1).scaled(w);
        }
        C result;const auto& tr=g[k].d->tr;
        for(const auto& u:tr){
            if(u.a>a)break;
            int r=a-u.a;
            if(hi[k+1][r]<0||u.b+hi[k+1][r]<lowB||u.b+lo[k+1][r]>highB)continue;
            copy(u.t.begin(),u.t.begin()+g[k].count,t+used);
            result.add(dfs(m,g,ng,lo,hi,k+1,used+g[k].count,r,lowB-u.b,highB-u.b,w*u.w,t));
        }
        return result;
    }
    C weighted_derangement(int n){
        array<C,MAXN+1>d{};d[0]=C(1);
        for(int m=2;m<=n;++m)for(int k=2;k<=m;++k){
            U128 fac=1;for(int j=2;j<k;++j)fac*=j;
            U128 weight=choose[m-1][k-1]*fac*(k==2?U128(2):pow_small(2,k));
            d[m].add(d[m-k].scaled(weight));
        }
        return d[n];
    }
    C count(int n,int p,bool shortcut){
        if(shortcut&&p==2*(n-1))return C(1);
        if(shortcut&&n>=2&&p==2*(n-1)+1)return weighted_derangement(n);
        Vec t{};fill(t.begin(),t.begin()+n,p);return rec(t.data(),n);
    }
};
template<class C> int run(int n,int low,int high,double deadline,uint64_t maxStates,bool shortcut,bool dense5){
    Solver<C> solver(n,deadline,maxStates,dense5);
    C total;
    try{
        for(int p=low;p<=high;++p){
            if(deadline>0&&chrono::duration<double>(chrono::steady_clock::now()-solver.start).count()>deadline)throw Stop("time budget exhausted");
            auto c=solver.count(n,p,shortcut);total.add(c);
            double elapsed=chrono::duration<double>(chrono::steady_clock::now()-solver.start).count();
            cout<<"n="<<n<<" score="<<p<<(count_modulus?" residue=":" count=")<<c.dec()<<" states="<<solver.misses<<" elapsed="<<elapsed<<"s"<<endl;
        }
    }catch(const Stop&e){
        cerr<<"INCOMPLETE: "<<e.what()<<"; no total for requested interval"<<endl;return 3;
    }
    cout<<"SCOPE "<<(low==2*(n-1)&&high==3*(n-1)?"full":"partial")<<" scores="<<low<<".."<<high<<endl;
    if(count_modulus)cout<<"TOTAL_MOD "<<total.dec()<<" modulus="<<count_modulus<<endl;
    else cout<<"TOTAL "<<total.dec()<<endl;
    cerr<<"memo_hits="<<solver.hits<<" dfs_calls="<<solver.calls<<" leaf_calls="<<solver.leaves<<endl;
    return 0;
}
int main(int argc,char**argv){
    try{
        if(argc<2){cerr<<"usage: hybrid n [min_score [max_score]] [--seconds N] [--max-states N] [--no-shortcut] [--dense4] [--mod Q]\n";return 2;}
        int n=stoi(argv[1]);if(n<1||n>MAXN)return 2;
        int lo=2*(n-1),hi=3*(n-1),i=2;
        if(i<argc&&argv[i][0]!='-'){lo=stoi(argv[i++]);hi=lo;}
        if(i<argc&&argv[i][0]!='-')hi=stoi(argv[i++]);
        double seconds=0;uint64_t limit=0;bool shortcut=true,dense5=true;
        while(i<argc){
            string flag=argv[i++];
            if(flag=="--seconds"&&i<argc)seconds=stod(argv[i++]);
            else if(flag=="--max-states"&&i<argc)limit=stoull(argv[i++]);
            else if(flag=="--no-shortcut")shortcut=false;
            else if(flag=="--dense4")dense5=false;
            else if(flag=="--mod"&&i<argc){count_modulus=stoull(argv[i++]);if(count_modulus<2||count_modulus>2147483647)throw invalid_argument("modulus must be 2..2^31-1");}
            else throw invalid_argument("unknown option "+flag);
        }
        if(lo<2*(n-1)||hi>3*(n-1)||lo>hi||seconds<0)return 2;
        init_choose();
        if(count_modulus)return run<ModCount>(n,lo,hi,seconds,limit,shortcut,dense5);
        // Width selected using 3^(n(n-1)) as a rigorous bound.
        if(n<=9)return run<Big<2>>(n,lo,hi,seconds,limit,shortcut,dense5);
        if(n<=11)return run<Big<3>>(n,lo,hi,seconds,limit,shortcut,dense5);
        if(n<=13)return run<Big<4>>(n,lo,hi,seconds,limit,shortcut,dense5);
        if(n<=16)return run<Big<6>>(n,lo,hi,seconds,limit,shortcut,dense5);
        if(n<=19)return run<Big<9>>(n,lo,hi,seconds,limit,shortcut,dense5);
        return run<Big<13>>(n,lo,hi,seconds,limit,shortcut,dense5);
    }catch(const exception&e){cerr<<"ERROR: "<<e.what()<<endl;return 1;}
}
