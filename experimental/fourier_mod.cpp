// Independent symmetric roots-of-unity coefficient extraction.
// Based on the general technique in McKay (1983), Lemma 1.3.
// No residual-score recurrence or original engine is used.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using U=uint64_t;
U q;
U mul(U a,U b){return (a*b)%q;} // q<=2^31-1 ensures no overflow
U powmod(U a,U k){U v=1;while(k){if(k&1)v=mul(v,a);a=mul(a,a);k>>=1;}return v;}
bool prime(U p){if(p<2)return false;for(U d=2;d*d<=p;++d)if(p%d==0)return false;return true;}
vector<int> prime_factors(int m){vector<int> out;for(int p=2;p*p<=m;++p)if(m%p==0){out.push_back(p);while(m%p==0)m/=p;}if(m>1)out.push_back(m);return out;}
U root(int m){
    if(m==1)return 1;
    auto factors=prime_factors(m);
    for(U g=2;g<q;++g){
        U u=powmod(g,(q-1)/m);
        bool ok=true;for(int p:factors)if(powmod(u,m/p)==1)ok=false;
        if(ok&&powmod(u,m)==1)return u;
    }
    throw runtime_error("no root found");
}
struct Filter{
    int n,m;
    vector<U> roots,inv,bucket;
    vector<vector<U>> Q;
    vector<int> assigned;
    U omega,leaves=0,cap;
    Filter(int n_,U cap_):n(n_),m(4*(n_-1)+1),roots(m),inv(n+1),bucket(m),Q(m,vector<U>(m)),assigned(n),cap(cap_){
        omega=root(m);roots[0]=1;
        for(int j=1;j<m;++j)roots[j]=mul(roots[j-1],omega);
        for(int j=1;j<=n;++j)inv[j]=powmod(j,q-2);
        for(int i=0;i<m;++i)for(int j=0;j<m;++j){
            U s=(powmod(roots[i],3)+mul(roots[i],roots[j])+powmod(roots[j],3))%q;
            Q[i][j]=mul(s,s);
        }
    }
    void dfs(int k,int prev,int run,int residue,U value,U mult){
        if(k==n){
            if(cap&&++leaves>cap)throw runtime_error("multiset budget exhausted");
            if(!cap)++leaves;
            bucket[residue]=(bucket[residue]+mul(value,mult))%q;return;
        }
        for(int j=(k==0?0:prev);j<m;++j){
            U next=value;
            for(int i=0;i<k;++i)next=mul(next,Q[j][assigned[i]]);
            // A zero product has only zero descendants, so no contribution is lost.
            if(!next)continue;
            int r=(k>0&&j==prev)?run+1:1;
            assigned[k]=j;
            dfs(k+1,j,r,(residue+j)%m,next,mul(mult,inv[r]));
        }
    }
    void run(){
        U fac=1;for(int i=2;i<=n;++i)fac=mul(fac,i);
        dfs(0,0,0,0,1,fac);
        U normalize=powmod(powmod(m,n),q-2);
        U total=0;
        for(int p=2*(n-1);p<=3*(n-1);++p){
            U v=0;
            for(int s=0;s<m;++s){
                int k=(m-(p*s)%m)%m;
                v=(v+mul(bucket[s],roots[k]))%q;
            }
            v=mul(v,normalize);total=(total+v)%q;
            cout<<"n="<<n<<" score="<<p<<" residue="<<v<<" mod="<<q<<"\n";
        }
        cout<<"TOTAL "<<total<<" mod="<<q<<"\n";
        cerr<<"root_order="<<m<<" nonzero_multisets="<<leaves<<"\n";
    }
};
int main(int argc,char**argv){
    if(argc<3||argc>4){cerr<<"usage: fourier_mod n prime [max_nonzero_multisets]\n";return 2;}
    try{
        int n=stoi(argv[1]);q=stoull(argv[2]);U cap=argc==4?stoull(argv[3]):5000000;
        int m=4*(n-1)+1;
        if(n<1||n>23||q>2147483647||q<=U(n)||!prime(q)||(q-1)%m)
            throw invalid_argument("require 1<=n<=23 and prime n<q<=2^31-1, q=1 mod 4(n-1)+1");
        Filter(n,cap).run();
    }catch(const exception&e){cerr<<"ERROR: "<<e.what()<<endl;return 1;}
}
