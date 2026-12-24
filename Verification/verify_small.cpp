// g++ -O3 -std=c++17 verify_small.cpp -o small && ./small
// Bounds for free Malcev, Malcev with h = 0, and Lie with h = 0.
// The lower bounds use the seven- and three-dimensional cross products.
// All coordinates are modulo 251. No floating point operations are used.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;

constexpr int P = 251, N = 7, top = (1<<N)-1;
int inv[P];
int norm(int a) { return (a%P+P)%P; }
using Row = vector<pair<int,int>>;
void add(Row& r,const Row& s,int c=1) {
    for (auto [i,v] : s) r.emplace_back(i,norm(c*v));
}
Row compact(Row r) {
    sort(r.begin(),r.end());
    int k=0;
    for (int i=0; i<(int)r.size();) {
        int j=r[i].first, a=0;
        while(i<(int)r.size() && j==r[i].first) a=norm(a+r[i++].second);
        if(a) r[k++]={j,a};
    }
    r.resize(k); return r;
}
// At most 3500 pivots, each update adds at most 250^2 per coordinate.
struct Matrix {
    vector<vector<int>> piv;
    vector<int> f;
    int rank=0;
    Matrix(int n) : piv(n),f(n) {assert(n<=3500);}
    Row reduce(const Row& r,bool insert=false) {
        fill(f.begin(),f.end(),0);
        for(auto [i,u] : r) f[i]=norm(f[i]+u);
        Row out;
        for(int i=(int)f.size()-1;i>=0;--i) {
            int v=norm(f[i]); if(!v)continue;
            if(!piv[i].empty()) {
                const int *b=piv[i].data();
                int *a=f.data();
                for(int j=0;j<i;++j) a[j]+=(P-v)*b[j];
            } else if(insert) {
                piv[i].resize(i+1);
                for(int j=0;j<=i;++j) piv[i][j]=norm(f[j])*inv[v]%P;
                ++rank;
                return {};
            } else out.emplace_back(i,v);
        }
        return out;
    }
};

struct Word { int letters, l, r; };
vector<Word> words;
vector<int> basis[top+1];
int makeword(int s,int l=-1,int r=-1) {
    int i=(int)words.size();
    words.push_back({s,l,r});
    basis[s].push_back(i); return i;
}
int pop(int s) {return __builtin_popcount((unsigned)s);}
uint64_t key(int i,int j) {return (uint64_t(i)<<32) | uint64_t(j);}
unordered_map<uint64_t,Row> table;
Row operator*(const Row& x,const Row& y) {
    Row out;
    for(auto [i,u]:x) for(auto [j,v]:y) {
        assert(i!=j);
        add(out,table.at(key(min(i,j),max(i,j))), (i<j?1:-1)*u*v%P);
    }
    return compact(out);
}
Row D(const Row& x,const Row& y,const Row& z) {
    Row out=(x*y)*z;
    add(out,(x*z)*y,-1);
    add(out,x*(y*z),2);
    return compact(out);
}
// Enumerate unordered decompositions of s into k disjoint nonempty blocks,
// then all choices of one basis word in each block.
template<int k,class F>void tuples(int s,F fn) {
    array<int,k> t;
    auto rec=[&](auto&& self,int rem,int level)->void{
        if(level==k-1) {
            for(int i:basis[rem]) {t[level]=i; fn(t);}
            return;
        }
        int least=rem&-rem;
        for(int part=(rem-1)&rem;part;part=(part-1)&rem) {
            if(!(part&least)||pop(rem-part)<k-1-level)continue;
            for(int i:basis[part]) {t[level]=i;self(self,rem-part,level+1);}
        }
    };
    if(pop(s)>=k) rec(rec,s,0);
}
int cay[]={0,1,1,3,10,34,120,454};
int quat[]={0,1,1,2,6,14,36,90};
int mal[]={0,1,1,3,10,44,210,1112};
bool lie=false;
int *expected=cay;
void build(int s) {
    if(pop(s)==1){makeword(s);return;}
    vector<pair<int,int>> pairs;
    tuples<2>(s,[&](auto t){pairs.push_back(minmax(t[0],t[1]));});
    sort(pairs.begin(),pairs.end());
    const int n=pairs.size();
    Matrix m(n);
    for(int i=0;i<n;++i) {
        auto [a,b]=pairs[i];table[key(a,b)]={{i,1}};
    }
    // While s is being built, outputs at its root have local pair indices.
    // The inputs of each multiplication already have global indices.
    if(lie) tuples<3>(s,[&](auto t){
        Row a{{t[0],1}},b{{t[1],1}},c{{t[2],1}};
        Row r=(a*b)*c;
        add(r,(b*c)*a);add(r,(c*a)*b);
        m.reduce(r,true);
    });
    if(!lie) tuples<4>(s,[&](auto t){
        sort(t.begin(),t.end());
        do {
            Row a{{t[0],1}},b{{t[1],1}},c{{t[2],1}},d{{t[3],1}};
            Row r=((a*b)*c)*d;
            add(r,((b*c)*d)*a);add(r,((c*d)*a)*b);add(r,((d*a)*b)*c);
            add(r,(a*c)*(b*d),-1);
            m.reduce(r,true);
        }while(next_permutation(t.begin()+1,t.end()));
    });
    if(expected!=mal)tuples<5>(s,[&](auto t){
        sort(t.begin(),t.end());
        do {
            if(t[3]>t[4])continue;
            Row a{{t[0],1}},b{{t[1],1}},c{{t[2],1}},d{{t[3],1}},e{{t[4],1}};
            Row r=D(a*b,c,d)*e;
            add(r,D(a*b,c,e)*d);add(r,D(a*d,b,e)*c);add(r,D(a*e,b,d)*c);
            m.reduce(r,true);
            // Further identities can be omitted for the upper bound at the top.
            if(s==top && n-m.rank==expected[N]) return;
        }while(next_permutation(t.begin(),t.end()));
    });
    vector<int> pos(n,-1);
    for(int i=0;i<n;++i) if(m.piv[i].empty()) {
        auto [a,b]=pairs[i];pos[i]=makeword(s,a,b);
    }
    for(int i=0;i<n;++i) {
        auto [a,b]=pairs[i];Row r=m.reduce({{i,1}});
        for(auto& [id,v]:r) {assert(pos[id]>=0);id=pos[id];}
        table[key(a,b)]=move(r);
    }
    assert(n-m.rank==expected[pop(s)]);
    if((s&(s+1))==0)
        cout<<"degree "<<pop(s)<<"  columns "<<n<<"  rank "<<m.rank<<"  upper "<<n-m.rank<<endl;
}
void evaluate() {
    // e_i x e_j = +/- e_{i XOR j}, oriented Fano lines.
    int tab[8][8]={};
    int lines[][3]={{1,2,3},{1,4,5},{1,7,6},{2,4,6},{2,5,7},{3,4,7},{3,6,5}};
    for(auto t:lines)for(int j=0;j<3;j++){
        int x=t[j],y=t[(j+1)%3],z=t[(j+2)%3];
        assert((x^y)==z);
        tab[x][y]=z;tab[y][x]=-z;
    }
    mt19937 rng(42);
    for(int d=1;d<=N;d++) {
        int s=(1<<d)-1, n=basis[s].size();
        Matrix m(n);vector<int> v(words.size());
        for(int sample=0;sample<35000 && m.rank<n;sample++) {
            for(int i=0;i<d;i++)v[basis[1<<i][0]]=rng()%(lie?3:7)+1;
            for(int i=0;i<(int)words.size();++i) {
                auto [mask,l,r]=words[i];if(mask>s||l<0)continue;
                int x=v[l],y=v[r];
                v[i]=((x<0)^(y<0)?-1:1)*tab[abs(x)][abs(y)];
            }
            Row row; int output=0;
            for(int j=0;j<n;j++) {
                int c=v[basis[s][j]];if(!c)continue;
                if(!output)output=abs(c);
                assert(output==abs(c));
                row.emplace_back(j,c>0?1:P-1);
            }
            m.reduce(row,true);
        }
        cout<<"degree "<<d<<"  evaluation lower "<<m.rank<<endl;
        assert(m.rank==expected[d]);
    }
}
void run(){
    inv[1]=1;
    for(int j=2;j<P;++j)inv[j]=P-inv[P%j]*(P/j)%P;
    for(int n=1;n<=N;++n)
        for(int s=1;s<=top;++s)if(pop(s)==n)build(s);
    if(expected!=mal)evaluate();
}

int main(){
    cout<<"Seven-dimensional cross product"<<endl;
    run();
    table.clear(); words.clear(); for(auto &v:basis)v.clear();
    lie=true;expected=quat;
    cout<<"Three-dimensional cross product"<<endl;
    run();
    table.clear(); words.clear(); for(auto &v:basis)v.clear();
    lie=false;expected=mal;
    cout<<"Malcev upper bounds"<<endl;
    run();
}

