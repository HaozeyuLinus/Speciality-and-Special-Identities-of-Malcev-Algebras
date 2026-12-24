// Optional degree-ten test of the block (-4,2,2,2) modulo 251.
// g++ -O3 -std=c++17 verify_candidate.cpp -o candidate && ./candidate
// No floating point arithmetic, external libraries, or input data.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <random>
#include <utility>
#include <vector>
using namespace std;
constexpr int p=251;
int inv[p];
int mod(int a){return (a%p+p)%p;}
using Row=vector<pair<int,int>>;
void add(Row& u,const Row& v,int c){
    c=mod(c);
    for(auto [i,a]:v)u.emplace_back(i,a*c%p);
}
Row collect(Row u){
    sort(u.begin(),u.end());
    int j=0;
    for(int i=0;i<(int)u.size();){
        int k=u[i].first,a=0;
        while(i<(int)u.size() && u[i].first==k)a=mod(a+u[i++].second);
        if(a)u[j++]={k,a};
    }
    u.resize(j);return u;
}
struct Matrix{
    vector<vector<int>> b;
    vector<Row> small;
    vector<int> v;
    int rank=0;
    Matrix(int n):b(n),small(n),v(n){assert(n<=30000);}
    bool freecol(int i) const{return b[i].empty()&&small[i].empty();}
    Row reduce(const Row& r,bool insert){
        // Each of at most 30000 pivot updates adds at most 250^2 per coordinate.
        fill(v.begin(),v.end(),0);
        for(auto [i,x]:r)v[i]=mod(v[i]+x);
        Row out;
        for(int i=int(v.size())-1;i>=0;i--){
            int x=v[i]%p;if(!x)continue;
            if(!b[i].empty()){
                for(int j=0;j<i;j++)v[j]+=(p-x)*b[i][j];
            }else if(!small[i].empty()){
                for(auto [j,a]:small[i])v[j]+=(p-x)*a;
            }else if(insert){
                int w=inv[x],sz=0;
                for(int j=0;j<=i;j++){v[j]=v[j]%p*w%p;sz+=(v[j]!=0);}
                if(sz*12<i) {
                    for(int j=0;j<=i;j++)if(v[j])small[i].push_back({j,v[j]});
                }else b[i].assign(v.begin(),v.begin()+i+1);
                rank++;return {};
            }else out.push_back({i,x});
        }
        return out;
    }
};
struct Word{int deg,len,odd,a=-1,b=-1;};
struct Test{
    int n,limit;
    vector<int> shape,unit;
    vector<vector<int>> atoms;
    vector<Word> w;
    map<pair<int,int>,Row> table;
    int digit(int s,int i) const {return s/unit[i]%(abs(shape[i])+1);}
    bool sub(int u,int s) const {
        for(int i=0;i<(int)shape.size();i++)if(digit(u,i)>digit(s,i))return false;
        return true;
    }
    int sign(int x,int y)const{return w[x].odd && w[y].odd ? -1:1;}
    Row mul(const Row& a,const Row& b){
        Row out;
        for(auto [i,c]:a)for(auto [j,e]:b){
            if(i==j&&!w[i].odd)continue;
            add(out,table.at(minmax(i,j)),c*e*(i>j?-sign(i,j):1));
        }
        return collect(move(out));
    }


    void make(int s,int length,int odd,int a,int b){
        atoms[s].push_back(w.size());w.push_back({s,length,odd,a,b});
    }
    // In the order (x,a,b,c), x is odd and a,b,c are even.
    // This is one superized summand. Alternating the four x slots
    // multiplies its value by 4! in the signed presentation.
    void printed_polynomial(Matrix& top){
        auto letterrow=[&](int i){return Row{{atoms[unit[i]][0],1}};};
        const Row x=letterrow(0), a=letterrow(1), b=letterrow(2), c=letterrow(3);
        auto parity=[&](const Row& u){return u.empty()?0:w[u.front().first].odd;};
        auto jac=[&](const Row& u,const Row& v,const Row& t){
            int i=parity(u),j=parity(v),k=parity(t);
            Row r=mul(mul(u,v),t);
            add(r,mul(mul(v,t),u),(i*(j+k))%2?-1:1);
            add(r,mul(mul(t,u),v),(k*(i+j))%2?-1:1);
            return collect(move(r));
        };
        auto D=[&](const Row& u,const Row& v,const Row& t){
            Row r=jac(u,v,t);
            add(r,mul(u,mul(v,t)),3);
            return collect(move(r));
        };
        const Row bc=mul(b,c);
        Row phi=D(bc,bc,x);
        add(phi,D(b,mul(x,c),bc),-1);
        phi=collect(move(phi));
        assert(!phi.empty());
        Row h=jac(D(mul(phi,x),x,a),a,x);
        add(h,jac(D(mul(phi,a),x,a),x,x),1);
        h=collect(move(h));
        const Row result=top.reduce(h,false);
        cout<<"phi_support="<<phi.size()<<" before_final_reduction="<<h.size()
            <<" after_final_reduction="<<result.size()<<endl;
        assert(result.empty());
    }
    void build(int s){
        int length=0,odd=0;
        for(int i=0;i<(int)shape.size();i++){
            length+=digit(s,i);if(shape[i]<0)odd^=digit(s,i)&1;
        }
        if(length==1){make(s,1,odd,-1,-1);return;}
        vector<pair<int,int>> pairs;
        for(int r=1;r<s;r++)if(sub(r,s))
            for(int i:atoms[r])for(int j:atoms[s-r])
                if(i<j||(i==j&&w[i].odd))pairs.emplace_back(i,j);
        sort(pairs.begin(),pairs.end());
        int m=pairs.size();Matrix M(m);
        for(int i=0;i<m;i++)table[pairs[i]]={{i,1}};
        auto relation=[&](int a,int b,int c,int d){
            Row r;
            auto e=[](int i){return Row{{i,1}};};
            add(r,mul(mul(e(a),e(c)),mul(e(b),e(d))),sign(b,c));
            int f=-1;
            for(int j=0;j<4;j++){
                add(r,mul(mul(mul(e(a),e(b)),e(c)),e(d)),f);
                f*=sign(a,b)*sign(a,c)*sign(a,d);
                int t=a;a=b;b=c;c=d;d=t;
            }
            M.reduce(r,true);
        };


        array<int,4> v;
        auto rec=[&](auto&&self,int rem,int level,int lo)->void{
            if(!rem)return;
            if(level==3){
                for(int a:atoms[rem])if(a>=lo){
                    v[3]=a;auto u=v;
                    do{relation(u[0],u[1],u[2],u[3]);}
                    while(next_permutation(u.begin()+1,u.end()));
                }
                return;
            }
            for(int r=1;r<rem;r++)if(sub(r,rem))
                for(int i:atoms[r])if(i>=lo){
                    v[level]=i;self(self,rem-r,level+1,i);
                }
        };
        rec(rec,s,0,0);
        vector<int> new_id(m,-1);
        for(int i=0;i<m;i++)if(M.freecol(i)){
            auto [a,b]=pairs[i];new_id[i]=w.size();make(s,length,odd,a,b);
        }
        if(s==limit){printed_polynomial(M);return;}
        for(int i=0;i<m;i++){
            Row r=M.reduce({{i,1}},false);
            for(auto& t:r){t.first=new_id[t.first];assert(t.first>=0);}
            table[pairs[i]]=move(r);
        }
    }
    int letter(int i)const{
        return find(unit.begin(),unit.end(),w[i].deg)-unit.begin();
    }
    // Supercommutators in the tensor algebra, two bits per letter.
    void associative(Matrix& M){
        vector<Row> ev(w.size());map<int,Row> tests;
        for(int t=0;t<(int)w.size();t++){
            auto [s,l,o,a,b]=w[t];
            if(a<0){ev[t]={{letter(t),1}};continue;}
            Row out;
            for(auto [i,u]:ev[a])for(auto [j,v]:ev[b]){
                out.push_back({(i<<(2*w[b].len))+j,u*v%p});
                out.push_back({(j<<(2*w[a].len))+i,mod(-sign(a,b)*u*v)});
            }
            ev[t]=collect(move(out));
        }
        int j=0;
        for(int t:atoms[limit]){
            for(auto [k,x]:ev[t])tests[k].push_back({j,x});
            j++;
        }
        for(auto& entry:tests)M.reduce(entry.second,true);
    }


    // Seven-dimensional cross product tensored with an exterior algebra.
    // A basis symbol is (exterior monomial mask << 3) + Fano index.
    void octonions(Matrix& M,int goal){
        int tab[8][8]={};
        int lines[][3]={{1,2,3},{1,4,5},{1,7,6},{2,4,6},{2,5,7},{3,4,7},{3,6,5}};
        for(auto t:lines)for(int j=0;j<3;j++){
            int x=t[j],y=t[(j+1)%3],z=t[(j+2)%3];
            tab[x][y]=z;tab[y][x]=-z;
        }
        mt19937 rng(2026);
        vector<Row> ev(w.size());
        for(int trial=0;trial<250 && M.rank<goal;trial++){
            int tag=0;
            for(int i=0;i<(int)shape.size();i++){
                Row in;int used=0;
                for(int j=0;j<(shape[i]<0?-shape[i]:4);j++){
                    int a;
                    do{a=1+rng()%7;}while(used&(1<<a));
                    used|=1<<a;
                    int mask=(shape[i]<0?(1<<tag++):0);
                    in.push_back({(mask<<3)+a,1+int(rng()%(p-1))});
                }
                ev[atoms[unit[i]][0]]=in;
            }
            for(int t=0;t<(int)w.size();t++){
                int a=w[t].a,b=w[t].b;if(a<0)continue;
                Row r;
                for(auto [i,x]:ev[a])for(auto [j,y]:ev[b]){
                    int u=i>>3,v=j>>3,k=tab[i&7][j&7];
                    if((u&v)||!k)continue;
                    int z=mod(x*y*(k>0?1:-1));
                    for(int m=u;m;m&=m-1)
                        if(__builtin_parity(((m&-m)-1)&v))z=p-z;
                    r.push_back({((u|v)<<3)+abs(k),z});
                }
                ev[t]=collect(move(r));
            }
            Row rows[8];int j=0;
            for(int t:atoms[limit]){
                for(auto [i,x]:ev[t]){
                    assert((i>>3)==(1<<tag)-1);
                    rows[i&7].push_back({j,x});
                }
                j++;
            }
            for(auto& row:rows)M.reduce(row,true);
        }
    }
    void run(vector<int> prof,int want,int gap){
        shape=prof;n=0;int r=1;
        for(int x:shape){
            unit.push_back(r);r*=abs(x)+1;n+=abs(x);
            cout<<x<<" ";
        }
        cout<<flush;assert(shape.size()<=4 && n<=10);
        limit=r-1;atoms.resize(r);
        for(int s=1;s<=limit;s++)build(s);
        const int m=atoms.back().size();
        Matrix M(m);associative(M);
        cout<<" upper="<<m<<" tensor="<<M.rank<<flush;
        octonions(M,want-gap);
        cout<<" joint="<<M.rank<<" gap="<<m-M.rank<<endl;
        assert(m==want&&m-M.rank==gap);
    }
};
int main(){
    for(int i=1;i<p;i++)inv[i]=i==1?1:p-p/i*inv[p%i]%p;
    Test().run({-4,2,2,2},2029,0);
}
