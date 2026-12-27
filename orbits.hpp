// Signed numerator orbits and exact isomorphism of positive supports.
#pragma once
#ifdef NDEBUG
#error assertions required
#endif
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
using namespace std;
constexpr int M=18;
using Mask=unsigned;
using Graph=array<Mask,M>;
using Perm=array<int,M>;
using Colors=array<uint64_t,M>;
thread_local int n=17;
int low(Mask u){return __builtin_ctz(u);}
int size_of(Mask u){return __builtin_popcount(u);}
Mask bit(int i){return 1u<<i;}
int pair_id(int i,int j){return min(i,j)*M+max(i,j);}
void check(bool ok,const char *s){if(!ok)throw runtime_error(s);}

uint64_t mix(uint64_t h){
    h^=h>>30; h*=0xbf58476d1ce4e5b9ULL;
    h^=h>>27; h*=0x94d049bb133111ebULL;
    return h^(h>>31);
}
struct Labels {
    Colors c{};
    uint64_t hash=0;
    explicit Labels(const Graph &g){
        for(int i=0;i<n;++i)c[i]=mix(size_of(g[i])+1);
        for(int r=0;r<3;++r){
            Colors next{};
            for(int i=0;i<n;++i){
                uint64_t h=33*c[i];
                for(Mask v=g[i];v;v&=v-1)h+=c[low(v)];
                next[i]=mix(h);
            }
            c=next;
        }
        for(int i=0;i<n;++i)hash+=c[i];
    }
};

// Labels are necessary conditions only. Every pair of vertices is checked.
// With out == nullptr, stop at the first exact abstract graph isomorphism.
bool maps(const Graph &a,const Labels &ca,const Graph &b,const Labels &cb,vector<Perm>* out){
    Mask allowed[M]{};
    bool all_single=true;
    for(int i=0;i<n;++i){
        for(int j=0;j<n;++j)if(ca.c[i]==cb.c[j])allowed[i]|=bit(j);
        if(!allowed[i])return false;
        if(size_of(allowed[i])!=1)all_single=false;
    }
    // No nontrivial automorphism can preserve singleton colour classes.
    if(out && &a==&b && all_single)return false;
    Perm p{};
    auto search=[&](auto &self, Mask left, Mask free, const Mask *choices, bool changed)->bool{
        if(!left){
            if(!out)return true;
            if(changed)out->push_back(p);
            return false;
        }
        int best=M+1,x=-1;
        for(Mask u=left;u;u&=u-1){
            int i=low(u),ct=size_of(choices[i]&free);
            if(!ct)return false;
            if(ct<best){best=ct;x=i;}
        }
        left^=bit(x);
        for(Mask v=choices[x]&free;v;v&=v-1){
            int y=low(v);
            p[x]=y;
            Mask sub[M];
            for(Mask u=left;u;u&=u-1){
                int i=low(u);
                sub[i]=choices[i]&((a[x]&bit(i)) ? b[y]:~b[y]);
            }
            if(self(self,left,free^bit(y),sub,changed||x!=y))return true;
        }
        return false;
    };
    return search(search,bit(n)-1,bit(n)-1,allowed,false);
}

struct Orbits {
    const Graph &g;
    vector<Perm> nonidentity;
    int cap[M]{}, edges[M]{};
    uint64_t columns=0;
    Orbits(const Graph &graph,const Labels &lab):
        Orbits(graph,lab,[](const int*,int,int){}){}
    template<class Emit>
    Orbits(const Graph &graph,const Labels &lab,Emit emit):g(graph){
        Mask active=0;
        for(int x=0;x<n;++x){
            cap[x]=size_of(g[x])-4;
            if(cap[x])active|=bit(x);
        }
        maps(g,lab,g,lab,&nonidentity);
        visit(active,0,0,emit);
    }
    bool minimal(int k) const {
        for(const Perm &p:nonidentity){
            int image[M];
            for(int i=0;i<k;++i)image[i]=pair_id(p[edges[i]/M],p[edges[i]%M]);
            sort(image,image+k);
            if(lexicographical_compare(image,image+k,edges,edges+k))return false;
        }
        return true;
    }
    // Pair the first unfinished vertex with nondecreasing partners.
    template<class Emit>
    void visit(Mask active,int start,int k,Emit &emit){
        if(!active){
            if(!minimal(k))return;
            ++columns;
            emit(edges,k,1);
            return;
        }
        int i=low(active);
        Mask choices=(active^bit(i)) & ~g[i] & ~(bit(start)-1);
        --cap[i];
        if(!cap[i])active^=bit(i);
        for(;choices;choices&=choices-1){
            int j=low(choices),e=i*M+j;
            edges[k]=e;
            --cap[j];
            visit(cap[j]?active:active^bit(j),cap[i]?j:0,k+1,emit);
            ++cap[j];
        }
        ++cap[i];
    }
};


using Bits = array<uint64_t,3>;
int edge(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
Bits pack(const Graph&g){
    Bits a{};
    for(int j=1;j<n;j++)for(Mask u=g[j]&(bit(j)-1);u;u&=u-1){
        auto t=edge(low(u),j);
        a[t/64]|=uint64_t(1)<<(t%64);
    }
    return a;
}
Graph unpack(const Bits&a){
    Graph g{};
    for(int j=1;j<n;j++){
        int t=j*(j-1)/2;
        uint64_t v=a[t/64]>>(t%64);
        if((t%64)+j>64)v|=a[t/64+1]<<(64-(t%64));
        g[j]=v&(bit(j)-1);
        for(Mask m=g[j];m;m&=m-1)g[low(m)]|=bit(j);
    }
    return g;
}
vector<Perm> identify(const Graph&from,const Graph&to){
    vector<Perm> p;
    if(from==to){
        Perm id{};for(int i=0;i<n;i++)id[i]=i;
        p.push_back(id);
    }
    Labels a(from),b(to);
    if(a.hash==b.hash)maps(from,a,to,b,&p);
    return p;
}
} // namespace
