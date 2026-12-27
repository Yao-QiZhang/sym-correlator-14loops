// Fast bulk square reconstruction. Each support is decoded once. Lower
// supports live in hash buckets, with exact adjacency tests for every hit.
#include "orbits.hpp"
#include <atomic>
#include <chrono>
#include <cstring>
#include <numeric>
#include <thread>
#include <zstd.h>

namespace {
using B=uint8_t;using I=uint32_t;using U=uint64_t;
using Word=array<uint16_t,12>;  // positive pair IDs; zero pads the tail
struct Term {
    Word e{};
    int c=0;                     // eighths
    bool operator<(const Term&t)const{return e<t.e;}
};
using Terms=vector<Term>;
int order(int i,int j){return pair_id(i,j);}
struct Frame {U pos;I size;};
struct File {
    ifstream input;
    vector<B> zip,raw;
    explicit File(const string&name):input(name,ios::binary){check(input.good(),"missing archive");}
    void read(Frame h){
        zip.resize(h.size);input.seekg(h.pos);input.read((char*)zip.data(),h.size);
        check(input.good(),"short read");
        size_t z=ZSTD_getFrameContentSize(zip.data(),zip.size());
        check(z&&z<=(128<<20),"oversized frame");raw.resize(z);
        check(ZSTD_decompress(raw.data(),z,zip.data(),h.size)==z,"bad frame");
    }
};
struct Bucket {
    vector<B> data;
    vector<I> addr;
    void init(vector<B>& source){
        data.swap(source);
        size_t count=0;
        auto visit=[&](auto callback){
            size_t i=0;
            while(i<data.size()){
                check(i+29<=data.size(),"record header");
                I len;memcpy(&len,&data[i+24],4);
                callback(I(i));i+=29+size_t(len)*(2+data[i+28]);
            }
            check(i==data.size(),"record length");
        };
        visit([&](I){count++;});
        size_t cap=2;while(cap<2*count)cap*=2;addr.resize(cap);
        visit([&](I offset){
            Bits b;memcpy(&b,&data[offset],24);
            U h=Labels(unpack(b)).hash;
            I j=I(h>>14)&(cap-1);
            while(addr[j])j=(j+1)&(cap-1);
            addr[j]=offset+1;
        });
    }
};
struct Library{
    vector<Bucket> index[2];
    int u[153]{},v[153]{};
    Library(){
        for(int j=1;j<18;j++)for(int i=0;i<j;i++){
            int a=edge(i,j);u[a]=i;v[a]=j;
        }
    }
    void init(int size,const string&path,const vector<Frame>&src,int workers){
        if(src.empty())return;
        check(src.size()==16384,"parent buckets");
        auto&tab=index[size-16];tab.resize(src.size());
        atomic<size_t> next{0};
        vector<thread> jobs;
        for(int k=0;k<workers;k++)jobs.emplace_back([&]{
            n=size;File f(path);
            for(size_t j;(j=next++)<src.size();){
                f.read(src[j]);tab[j].init(f.raw);
            }
        });
        for(auto&t:jobs)t.join();
    }
    // Transport all labelled terms in an arbitrary stored representative.
    // Subsequent orbit filtering happens on the requested upper support.
    void lookup(const Graph&g,const Perm&dest,const Word&extra,int s,Terms&result)const{
        Labels lab(g);
        auto&b=index[n-16].at(lab.hash&16383);
        I mask=b.addr.size()-1;
        for(I j=(lab.hash>>14)&mask;b.addr[j];j=(j+1)&mask){
            auto rec=b.data.data()+b.addr[j]-1;
            Bits bits;memcpy(&bits,rec,24);
            Graph h=unpack(bits);
            Labels src(h);
            if(src.hash!=lab.hash)continue;
            vector<Perm> ids;
            if(h==g){Perm id{};iota(id.begin(),id.end(),0);ids.push_back(id);}
            maps(h,src,g,lab,&ids);
            if(ids.empty())continue;
            I count;memcpy(&count,rec+24,4);int k=rec[28];
            check(k+s<=12,"signed degree");
            for(auto&p:ids){
                for(int i=0;i<n;i++)p[i]=dest[p[i]];
                const B*ptr=rec+29;
                for(I i=0;i<count;i++){
                    int16_t c;memcpy(&c,ptr,2);ptr+=2;
                    Term t{extra,c};
                    for(int a=0;a<k;a++,ptr++)t.e[s+a]=order(p[u[*ptr]],p[v[*ptr]]);
                    sort(t.e.begin(),t.e.begin()+s+k);
                    result.push_back(t);
                }
            }
            return;
        }
    }
};
bool connected(const Graph&g,Mask m){
    Mask seen=m&-m;
    for(Mask x=seen;x;){
        int i=low(x);x^=bit(i);
        Mask a=g[i]&m&~seen;seen|=a;x|=a;
    }
    return seen==m;
}
int hub(const Graph&g){
    for(int i=0;i<n;i++){
        auto r=g[i];if(size_of(r)!=4)continue;
        auto q=r;while(q&&size_of(g[low(q)]&r)==2)q&=q-1;
        if(!q&&connected(g,(bit(n)-1)^(r|bit(i))))return i;
    }
    return -1;
}
void inherit(const Library&db,const Graph&g,const Perm&dst,const Word&extra,int s,Terms&out){
    int u=n==16?-1:hub(g);
    if(u<0){check(n==16||n==17,"missing square");db.lookup(g,dst,extra,s,out);return;}
    Mask r=g[u];
    int a=low(r),c=low((r^bit(a))&~g[a]);
    int b=low(r^bit(a)^bit(c)),d=low(r^bit(a)^bit(b)^bit(c));
    Graph p{};Perm to{};
    auto down=[&](int i){return i-(i>u);};
    for(int i=0;i<n;i++)if(i!=u){
        p[down(i)]=(g[i]&(bit(u)-1))|((g[i]>>(u+1))<<u);
        to[down(i)]=dst[i];
    }
    // A numerator must cancel at least one inserted diagonal. A rim vertex
    // with degree four cannot lose a net positive incident edge.
    bool ac=size_of(g[a])>4&&size_of(g[c])>4;
    bool bd=size_of(g[b])>4&&size_of(g[d])>4;
    --n;
    auto step=[&](int i,int j,int k,int l){
        auto w=extra;w[s]=order(dst[i],dst[j]);
        int x=down(k),y=down(l);
        p[x]|=bit(y);p[y]|=bit(x);
        inherit(db,p,to,w,s+1,out);
        p[x]^=bit(y);p[y]^=bit(x);
    };
    if(ac)step(a,c,b,d);
    if(bd)step(b,d,a,c);
    if(ac&&bd){
        auto w=extra;w[s]=order(dst[a],dst[c]);w[s+1]=order(dst[b],dst[d]);
        inherit(db,p,to,w,s+2,out);
    }
    ++n;
}
void normalize(Terms&rows,const Graph&g,int k){
    if(rows.empty())return;
    Labels lab(g);vector<Perm> sym;maps(g,lab,g,lab,&sym);
    if(!sym.empty())for(auto&t:rows){
        Word orig=t.e;
        for(auto&p:sym){
            Word w{};
            for(int j=0;j<k;j++)w[j]=order(p[orig[j]/M],p[orig[j]%M]);
            sort(w.begin(),w.begin()+k);t.e=min(t.e,w);
        }
    }
    sort(rows.begin(),rows.end());
    rows.erase(unique(rows.begin(),rows.end(),[](const Term&a,const Term&b){
        if(a.e!=b.e)return false;
        check(a.c==b.c,"inconsistent square images");return true;
    }),rows.end());
}
struct Stats {
    U supports=0,terms=0,nz=0,hist[1025]{};
    void write(const Graph&g,const Term&t,int k,bool print){
        ++terms;nz+=(t.c!=0);check(abs(t.c)<=512,"coefficient range");hist[512+t.c]++;
        if(!print)return;
        int den=8/gcd(abs(t.c),8);
        cout<<t.c/(8/den);if(den>1)cout<<'/'<<den;cout<<'\t';
        for(int i=0;i<n;i++)for(Mask a=g[i]&~(bit(i+1)-1);a;a&=a-1)
            cout<<char(97+i)<<char(97+low(a));
        cout<<'\t';if(!k)cout<<'-';
        for(int i=0;i<k;i++)cout<<char(97+t.e[i]/M)<<char(97+t.e[i]%M);
        cout<<'\n';
    }
    void process(const Library&db,const vector<B>&data,bool all,bool print,int mu){
        Perm id{};iota(id.begin(),id.end(),0);
        Bits b{};Terms rows;
        for(size_t i=0;i<data.size();){
            int z=data[i]>=153?data[i++]-151:1;
            check(i+z<=data.size(),"support boundary");
            while(z--){
                int e=data[i++];check(e<n*(n-1)/2,"edge number");b[e/64]^=U(1)<<(e%64);
            }
            int k=-2*n;for(auto v:b)k+=__builtin_popcountll(v);
            if(mu!=-1&&mu!=k)continue;
            ++supports;
            auto g=unpack(b);
            rows.clear();inherit(db,g,id,Word{},0,rows);normalize(rows,g,k);
            if(!all){for(auto&t:rows)write(g,t,k,print);continue;}
            size_t idx=0;
            Orbits o(g,Labels(g),[&](const int*e,int m,int){
                check(m==k,"numerator degree");
                Term t{};copy(e,e+k,t.e.begin());
                if(idx<rows.size()&&rows[idx].e==t.e)t.c=rows[idx++].c;
                write(g,t,k,print);
            });
            check(idx==rows.size()&&o.columns,"invalid inherited term");
        }
    }
};
// Insert into a square face or across one shared edge. For distinct marked
// sites only the lower signed stabilizer may identify two insertions.
struct Site {
    int a,b,c,d;bool both;
    Mask rim() const{return bit(a)|bit(b)|bit(c)|bit(d);}
    Graph expand(const Graph&g)const{
        int u=n-1;
        Graph h=g;
        if(!both){h[a]^=bit(c);h[c]^=bit(a);}
        h[u]=rim();
        for(auto j:{a,b,c,d})h[j]|=bit(u);
        return h;
    }
};
vector<Site> sites(const Graph&g){
    vector<Site> q;q.reserve(32);
    for(int a=0;a<n;a++)for(int c=a+1;c<n;c++){
        auto common=g[a]&g[c];if(!(common&(common-1)))continue;
        if(g[a]&bit(c)){
            int b=low(common),d=low(common&(common-1));
            check(size_of(common)==2&&!(g[b]&bit(d)),"non-facial triangle");
            q.push_back({a,b,c,d,false});continue;
        }
        for(auto p=common;p;p&=p-1)for(auto t=p&(p-1);t;t&=t-1){
            int b=low(p),d=low(t);
            if((g[b]&bit(d))||pair_id(a,c)>pair_id(b,d))continue;
            Site s{a,b,c,d,true};
            if(connected(g,(bit(n)-1)^s.rim()))q.push_back(s);
        }
    }
    return q;
}

// Cheap invariant comparisons discard most centres. Equal colours still
// require exact rooted comparison, including all repeated numerator edges.
Mask tied(const Graph&h){
    auto colour=[&](int i){
        U z=0;
        for(auto m=h[i];m;m&=m-1)z+=U(1)<<(3*size_of(h[low(m)]));
        return z;
    };
    Mask candidates=0;U key=colour(n-1);
    for(int i=0;i<n-1;i++){
        auto a=h[i];if(size_of(a)!=4)continue;
        Mask m=a;while(m&&size_of(h[low(m)]&a)==2)m&=m-1;
        if(m)continue;
        U c=colour(i);
        if(c<key)return 0;
        if(c==key)candidates|=bit(i);
    }
    if(candidates){
        Labels l(h);
        for(auto v=candidates;v;v&=v-1){
            int i=low(v);
            if(l.c[i]<l.c[n-1])return 0;
            if(l.c[i]!=l.c[n-1])candidates^=bit(i);
        }
    }
    return candidates|bit(n-1);
}
using Code=array<B,153>;
Code root_key(const Graph&h,const Term&t,int k,int root){
    B mat[M][M]{};
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)mat[i][j]=B((h[i]>>j)&1);
    for(int j=0;j<k;j++){
        int a=t.e[j]/M,b=t.e[j]%M;
        mat[a][b]+=2;mat[b][a]+=2;
    }
    Code best;best.fill(255);
    auto search=[&](auto&self,Perm colour,int groups)->void{
        Perm p{};iota(p.begin(),p.end(),0);
        while(true){
            array<array<I,M+1>,M> desc{};
            for(int i=0;i<n;i++){
                desc[i][0]=colour[i];
                for(int j=0;j<n;j++)desc[i][1+colour[j]]+=mat[i][j];
            }
            sort(p.begin(),p.begin()+n,[&](int a,int b){return desc[a]<desc[b];});
            int num=1;colour[p[0]]=0;
            for(int i=1;i<n;i++){
                num+=desc[p[i-1]]!=desc[p[i]];
                colour[p[i]]=num-1;
            }
            if(num==groups)break;
            groups=num;
        }
        if(groups==n){
            Code code{};int pos=0;
            for(int i=1;i<n;i++)for(int j=0;j<i;j++)code[pos++]=mat[p[i]][p[j]];
            best=min(best,code);return;
        }
        int q=0;while(colour[p[q]]!=colour[p[q+1]])++q;
        int cell=colour[p[q]];
        for(;q<n&&colour[p[q]]==cell;q++){
            Perm v=colour;v[p[q]]=groups;self(self,v,groups+1);
        }
    };
    Perm colour{};colour.fill(1);colour[root]=0;
    search(search,colour,2);return best;
}
bool canonical_hub(const Graph&h,const Term&t,int k,Mask ties){
    auto key=root_key(h,t,k,n-1);
    for(auto v=ties^bit(n-1);v;v&=v-1)
        if(root_key(h,t,k,low(v))<key)return false;
    return true;
}
template<class F>void lift(const Graph&g,const Terms&rows,int k,F emit){
    vector<Perm> sym;
    Labels lab(g);maps(g,lab,g,lab,&sym);
    auto q=sites(g);
    vector<vector<I>> stabilizers;
    if(!sym.empty()){
        stabilizers.resize(rows.size());
        for(size_t j=0;j<rows.size();j++){
            auto e=rows[j].e;
            for(I i=0;i<sym.size();i++){
                auto&p=sym[i];
                Word w{};
                for(int a=0;a<k;a++)w[a]=pair_id(p[e[a]/M],p[e[a]%M]);
                sort(w.begin(),w.begin()+k);
                if(w==e)stabilizers[j].push_back(i);
            }
        }
    }
    ++n;
    Terms upper;upper.reserve(rows.size());
    for(auto s:q){
        auto h=s.expand(g);Mask ties=tied(h);if(!ties)continue;
        int m=k+1+s.both;check(m<=12,"excess degree");
        upper.clear();
        for(size_t j=0;j<rows.size();j++){
            bool minimal=true;
            if(!sym.empty())for(I i:stabilizers[j]){
                auto&p=sym[i];
                if((bit(p[s.a])|bit(p[s.b])|bit(p[s.c])|bit(p[s.d]))<s.rim()){
                    minimal=false;break;
                }
            }
            if(!minimal)continue;
            Term t=rows[j];
            t.e[k]=pair_id(s.b,s.d);if(s.both)t.e[k+1]=pair_id(s.a,s.c);
            for(int i=k;i<m;i++)for(int a=i;a>0&&t.e[a]<t.e[a-1];--a)swap(t.e[a],t.e[a-1]);
            if(ties!=bit(n-1)&&!canonical_hub(h,t,m,ties))continue;
            upper.push_back(t);
        }
        if(!upper.empty())emit(h,upper,m);
    }
    --n;
}

void forward(const vector<B>&raw,int source,int target,Stats&stats,bool print,int mu){
    n=source;
    static thread_local int ids[153]{};
    for(int j=1;j<n;j++)for(int i=0;i<j;i++)ids[edge(i,j)]=pair_id(i,j);
    Terms rows;
    auto write=[&](const Graph&g,const Terms&a,int k){
        if(mu<0||mu==k){
            stats.supports++;
            for(const auto&t:a)stats.write(g,t,k,print);
        }
    };
    for(size_t pos=0;pos<raw.size();){
        check(pos+29<=raw.size(),"record header");
        Bits bits;I count;
        memcpy(&bits,&raw[pos],24);memcpy(&count,&raw[pos+24],4);
        int k=raw[pos+28];pos+=29;
        check(k<=11&&pos+size_t(count)*(k+2)<=raw.size(),"bucket length");
        if(mu>=0&&(mu<k+target-source||mu>k+2*(target-source))){
            pos+=size_t(count)*(k+2);continue;
        }
        rows.clear();rows.reserve(count);
        for(I i=0;i<count;i++){
            int16_t c;memcpy(&c,&raw[pos],2);pos+=2;
            Term t{};t.c=c;
            for(int a=0;a<k;a++)t.e[a]=ids[raw[pos++]];
            sort(t.e.begin(),t.e.begin()+k);rows.push_back(t);
        }
        auto g=unpack(bits);
        if(target==source+1)lift(g,rows,k,write);
        else lift(g,rows,k,[&](const Graph&h,const Terms&a,int m){lift(h,a,m,write);});
    }
}
}
int main(int argc,char**argv){
    try{
        ios::sync_with_stdio(false);
        check(argc==7,"archive, order, workers, include-zero, print, mu");
        string path=argv[1];int size=stoi(argv[2]),workers=stoi(argv[3]);
        bool all=stoi(argv[4]),print=stoi(argv[5]);int mu=stoi(argv[6]);
        check(workers>=1&&workers<=64&&(!print||workers==1)&&size>=16&&size<=18,"options");
        vector<Frame> frames[3];int part;Frame f;
        while(cin>>part>>f.pos>>f.size){
            check(part>=0&&part<3,"stream number");
            frames[part].push_back(f);
        }
        bool up=frames[2].empty();
        check(cin.eof()&&(!up||(!all&&size>=17&&(!frames[0].empty()||!frames[1].empty()))),"empty selection");
        auto start=chrono::steady_clock::now();
        auto sec=[&]{return chrono::duration<double>(chrono::steady_clock::now()-start).count();};
        Library lib;if(!up)for(int i=0;i<2;i++)lib.init(i+16,path,frames[i],workers);
        cerr<<"index_seconds "<<sec()<<endl;
        if(print)cout<<"coefficient\tpositive\tnumerator\n";
        vector<Stats> counts(workers);vector<thread> jobs;
        atomic<size_t> next{0};
        for(int k=0;k<workers;k++)jobs.emplace_back([&,k]{
            n=size;File file(path);
            if(up){
                const size_t cut=frames[0].size();
                for(size_t j;(j=next++)<cut+frames[1].size();){
                    file.read(j<cut?frames[0][j]:frames[1][j-cut]);
                    forward(file.raw,j<cut?16:17,size,counts[k],print,mu);
                }
            }else for(size_t j;(j=next++)<frames[2].size();){
                file.read(frames[2][j]);counts[k].process(lib,file.raw,all,print,mu);
            }
        });
        for(auto&t:jobs)t.join();
        Stats total;
        for(auto&t:counts){
            total.supports+=t.supports;total.terms+=t.terms;total.nz+=t.nz;
            for(int i=0;i<=1024;i++)total.hist[i]+=t.hist[i];
        }
        cerr<<"seconds "<<sec()<<(up?" insertion_groups ":" supports ")<<total.supports<<" orbits "<<total.terms
            <<" nonzero "<<total.nz<<endl;
        if(!print){
            cout<<"coefficient\tcount\n";
            for(int i=-512;i<=512;i++)if(total.hist[512+i]){
                int d=gcd(abs(i),8);cout<<i/d;if(d!=8)cout<<'/'<<8/d;
                cout<<'\t'<<total.hist[512+i]<<"\n";
            }
        }
        return 0;
    }catch(exception&e){cerr<<e.what()<<endl;return 1;}
}
