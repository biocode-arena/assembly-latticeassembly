#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using namespace std;
#ifdef KMER51
using Word=__uint128_t;
static constexpr int K=51;
#else
using Word=uint64_t;
static constexpr int K=31;
#endif
static constexpr Word MASK=(Word(1)<<(2*K))-1;
static inline uint64_t mix(uint64_t x) {
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL; x ^= x >> 27;
    x *= 0x94d049bb133111ebULL; return x ^ (x >> 31);
}
static inline uint64_t hash_word(Word x) {
#ifdef KMER51
    return mix(uint64_t(x) ^ mix(uint64_t(x>>64)));
#else
    return mix(x);
#endif
}
static inline int base(char c) {
    switch(c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1; case 'G': case 'g': return 2; case 'T': case 't': return 3; default: return -1; }
}
static inline uint64_t reversepairs(uint64_t x) {
    x=((x>>2)&0x3333333333333333ULL)|((x&0x3333333333333333ULL)<<2);
    x=((x>>4)&0x0f0f0f0f0f0f0f0fULL)|((x&0x0f0f0f0f0f0f0f0fULL)<<4);
    x=((x>>8)&0x00ff00ff00ff00ffULL)|((x&0x00ff00ff00ff00ffULL)<<8);
    x=((x>>16)&0x0000ffff0000ffffULL)|((x&0x0000ffff0000ffffULL)<<16);
    return (x>>32)|(x<<32);
}
static inline Word revcomp(Word x) {
#ifdef KMER51
    return ((Word(reversepairs(~uint64_t(x)))<<64)|reversepairs(~uint64_t(x>>64))) >> (128-2*K);
#else
    return reversepairs(~x)>>2;
#endif
}
struct Table {
    vector<Word> key;
    vector<uint16_t> count;
    size_t used=0, mask;
    explicit Table(size_t n=1<<20):key(n),count(n),mask(n-1) {}
    inline size_t find(Word k) const {
        Word enc=k+1; size_t i=hash_word(k)&mask;
        while(key[i] && key[i]!=enc) i=(i+1)&mask;
        return i;
    }
    void grow() {
        vector<Word> oldk=move(key); vector<uint16_t> oldc=move(count);
        size_t n=oldk.size()*2; key=vector<Word>(n); count=vector<uint16_t>(n); mask=n-1;
        for(size_t i=0;i<oldk.size();i++) if(oldk[i]) { size_t j=find(oldk[i]-1); key[j]=oldk[i]; count[j]=oldc[i]; }
        cerr << "hash capacity " << n << " occupied " << used << '\n';
    }
    inline void add(Word k) {
        size_t i=find(k);
        if(!key[i]) {
            if((used+1)*10>key.size()*7) { if(key.size()>=(1ULL<<30)) return; grow(); i=find(k); }
            key[i]=k+1; count[i]=2; used++;
        } else if(count[i]<65535) count[i]++;
    }
    void compact(unsigned threshold) {
        size_t n=0;
        for(size_t i=0;i<key.size();i++) if(key[i] && count[i]>=threshold) n++;
        size_t sz=1024; while(sz<n*10/7+1) sz*=2;
        Table t(sz);
        for(size_t i=0;i<key.size();i++) if(key[i] && count[i]>=threshold) {
            size_t j=t.find(key[i]-1); t.key[j]=key[i]; t.count[j]=count[i]; t.used++;
        }
        *this=move(t);
        cerr << "retained " << used << " k-mers, capacity " << key.size() << '\n';
    }
};
struct Neighbor { Word f=0,r=0; size_t idx=0; };
struct Graph {
    Table &t;
    vector<uint8_t> visited, dead;
    explicit Graph(Table &x):t(x),visited(x.key.size()),dead(x.key.size()) {}
    inline int neighbors(Word f,Word r,size_t idx,bool forward,Neighbor &only) const {
        int n=0; unsigned cov=t.count[idx];
        for(uint64_t b=0;b<4;b++) {
            Word nf,nr;
            if(forward) { nf=((f<<2)&MASK)|b; nr=(r>>2)|(Word(3-b)<<(2*(K-1))); }
            else { nf=(f>>2)|(Word(b)<<(2*(K-1))); nr=((r<<2)&MASK)|(3-b); }
            size_t j=t.find(min(nf,nr));
            if(t.key[j] && !dead[j] && unsigned(t.count[j])*8>=cov && cov*8>=t.count[j]) {
                n++; only={nf,nr,j};
            }
        }
        return n;
    }
    vector<Neighbor> edges(Word f,Word r,size_t idx) const {
        vector<Neighbor> ret; unsigned cov=t.count[idx];
        for(uint64_t b=0;b<4;b++) {
            Word nf=((f<<2)&MASK)|b, nr=(r>>2)|(Word(3-b)<<(2*(K-1)));
            size_t j=t.find(min(nf,nr));
            if(t.key[j] && !dead[j] && unsigned(t.count[j])*8>=cov && cov*8>=t.count[j])
                ret.push_back({nf,nr,j});
        }
        return ret;
    }
    struct Branch { vector<size_t> nodes; double support=0; bool bounded=false; };
    Branch branch(Neighbor q) const {
        Branch b; Word f=q.f,r=q.r; size_t i=q.idx;
        for(int z=0;z<101;z++) {
            Neighbor in, out;
            if(neighbors(f,r,i,false,in)!=1) { b.bounded=true; break; }
            b.nodes.push_back(i); b.support+=t.count[i];
            if(neighbors(f,r,i,true,out)!=1) { b.bounded=true; break; }
            f=out.f; r=out.r; i=out.idx;
        }
        if(!b.nodes.empty()) b.support/=b.nodes.size();
        return b;
    }
    void prune() {
        for(int pass=0;pass<2;pass++) {
            size_t removed=0;
            for(size_t i=0;i<t.key.size();i++) if(t.key[i] && !dead[i]) {
                Word c=t.key[i]-1, rc=revcomp(c);
                for(int orient=0;orient<2;orient++) {
                    auto e=edges(orient?rc:c,orient?c:rc,i);
                    if(e.size()<2) continue;
                    vector<Branch> paths; double best=0;
                    for(auto q:e) { paths.push_back(branch(q)); best=max(best,paths.back().support); }
                    for(auto &p:paths) {
                        if(p.bounded && !p.nodes.empty() && p.nodes.size()<=K && best>=4.0 && p.support*1.8<best) {
                            for(auto j:p.nodes) if(!dead[j]) {dead[j]=1;removed++;}
                        }
                    }
                }
            }
            cerr << "pruning pass " << pass+1 << " removed " << removed << " k-mers\n";
            if(!removed) break;
        }
    }
    string sequence(Word f) const {
        string s(K,'A'); static const char *bases="ACGT";
        for(int i=K-1;i>=0;i--) { s[i]=bases[f&3]; f>>=2; }
        return s;
    }
    void walk(Word f,Word r,size_t idx,ofstream &out,size_t &ncontigs,uint64_t &total) {
        string s=sequence(f); static const char *bases="ACGT"; uint64_t support=0, nodes=0;
        while(true) {
            if(visited[idx]) break;
            visited[idx]=1; support+=t.count[idx]; nodes++;
            Neighbor n, back;
            if(neighbors(f,r,idx,true,n)!=1 || visited[n.idx] || neighbors(n.f,n.r,n.idx,false,back)!=1) break;
            s.push_back(bases[n.f&3]); f=n.f; r=n.r; idx=n.idx;
        }
        if(s.size()>=500) {
            out << ">contig_" << ++ncontigs << " len=" << s.size() << " cov=" << double(support)/nodes << '\n';
            for(size_t i=0;i<s.size();i+=80) out << s.substr(i,80) << '\n';
            total+=s.size();
        }
    }
    void output(const string &path, const string &fallback) {
        ofstream out(path); if(!out) { cerr << "Cannot write output\n"; exit(2); }
        size_t nc=0; uint64_t total=0;
        for(size_t i=0;i<t.key.size();i++) if(t.key[i] && !dead[i] && !visited[i]) {
            Word c=t.key[i]-1, rc=revcomp(c);
            for(int orient=0;orient<2 && !visited[i];orient++) {
                Word f=orient?rc:c, r=orient?c:rc; Neighbor prev, n;
                if(neighbors(f,r,i,false,prev)!=1 || neighbors(prev.f,prev.r,prev.idx,true,n)!=1)
                    walk(f,r,i,out,nc,total);
            }
        }
        for(size_t i=0;i<t.key.size();i++) if(t.key[i] && !dead[i] && !visited[i]) {
            Word c=t.key[i]-1; walk(c,revcomp(c),i,out,nc,total);
        }
        if(nc==0 && fallback.size()>=500) {
            out << ">fallback_read len=" << fallback.size() << '\n';
            for(size_t i=0;i<fallback.size();i+=80) out << fallback.substr(i,80) << '\n';
            nc=1; total=fallback.size();
        }
        cerr << "output " << nc << " contigs, " << total << " bp\n";
    }
};
int main(int argc,char **argv) {
    ios::sync_with_stdio(false); cin.tie(nullptr);
    if(argc!=4) return 2;
    string tech=argv[1], output=argv[2]; bool longread=(tech!="illumina");
    if(tech!="illumina" && tech!="ont" && tech!="hifi") { cerr << "unknown technology " << tech << '\n'; return 2; }
    // Two hashes in a Bloom filter prevent allocating a hash-table slot for most unique errors.
    const int bloom_bits=longread?34:32;
    vector<uint64_t> bloom(1ULL<<(bloom_bits-6),0);
    const uint64_t bm=(1ULL<<bloom_bits)-1;
    Table t;
    string name,seq,plus,qual,fallback;
    uint64_t reads=0,bases=0,input_bases=0,skipped=0,kmers=0;
    const uint64_t limit=longread?8000000000ULL:numeric_limits<uint64_t>::max();
    while(bases<limit && getline(cin,name) && getline(cin,seq) && getline(cin,plus) && getline(cin,qual)) {
        reads++; input_bases+=seq.size();
        if(longread && seq.size()>fallback.size() && seq.size()<10000000) fallback=seq;
        if(longread && seq.size()>=K) {
            if(bases>=6000000000ULL && (mix(reads)&7)!=0) { skipped++; continue; }
            int probes=16, supported=0;
            for(int j=0;j<probes;j++) {
                size_t pos=(seq.size()-K)*j/(probes-1); Word f=0,r=0; bool valid=true;
                for(int z=0;z<K;z++) { int b=base(seq[pos+z]); if(b<0) { valid=false; break; }
                    f=((f<<2)|b)&MASK; r=(r>>2)|(Word(3-b)<<(2*(K-1)));
                }
                if(valid) {size_t k=t.find(min(f,r)); if(t.key[k] && t.count[k]>=24) supported++;}
            }
            if(supported>=6) { skipped++; continue; }
        }
        bases+=seq.size(); Word f=0,r=0; int good=0;
        for(char ch:seq) {
            int b=base(ch);
            if(b<0) { f=r=0; good=0; continue; }
            f=((f<<2)|b)&MASK; r=(r>>2)|(Word(3-b)<<(2*(K-1)));
            if(++good<K) continue;
            Word k=min(f,r); uint64_t h=hash_word(k), h2=mix(h+0x9e3779b97f4a7c15ULL), a=h&bm, b2=h2&bm;
            uint64_t ma=1ULL<<(a&63),mb=1ULL<<(b2&63);
            bool seen=(bloom[a>>6]&ma) && (bloom[b2>>6]&mb);
            bloom[a>>6]|=ma; bloom[b2>>6]|=mb;
            if(seen) t.add(k);
            kmers++;
        }
        if(reads%1000000==0) cerr << "read " << reads << " bases " << bases << " distinct repeated " << t.used << '\n';
    }
    cerr << "processed " << reads << " reads, " << bases << " accepted bases of " << input_bases << ", skipped " << skipped << " reads, " << kmers << " k-mers\n";
    vector<uint64_t>().swap(bloom);
    t.compact(longread ? 3 : 2);
    Graph g(t); g.prune(); g.output(output, fallback);
    return 0;
}
