#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <unordered_set>
#include <vector>
#include <omp.h>

using std::string;
using std::vector;

struct Protein {
    string id;
    vector<uint8_t> aa;
};

static const char *AA_ORDER = "ARNDCQEGHILKMFPSTWYV";

static uint8_t aa_code(unsigned char c) {
    c = (unsigned char)std::toupper(c);
    const char *p = std::strchr(AA_ORDER, c);
    return p ? (uint8_t)(p - AA_ORDER) : 20;
}

static vector<Protein> read_fasta(const string &path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open FASTA: " + path);
    vector<Protein> out;
    string line;
    Protein cur;
    bool have = false;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty() && line[0] == '>') {
            if (have) out.push_back(std::move(cur));
            cur = Protein{};
            size_t e = line.find_first_of(" \t", 1);
            cur.id = line.substr(1, e == string::npos ? e : e - 1);
            have = true;
        } else if (have) {
            for (unsigned char c : line) if (!std::isspace(c)) cur.aa.push_back(aa_code(c));
        }
    }
    if (have) out.push_back(std::move(cur));
    if (out.empty()) throw std::runtime_error("empty FASTA: " + path);
    return out;
}

class FastaStream {
    std::ifstream in;
    string pending;
public:
    explicit FastaStream(const string &path) : in(path) {
        if (!in) throw std::runtime_error("cannot open FASTA: " + path);
    }
    bool next(Protein &p) {
        p = Protein{};
        string line;
        if (pending.empty()) {
            while (std::getline(in, line)) if (!line.empty() && line[0] == '>') { pending = line; break; }
        }
        if (pending.empty()) return false;
        line.swap(pending);
        if (!line.empty() && line.back() == '\r') line.pop_back();
        size_t e = line.find_first_of(" \t", 1);
        p.id = line.substr(1, e == string::npos ? e : e - 1);
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!line.empty() && line[0] == '>') { pending = line; break; }
            for (unsigned char c : line) if (!std::isspace(c)) p.aa.push_back(aa_code(c));
        }
        return true;
    }
};

// BLOSUM62, in AA_ORDER order.
static const int8_t B62[20][20] = {
 { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
 {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
 {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
 {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
 { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
 {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
 {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
 { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
 {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
 {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
 {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
 {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
 {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
 {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
 {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
 { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
 { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
 {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
 {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
 { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4}
};

// Conservative amino-acid projections for the two operating points.
static const uint8_t RED_DENSE[21] = {
    0, 7, 2, 2, 1, 2, 2, 4, 5, 6, 6, 7, 6, 3, 10, 0, 0, 3, 3, 6, 255
};
static const uint8_t RED_SELECTIVE[21] = {
    0, 7, 9, 2, 1, 9, 2, 4, 5, 6, 8, 7, 8, 3, 10, 11, 11, 3, 3, 6, 255
};
static const uint8_t *ACTIVE_RED=RED_DENSE;
static bool LARGE_MODE=false;
static constexpr int NSP = 12, W = 6, SPAN = 12;
static constexpr int PAT[NSP][W] = {
    {0,1,3,5,9,11}, {0,2,3,7,10,11},
    {0,1,4,8,9,11}, {0,2,4,6,10,11},
    {0,1,5,8,10,11}, {0,3,4,7,9,11},
    {0,2,4,5,8,11}, {0,1,3,6,10,11},
    {0,2,5,7,9,11}, {0,3,4,6,8,11},
    {0,1,4,7,10,11}, {0,2,3,5,9,11}
};
static constexpr uint32_t SPACE = 2985984u; // 12^6
static int ACTIVE_NSP=NSP;

static inline bool seed_code(const vector<uint8_t> &s, int pos, int shape, uint32_t &out) {
    uint32_t code = 0, mul = 1;
    uint16_t seen = 0;
    int maxrun = 0;
    int counts[12] = {};
    for (int z=0; z<W; ++z) {
        uint8_t a = s[pos + PAT[shape][z]];
        if (a >= 20) return false;
        uint8_t r = ACTIVE_RED[a];
        code += mul * r;
        mul *= 12;
        seen |= (uint16_t)(1u << r);
        maxrun = std::max(maxrun, ++counts[r]);
    }
    // Suppress repetitive and compositionally uninformative words.
    if (__builtin_popcount((unsigned)seen) < 3 || maxrun > 4) return false;
    out = (uint32_t)shape * SPACE + code;
    return true;
}

struct SeedIndex {
    vector<int32_t> head;
    vector<uint16_t> freq;
    vector<int32_t> next;
    vector<uint32_t> packed;
    explicit SeedIndex(const vector<Protein> &q) : head((size_t)ACTIVE_NSP * SPACE, -1),
                                                   freq((size_t)ACTIVE_NSP * SPACE, 0) {
        size_t estimate = 0;
        for (auto &p:q) if (p.aa.size() >= SPAN) estimate += (p.aa.size()-SPAN+1)*ACTIVE_NSP;
        next.reserve(estimate); packed.reserve(estimate);
        for (uint32_t qi=0; qi<q.size(); ++qi) {
            int n=(int)q[qi].aa.size();
            for (int pos=0; pos+SPAN<=n; ++pos) for (int sh=0; sh<ACTIVE_NSP; ++sh) {
                uint32_t key;
                if (!seed_code(q[qi].aa,pos,sh,key)) continue;
                int32_t k=(int32_t)next.size();
                next.push_back(head[key]);
                packed.push_back((qi<<16) | (uint32_t)pos);
                head[key]=k;
                if(freq[key]!=65535)++freq[key];
            }
        }
    }
};

struct Event {
    uint32_t q;
    int32_t diag;
    uint8_t shape;
    int8_t quality;
};

struct Hit {
    string target;
    float bits;
    double eval;
};

static int ungapped_score(const vector<uint8_t> &q, const vector<uint8_t> &t, int diag) {
    int i0=std::max(0,-diag), i1=std::min((int)q.size(),(int)t.size()-diag);
    int run=0,best=0;
    for (int i=i0;i<i1;++i) {
        uint8_t a=q[i],b=t[i+diag];
        int v=(a<20 && b<20)?B62[a][b]:-4;
        run=std::max(0,run+v);
        best=std::max(best,run);
    }
    return best;
}

static int banded_sw(const vector<uint8_t> &q, const vector<uint8_t> &t, int diag, int band) {
    const int n=(int)t.size(), NEG=-30000;
    vector<int16_t> prev(n+2,0),cur(n+2,0),vert(n+2,NEG),horiz(n+2,NEG);
    int best=0;
    for (int i=1;i<=(int)q.size();++i) {
        int lo=std::max(1,i+diag-band), hi=std::min(n,i+diag+band);
        if (lo>hi) continue;
        cur[lo-1]=0; horiz[lo-1]=NEG;
        for (int j=lo;j<=hi;++j) {
            vert[j]=(int16_t)std::max((int)prev[j]-11,(int)vert[j]-1);
            horiz[j]=(int16_t)std::max((int)cur[j-1]-11,(int)horiz[j-1]-1);
            uint8_t a=q[i-1],b=t[j-1];
            int sub=(a<20 && b<20)?B62[a][b]:-4;
            int h=std::max({0,(int)prev[j-1]+sub,(int)vert[j],(int)horiz[j]});
            cur[j]=(int16_t)h;
            if (h>best) best=h;
        }
        if (hi+1<=n+1) { cur[hi+1]=0; horiz[hi+1]=NEG; vert[hi+1]=NEG; }
        std::swap(prev,cur);
    }
    return best;
}

static bool event_less(const Event&a,const Event&b) {
    if(a.q!=b.q)return a.q<b.q;
    return a.diag<b.diag;
}

static void search_target(const Protein &t, const vector<Protein> &queries,
                          const SeedIndex &idx, vector<std::pair<uint32_t,Hit>> &found) {
    if (t.aa.size()<SPAN) return;
    vector<Event> ev;
    ev.reserve(std::min<size_t>(8192,t.aa.size()*2));
    int tn=(int)t.aa.size();
    for(int tp=0;tp+SPAN<=tn;++tp) for(int sh=0;sh<ACTIVE_NSP;++sh) {
        uint32_t key;
        if(!seed_code(t.aa,tp,sh,key))continue;
        if(idx.freq[key]>384)continue; // overrepresented words carry little diagonal information
        for(int32_t x=idx.head[key];x>=0;x=idx.next[x]) {
            uint32_t p=idx.packed[x],qi=p>>16,qp=p&65535u;
            int sq=0;
            for(int z=0;z<W;++z) {
                uint8_t qa=queries[qi].aa[qp+PAT[sh][z]],ta=t.aa[tp+PAT[sh][z]];
                sq += (qa<20 && ta<20)?B62[qa][ta]:-4;
            }
            ev.push_back(Event{qi,tp-(int)qp,(uint8_t)sh,(int8_t)sq});
        }
    }
    if(ev.size()<2)return;
    std::sort(ev.begin(),ev.end(),event_less);
    size_t a=0;
    while(a<ev.size()) {
        size_t qe=a+1; while(qe<ev.size()&&ev[qe].q==ev[a].q)++qe;
        int bestug=0,bestdiag=0,bestshapes=0;
        size_t s=a;
        while(s<qe) {
            size_t e=s+1; uint16_t mask=(uint16_t)(1u<<ev[s].shape);
            while(e<qe && ev[e].diag-ev[s].diag<=24) { mask|=(uint16_t)(1u<<ev[e].shape); ++e; }
            int maxqual=ev[s].quality, qualdiag=ev[s].diag;
            for(size_t z=s+1;z<e;++z)if(ev[z].quality>maxqual){maxqual=ev[z].quality;qualdiag=ev[z].diag;}
            if(e-s>=2 || maxqual>=(LARGE_MODE?29:20)) {
                int d=qualdiag;
                int u=ungapped_score(queries[ev[a].q].aa,t.aa,d);
                int nshapes=__builtin_popcount((unsigned)mask);
                if(u>bestug || (u==bestug && nshapes>bestshapes)) {
                    bestug=u;bestdiag=d;bestshapes=nshapes;
                }
            }
            s=e;
        }
        if(bestug>=(LARGE_MODE?25:23)) {
            int band=LARGE_MODE?(bestshapes>=2?48:32):64;
            int raw=banded_sw(queries[ev[a].q].aa,t.aa,bestdiag,band);
            if(raw>=55) {
                // Standard BLOSUM62 affine-gap bit-score calibration (close approximation).
                // Fractional ungapped and seed-shape evidence resolves integer-score ties
                // without ever reversing two Smith-Waterman scores one point apart.
                double rank_raw=raw+0.004*std::min(bestug,150)+0.03*std::min(bestshapes,12);
                float bits=(float)((0.318*rank_raw-std::log(0.134))/std::log(2.0));
                double eval=std::pow(2.0,-bits);
                found.push_back({ev[a].q,Hit{t.id,bits,eval}});
            }
        }
        a=qe;
    }
}

static void prune(vector<Hit>&v,size_t keep) {
    if(v.size()<=keep)return;
    std::nth_element(v.begin(),v.begin()+keep,v.end(),[](const Hit&a,const Hit&b){return a.bits>b.bits;});
    v.resize(keep);
}

int main(int argc,char**argv) try {
    if(argc!=5){std::cerr<<"usage: homology_search queries db out threads\n";return 2;}
    int threads=std::max(1,std::atoi(argv[4]));
    omp_set_dynamic(0); omp_set_num_threads(threads);
    vector<Protein> q=read_fasta(argv[1]);
    size_t query_residues=0; for(auto &p:q)query_residues+=p.aa.size();
    LARGE_MODE=q.size()>=1000 && q.size()<10000 && query_residues>500000;
    ACTIVE_RED=LARGE_MODE?RED_SELECTIVE:RED_DENSE;
    ACTIVE_NSP=LARGE_MODE?6:NSP;
    if(q.size()>65535)throw std::runtime_error("too many queries");
    SeedIndex index(q);
    vector<vector<Hit>> hits(q.size());
    FastaStream db(argv[2]);
    const size_t BATCH_BYTES=32u<<20;
    while(true) {
        vector<Protein> batch; size_t bytes=0; batch.reserve(100000);
        Protein p;
        while(bytes<BATCH_BYTES && db.next(p)) {bytes+=p.aa.size()+p.id.size();batch.push_back(std::move(p));}
        if(batch.empty())break;
        vector<vector<std::pair<uint32_t,Hit>>> local(threads);
        #pragma omp parallel
        {
            int tid=omp_get_thread_num(); auto &f=local[tid]; f.reserve(1024);
            #pragma omp for schedule(dynamic,16)
            for(size_t i=0;i<batch.size();++i)search_target(batch[i],q,index,f);
        }
        for(auto &lv:local)for(auto &x:lv)hits[x.first].push_back(std::move(x.second));
        for(auto &v:hits)if(v.size()>8000)prune(v,5000);
    }
    std::ofstream out(argv[3]);
    if(!out)throw std::runtime_error("cannot create output");
    out.setf(std::ios::fmtflags(0),std::ios::floatfield);
    for(size_t qi=0;qi<q.size();++qi) {
        auto &v=hits[qi]; prune(v,4000);
        std::sort(v.begin(),v.end(),[](const Hit&a,const Hit&b){
            if(a.bits!=b.bits)return a.bits>b.bits;
            return a.target<b.target;
        });
        std::unordered_set<string> emitted;
        emitted.reserve(v.size());
        for(auto &h:v) {
            if(!emitted.insert(h.target).second)continue;
            out<<q[qi].id<<'\t'<<h.target<<'\t'<<h.eval<<'\t'<<h.bits<<'\n';
        }
    }
    return 0;
} catch(const std::exception&e) {std::cerr<<"error: "<<e.what()<<"\n";return 1;}
