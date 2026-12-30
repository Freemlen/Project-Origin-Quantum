// Exact one-bit white-noise threshold for the E7 root correlations
// Project Origin, 30 December 2026. Finite upper certificate, C++17.
// g++ -std=c++17 -O3 -march=native verify_e7.cpp -o verify_e7
// Run ./verify_e7. Define E7_SCALAR to force the portable 63-term sum.
// This program takes no input. All tests are active even with -DNDEBUG.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
#if defined(__AVX512BW__) && !defined(E7_SCALAR)
#include <immintrin.h>
#endif

using namespace std;
using Line = array<int,8>;
using Mask = uint64_t;
using Perm = array<int,63>;
using Field = array<int,63>;
using Row = array<unsigned char,64>;  // always zero in slot 63

void require(bool ok, const char* why) {
    if (!ok) throw runtime_error(why);
}
int dot(const Line& x, const Line& y) {
    return inner_product(x.begin(), x.end(), y.begin(), 0);
}
int sign_at(Mask flips, int i) { return ((flips >> i) & 1) ? -1 : 1; }
Perm identity_perm() {
    Perm p{};
    iota(p.begin(), p.end(), 0);
    return p;
}
Perm compose(const Perm& a, const Perm& b) {
    Perm p{};
    for (int i=0; i<63; ++i) p[i] = a[b[i]];
    return p;
}
Perm inverse(const Perm& p) {
    Perm q{};
    for (int i=0; i<63; ++i) q[p[i]]=i;
    return q;
}

vector<Line> R;                 // roots multiplied by sqrt(8)
Line Z{};                       // scaled sum
int S[63][63]{};
Field height{}, by_height{};
map<Line,int> index_of;
vector<Perm> mirrors, subgroup, cosets;

// Sections 2 and 3. The root order agrees with the V21 order.
void geometry() {
    for (int i=0; i<8; ++i) for (int j=i+1; j<8; ++j) {
        Line r{};
        r[i]=-2; r[j]=2;
        R.push_back(r);
    }
    for (int i=0; i<7; ++i) for (int j=i+1; j<7; ++j)
        for (int k=j+1; k<7; ++k) {
            Line r;
            r.fill(-1);
            r[i]=r[j]=r[k]=r[7]=1;
            R.push_back(r);
        }
    require(R.size()==63, "root count");
    for (int i=0; i<63; ++i) {
        Line r=R[i];
        require(dot(r,r)==8 && accumulate(r.begin(),r.end(),0)==0, "root");
        index_of[r]=i;
        for (int j=0; j<8; ++j) { Z[j]+=r[j]; r[j]=-r[j]; }
        index_of[r]=i;
    }
    require(index_of.size()==126 && dot(Z,Z)==3192, "orientation");
    int excess=0;
    for (int i=0; i<63; ++i) {
        require(dot(R[i],Z)%8==0 && dot(R[i],Z)>0, "height");
        height[i]=dot(R[i],Z)/8;
        excess+=max(0,height[i]-7);
        int degree=0;
        Perm p{};
        for (int j=0; j<63; ++j) {
            int v=dot(R[i],R[j]);
            require(v%4==0, "2G not integral");
            S[i][j]=v/4-2*(i==j);
            require(abs(S[i][j])<=1, "coefficient");
            degree+=abs(S[i][j]);
            Line u=R[j];
            for (int k=0; k<8; ++k) u[k]-=(v/4)*R[i][k];
            p[j]=index_of.at(u);
            int t=0;
            for (int k=0; k<63; ++k) t+=dot(R[i],R[k])*dot(R[k],R[j]);
            require(t==72*v, "G^2 != 9G");
        }
        require(degree==32 && compose(p,p)==identity_perm(), "degree or reflection");
        mirrors.push_back(p);
    }
    require(excess==89, "height excess");
    by_height=identity_perm();
    stable_sort(by_height.begin(),by_height.end(),
                [](int i,int j){return height[i]<height[j];});
}

// Check the integer cut including equality T=1000. Both sides are nonnegative.
void deficit_cut() {
    int last=-1;
    for (int m=0; m<=198; ++m) for (int k=0; k<=63; ++k) {
        long long a=1596-8*m, b=563-2*k;
        if (a*a<8*b*b || 5*k>56+m-(m>0)) continue;
        last=m;
    }
    require(last==8, "deficit cut");
}

struct Word {
    Mask flips;
    Field h;
    int m;
};
uint64_t visits=0;
vector<Word> words;
array<int,9> n_dom{}, n_rep{}, n_pairs{}, n_hits{};
set<int> attainable;

// Test dominance only at this node. An inadmissible node does not prune children.
void record(Mask flips, const Line& v) {
    int deficit=3192-dot(v,v);
    require(deficit>=0 && deficit%32==0, "deficit integrality");
    int m=deficit/32;
    if (m>8) return;
    Word w{flips,{},m};
    for (int i=0; i<63; ++i) {
        int f=dot(R[i],v);
        if (f<0) return;
        require(f%8==0, "projection");
        w.h[i]=sign_at(flips,i)*(f/8);
    }
    require(accumulate(w.h.begin(),w.h.end(),0)==399-4*m, "field norm");
    words.push_back(w);
    ++n_dom[m];
}
void walk(int start, int left, Mask flips, const Line& v) {
    ++visits;
    record(flips,v);
    for (int j=start; j<63; ++j) {
        int i=by_height[j];
        if (height[i]>left) break;
        Line u=v;
        for (int k=0; k<8; ++k) u[k]-=2*R[i][k];
        walk(j+1,left-height[i],flips|(Mask(1)<<i),u);
    }
}

// A field determines its deficit, its response magnitudes and all row ties.
// We only discard fields reached from a retained one by actual reflections.
vector<Word> representatives() {
    set<Field> seen;
    vector<Word> out;
    for (const Word& w:words) {
        if (!seen.insert(w.h).second) continue;
        out.push_back(w);
        ++n_rep[w.m];
        vector<Field> q{w.h};
        for (size_t u=0; u<q.size(); ++u) {
            for (int j=0; j<63; ++j) if (w.h[j]==0) {
                Field h{};
                for (int i=0; i<63; ++i) h[i]=q[u][mirrors[j][i]];
                if (seen.insert(h).second) q.push_back(h);
            }
        }
    }
    stable_sort(out.begin(),out.end(),[](const Word& a,const Word& b){return a.m<b.m;});
    return out;
}

// Enumerate left cosets gH of the ordinary coordinate permutations H.
// The closure loop does not use a precomputed order for the Weyl group.
void factor_group() {
    array<int,8> a{0,1,2,3,4,5,6,7};
    do {
        Perm p{};
        for (int i=0; i<63; ++i) {
            Line u{};
            for (int j=0; j<8; ++j) u[j]=R[i][a[j]];
            p[i]=index_of.at(u);
        }
        subgroup.push_back(p);
    } while (next_permutation(a.begin(),a.end()));
    sort(subgroup.begin(),subgroup.end());
    require(subgroup.size()==40320 &&
            adjacent_find(subgroup.begin(),subgroup.end())==subgroup.end(),"H");
    cosets.push_back(identity_perm());
    for (size_t i=0; i<cosets.size(); ++i) for (const Perm& s:mirrors) {
        Perm p=compose(s,cosets[i]);
        bool covered=false;
        for (const Perm& g:cosets) {
            Perm test=compose(inverse(g),p);
            if (binary_search(subgroup.begin(),subgroup.end(),test)) {
                covered=true;
                break;
            }
        }
        if (!covered) cosets.push_back(p);
    }
    require(cosets.size()==36, "coset count");
}

// The portable implementation computes 2 sum max(x_i,y_i).
// The optional vector path uses sum x_i + sum y_i + sum |x_i-y_i|.
struct Response {
    Row r{};
    int sum=0;
    explicit Response(const Field& h) {
        for (int i=0; i<63; ++i) {
            int u=abs(h[i]-1);
            require(u<=16, "response magnitude");
            r[i]=static_cast<unsigned char>(u);
            sum+=u;
        }
    }
};
int direct(const Row& x, const Row& y) {
    int t=0;
    for (int i=0; i<63; ++i) t+=2*max(x[i],y[i]);
    return t;
}
inline int score(const Row& x, const Row& y, int sum) {
#if defined(__AVX512BW__) && !defined(E7_SCALAR)
    auto d=_mm512_sad_epu8(_mm512_loadu_si512(x.data()),_mm512_loadu_si512(y.data()));
    return sum+static_cast<int>(_mm512_reduce_add_epi64(d));
#else
    (void)sum;
    return direct(x,y);
#endif
}

// Reconstruct the two original sign words for every hit. A permutation of
// lines lifts to a signed symmetry, up to simultaneous reversal of all signs.
// Propagate the relative signs along nonorthogonal pairs and check every entry.
void boundary(const Word& b, const Word& c, const Perm& p, int t) {
    Field eps{}, x{}, y{};
    eps[0]=1;
    vector<int> q{0};
    for (size_t u=0; u<q.size(); ++u) {
        int i=q[u];
        for (int j=0; j<63; ++j) if (!eps[j] && S[i][j]) {
            eps[j]=eps[i]*S[i][j]*S[p[i]][p[j]];
            require(abs(eps[j])==1, "signed lift");
            q.push_back(j);
        }
    }
    require(q.size()==63, "disconnected graph");
    for (int i=0; i<63; ++i) {
        x[i]=eps[i]*sign_at(b.flips,p[i]);
        y[i]=sign_at(c.flips,i);
    }
    int total=0, lo=0, hi=0;
    for (int i=0; i<63; ++i) {
        int a=0, d=0;
        for (int j=0; j<63; ++j) {
            require(S[i][j]==eps[i]*eps[j]*S[p[i]][p[j]], "lift mismatch");
            a+=S[i][j]*x[j];
            d+=S[i][j]*y[j];
        }
        require(x[i]*a==2*(b.h[p[i]]-1) && y[i]*d==2*(c.h[i]-1), "field");
        total+=max(abs(a),abs(d));
        int pos=max(x[i]*a,y[i]*d), neg=max(-x[i]*a,-y[i]*d);
        lo+=neg>pos;
        hi+=neg>=pos;
    }
    require(total==t, "score mismatch");
    if (t>1000) {
        cerr<<"Counterexample, T = "<<t<<'\n';
        for (auto& s:{x,y}) {
            for (int j:s) cerr<<(j==1?'+':'-');
            cerr<<'\n';
        }
        throw runtime_error("upper bound false");
    }
    for (int k=lo; k<=hi; ++k) attainable.insert(k);
    ++n_hits[b.m+c.m];
}

void scan() {
    auto a=representatives();
    vector<Response> r;
    for (const auto& w:a) r.emplace_back(w.h);
    cout<<"subsets "<<visits<<", dominant words "<<words.size()
        <<", fields retained "<<a.size()<<endl;
    cout<<"cosets "<<cosets.size()<<", line permutations "
        <<cosets.size()*subgroup.size()<<endl;
    uint64_t pairs=0, tested=0;
    for (size_t i=0; i<a.size() && a[i].m<=4; ++i) {
        size_t end=i;
        while (end<a.size() && a[i].m+a[end].m<=8) {
            ++n_pairs[a[i].m+a[end].m];
            ++end;
        }
        pairs+=end-i;
        for (const Perm& g:cosets) {
            Row rg{};
            for (int j=0; j<63; ++j) rg[j]=r[i].r[g[j]];
            for (const Perm& h:subgroup) {
                Row x{};
                for (int j=0; j<63; ++j) x[j]=rg[h[j]];
                for (size_t j=i; j<end; ++j) {
                    int t=score(x,r[j].r,r[i].sum+r[j].sum);
                    if (t>=1000) boundary(a[i],a[j],compose(g,h),t);
                }
                tested+=end-i;
                if (&h==&subgroup.front()) for (size_t j=i; j<end; ++j)
                    require(score(x,r[j].r,r[i].sum+r[j].sum)==direct(x,r[j].r),
                            "scalar cross-check");
            }
        }
    }
    cout<<"m  dominant  retained  pairs_with_sum_m  hits_with_sum_m\n";
    for (int m=0; m<=8; ++m)
        cout<<m<<"  "<<n_dom[m]<<"  "<<n_rep[m]<<"  "<<n_pairs[m]<<"  "<<n_hits[m]<<'\n';
    int hits=accumulate(n_hits.begin(),n_hits.end(),0);
    cout<<"pairs "<<pairs<<", tests "<<tested<<", hits "<<hits<<'\n';
    cout<<"k at 1000:";
    for (int k:attainable) cout<<" "<<k;
    cout<<endl;
    require(tested==pairs*subgroup.size()*cosets.size(), "incomplete scan");
    require(visits==1353100 && words.size()==6837 && a.size()==882, "word audit");
    require(pairs==8531 && tested==12382917120ULL && hits==1558, "pair audit");
    require(attainable==set<int>{0,1,2,3}, "diagonal spectrum");
}
int main() {
    geometry();
    deficit_cut();
    walk(0,16,0,Z);
    factor_group();
    scan();
    cout<<"PASS: L1(2G-2I) = 1000. Deterministic traces at 1000: 57 59 61 63."<<endl;
}

