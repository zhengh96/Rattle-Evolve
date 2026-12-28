// Positive pairwise models. Every arithmetic endpoint is rounded outwards.
// Compile without fast math or fused contractions.
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>

#ifdef __FAST_MATH__
#error "Use IEEE floating point. Do not enable fast math."
#endif
static_assert(FLT_EVAL_METHOD == 0, "Requires binary64 evaluation without excess precision");

using namespace std;
constexpr int N=63,M=5;
struct Box { double lo,hi; };
constexpr Box one{1,1};
static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==8 && sizeof(Box)==16);

static void require(bool ok,const char* why) {
    if (!ok) throw runtime_error(why);
}
static inline double step(double x,int adjustment) {
    uint64_t z;
    memcpy(&z,&x,8);
    require(z>0x0010000000000000ULL && z<0x7fefffffffffffffULL,"non-positive or extreme endpoint");
    z+=adjustment;
    memcpy(&x,&z,8);
    return x;
}
static inline double down(double x){return step(x,-1);}
static inline double up(double x){return step(x,1);}
static inline Box mul(Box a,Box b){return {down(a.lo*b.lo),up(a.hi*b.hi)};}
static inline Box add(Box a,Box b){return {down(a.lo+b.lo),up(a.hi+b.hi)};}

struct Edge {
    Box v[M],replace[M],range;
    int order[2][M];
    void setup(int m) {
        range=v[0];
        for (int k=1;k<m;k++) {
            range.lo=min(range.lo,v[k].lo);
            range.hi=max(range.hi,v[k].hi);
        }
        // Replace a previously included min or max by a fixed edge.
        // These are two separate scale factors, not an interval.
        for (int k=0;k<m;k++)
            replace[k]={down(v[k].lo/range.lo),up(v[k].hi/range.hi)};
        for (int side=0;side<=1;side++) {
            auto h=order[side];
            for(int k=0;k<m;k++) h[k]=k;
            sort(h,h+m,[&](int a,int b){return side ? v[a].hi>v[b].hi : v[a].lo<v[b].lo;});
        }
    }
    template<bool high>
    double extreme(const Box *r,int m) const {
        // A weighted average is extremized by assigning the largest allowed
        // masses to a prefix of sorted scores and the smallest to its complement.
        const int *h=order[high];
        Box suffix[M+1]{};
        for (int k=m-1;k>=0;k--) {
            int j=h[k];
            double a=r[j].lo;
            double vj=high?v[j].hi:v[j].lo;
            if constexpr(high)
                suffix[k]={up(up(a*vj)+suffix[k+1].lo),down(a+suffix[k+1].hi)};
            else
                suffix[k]={down(down(a*vj)+suffix[k+1].lo),up(a+suffix[k+1].hi)};
        }
        double num=0,den=0;
        double result=high ? 0 : numeric_limits<double>::infinity();
        for(int k=0;k<=m;k++) {
            if constexpr(high)
                result=max(result,up(up(num+suffix[k].lo)/down(den+suffix[k].hi)));
            else
                result=min(result,down(down(num+suffix[k].lo)/up(den+suffix[k].hi)));
            if(k==m) break;
            int j=h[k];
            double a=r[j].hi;
            if constexpr(high) {num=up(num+up(a*v[j].hi)); den=down(den+a);}
            else {num=down(num+down(a*v[j].lo)); den=up(den+a);}
        }
        return high ? min(result,range.hi) : max(result,range.lo);
    }
    Box average(const Box *r,int m) const {
        return {extreme<false>(r,m),extreme<true>(r,m)};
    }
};

struct Row { Box unary,coarse; Edge edge[N]; };
static Row table[N][M];
static int n,m[N];
static uint64_t calls[N+1];
static Box read_box(){
    Box v;
    require(fread(&v,sizeof(Box),1,stdin)==1,"truncated weights");
    require(isnormal(v.lo) && isnormal(v.hi) && v.lo>0 && v.lo<=v.hi,"invalid weights");
    return v;
}
static void load() {
    uint16_t test=1;
    require(*reinterpret_cast<unsigned char*>(&test)==1,"expected little endian");
    n=getchar();
    require(n>=1 && n<=N,"number of sites");
    for(int i=0;i<n;i++) {
        m[i]=getchar();
        require(m[i]>=2 && m[i]<=M,"number of states");
    }
    for(int i=0;i<n;i++) for(int a=0;a<m[i]-1;a++) {
        auto &r=table[i][a];
        r.coarse=r.unary=read_box();
        for(int j=0;j<n;j++) if(j!=i) {
            Edge &e=r.edge[j];
            for(int k=0;k<m[j];k++) e.v[k]=read_box();
            e.setup(m[j]);
            r.coarse=mul(r.coarse,e.range);
        }
    }
    require(getchar()==EOF && !ferror(stdin),"trailing data");
}

struct Clamp { int site,state,cut; };
static Clamp path[N];

// The root state of each removed variable is pinned to its numerator
// for neighbors before cut, and to the denominator state otherwise.
static double budget=0;
static double width(Box v) {
    return log(v.hi/v.lo);
}

// A sensitivity estimate chooses which root-to-leaf paths are worth visiting.
// The certificate always uses the interval itself, even for a skipped path.
static double sensitivity(const Edge& e,const Box *r,int count,int y,double total) {
    double cap=min(1.,r[y].hi/(r[y].hi+max(0.,total-r[y].lo)));
    double a=0,b=0;
    for(int k=0;k<count;k++) if(k!=y) {
        double other=min(1.,r[k].hi/(r[k].hi+max(0.,total-r[k].lo)));
        double d=e.v[y].hi-e.v[k].lo;
        a+=other*max(0.,d);
        b+=other*max(0.,-d);
    }
    double ratio=sqrt(e.range.hi/e.range.lo);
    return min((ratio-1)/(ratio+1),cap*max(a,b)/e.range.lo);
}

static Box visit(int i,int x,uint64_t free,int depth,int level,double importance=1.) {
    calls[level]++;
    const auto &r=table[i][x];
    Box result=depth==0 ? r.coarse : r.unary;
    for(int k=0;k<level;k++) {
        auto c=path[k];
        int y=i<c.cut ? c.state : m[c.site]-1;
        const auto &e=r.edge[c.site];
        result=mul(result,depth==0?e.replace[y]:e.v[y]);
    }
    if(!depth) return result;
    uint64_t rest=free & ~(uint64_t(1)<<i);
    for(auto bits=rest;bits;bits&=bits-1) {
        int j=__builtin_ctzll(bits);
        path[level]={i,x,j};
        Box weights[M];
        weights[m[j]-1]=one;
        const Edge& e=r.edge[j];
        if(depth==1 || budget==0) {
            for(int y=0;y<m[j]-1;y++) weights[y]=visit(j,y,rest,depth-1,level+1);
            result=mul(result,e.average(weights,m[j]));
            continue;
        }
        double total=1;
        for(int y=0;y<m[j]-1;y++) {
            weights[y]=visit(j,y,rest,0,level+1);
            total+=weights[y].lo;
        }
        Box initial=e.average(weights,m[j]);
        if(importance*width(initial)>budget) {
            double path_weight[M];
            for(int y=0;y<m[j]-1;y++)
                path_weight[y]=importance*sensitivity(e,weights,m[j],y,total);
            for(int y=0;y<m[j]-1;y++) if(path_weight[y]*width(weights[y])>budget) {
                Box t=visit(j,y,rest,depth-1,level+1,path_weight[y]);
                weights[y]={max(weights[y].lo,t.lo),min(weights[y].hi,t.hi)};
                require(weights[y].lo<=weights[y].hi,"disjoint refinements");
            }
            initial=e.average(weights,m[j]);
        }
        result=mul(result,initial);
    }
    return result;
}

int main(int argc,char**argv) try {
    require(argc>=2 && fegetround()==FE_TONEAREST,"depth and IEEE round-to-nearest required");
    load();
    int depth=stoi(argv[1]);
    if(auto value=getenv("ODDS_PRUNE")) {
        budget=stod(value);
        require(isfinite(budget) && budget>=0,"invalid refinement policy");
    }
    require(depth>=0 && depth<n,"invalid depth");
    for(int pos=0;pos<(argc==2?n:argc-2);pos++) {
        int i=argc==2?pos:stoi(argv[pos+2]);
        require(0<=i && i<n,"unknown site");
        Box sum{0.,0.};
        for(int x=0;x<m[i]-1;x++) {
            Box v=visit(i,x,(uint64_t(1)<<n)-1,depth,0);
            sum=add(sum,v);
        }
        require(sum.lo<=sum.hi,"empty odds interval");
        printf("%a %a\n",sum.lo,sum.hi);
    }
    for(int i=0;i<=depth;i++) fprintf(stderr,"%llu ",(unsigned long long)calls[i]);
    fprintf(stderr,"\n");
    return 0;
} catch(const exception &e) {
    fprintf(stderr,"%s\n",e.what());
    return 1;
}
