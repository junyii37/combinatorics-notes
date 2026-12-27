// Common-parameter Bernoulli entropy, the two-weight estimate.
// C++17, IEEE binary64 round-to-nearest, no flush-to-zero, no reassociation.
#include <algorithm>
#include <iterator>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cfloat>
#include <cstdio>

#include <limits>
#include <vector>
using namespace std;

#if defined(NDEBUG) || defined(__FAST_MATH__)
#error Keep assertions, gradual underflow and strict IEEE arithmetic enabled.
#endif
static_assert(FLT_EVAL_METHOD == 0);

static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
// Every operation that proves a bound moves to the next representable
// number on the required side. The helper mul is for nonnegative inputs.
inline double up(double x){
    assert(isfinite(x));
    return nextafter(x,numeric_limits<double>::infinity());
}
inline double dn(double x){return -up(-x);}
inline double nn(double x){return max(0.,x);}
inline double mul(double x,double y){return nn(dn(x*y));}
inline double divl(double x,double y){return nn(dn(x/y));}
inline double sq(double x){return mul(x,x);}
inline double sqr(double x){return nn(dn(sqrt(x)));}
inline double complement(double x){return nn(dn(1-x));}

// L(x) = ((1+x)log(1+x)-x)/x^2 for x >= 0, continuously extended.
// Positive series in v=x/(x+2) for x <= 2, otherwise use a scaled logarithm.
template<bool upper> double L(double x){
    assert(x>=0);
    if(x==0) return .5;
    if(x>1e30) return upper?1e-27:0;
    auto out=[](double z){return upper?up(z):dn(z);};
    auto in=[](double z){return upper?dn(z):up(z);};
    if(x<=2){
        double z=nn(in(x/out(2+x))), v=nn(in(z*z));
        double y=upper?0:up(1./66);
        for(int k=16;k>0;k--) y=in(in(y*v)+in(1./(4*k*k-1)));
        return upper?min(.5,up(.5-mul(z,y))):nn(dn(.5-up(z*y)));
    }
    double a=out(1+x);
    int j;
    double m=frexp(a,&j)*2;
    --j;
    double v=nn(out(out(m-1)/in(m+1))),t=nn(out(v*v));
    double b=upper?up(9./(8*37)):0;
    for(int k=17;k>=0;k--) b=out(out(b*t)+out(1./(2*k+1)));
    double log2=upper?.69314718055995:.69314718055994;
    double loga=out(out(j*log2)+out(2*v*b));
    return nn(out(out(out(a*loga)-x)/in(x*x)));
}

// Lower bound for min on [l,r] of
// A+B*x + c*(u-x/2)_+^2 + d*(v-w*x)_+^2.
// The estimate x0 used to choose two supporting tangents is unrestricted.
double conv(double l,double r,double A,double B,double c,double u,
            double d,double v,double w){
    double h=c*.5+2*d*w*w;
    double x=(B<=0 ? r : h>0 ? (c*u+2*d*v*w-B)/h : l);
    if(B>0){
        if(x>2*u && d*w>0) x=(2*d*v*w-B)/(2*d*w*w);
        else if(w*x>v && c>0) x=2*(c*u-B)/c;
    }
    x=max(l,min(r,x));
    auto tan=[&](double b,double e,double f){
        double y=nn(e-f*x);
        if(y>0 && b>0){
            A=dn(A+dn(b*dn(y*dn(2*e-y))));
            B=dn(B-up(up(2*b*y)*f));
        }
    };
    tan(c,u,.5); tan(d,v,w);
    return dn(A+dn(B*(B>0?l:r)));
}
struct Parameters{double p,c,d,e,f;};
// Interpolation only proposes coefficients. Their cost and every
// inequality are verified separately, using the actual binary values.
static const Parameters table[]={
    {.0,0,.1,.25,.25},
    {.1,0,.1,.25,.25},
    {.15,0.102,0.062,0.353,0.121},
    {.18,0.149,0.067,0.302,0.140},
    {.2,0.202,0.064,0.255,0.154},
    {.22,0.188,0.069,0.246,0.175},
    {.25,0.137,0.089,0.267,0.167},
    {.28,0.156,0.092,0.237,0.191},
    {.3,0.135,0.099,0.231,0.196},
    {.32,0.132,0.103,0.218,0.195},
    {.34,0.230,0.092,0.178,0.178},
    {.36,0.312,0.085,0.150,0.163},
    {.38,0.385,0.078,0.127,0.146},
    {.4,0.403,0.086,0.123,0.106},
    {.42,0.446,0.085,0.098,0.091},
    {.44,0.498,0.078,0.069,0.080},
    {.46,0.493,0.084,0.076,0.038},
    {.48,0.517,0.077,0.093,0.018},
    {.5,0.533,0.070,0.111,.003},
};
Parameters choose(double p){
    int i=1;
    while(table[i].p<p)++i;
    Parameters a=table[i-1],b=table[i];
    double f=(p-a.p)/(b.p-a.p);
    double c=a.c+f*(b.c-a.c),d=a.d+f*(b.d-a.d),e=a.e+f*(b.e-a.e),g=a.f+f*(b.f-a.f);
    double s=.989/(c+4*d+e+g);
    return {p,c*s,d*s,e*s,g*s};
}
static const double levels[]={0,1.e-6,1.e-4,.002,.01,.04,.1,.2,.35,.5,.65,.8,.9,.96,1};
static constexpr int nh=int(size(levels))-1;

struct Node{
    double a,b,bar,barhi,F,u,uh,R,K; // r in [a,b]
    int h,left,right;
};
struct Slice{
    double p,P,q,Q,l,lh,c,d,e,f; // p in [p,P], 1-p in [q,Q], pq in [l,lh]
    vector<Node> nodes;
    double kh[nh+1];
    long long visits=0;
    Slice(double a,double b):p(a),P(b){
        auto par=choose((p+P)*.5);
        c=par.c;d=par.d;e=par.e;f=par.f;
        assert(c>=0 && d>0 && e>0 && f>0 && up(100*up(up(up(c+4*d)+e)+f))<99);
        q=complement(P);Q=up(1-p);
        l=mul(p,complement(p));lh=up(P*up(1-P));
        c=divl(c,up(2.25+nn(up(up(1/l)-6))));
        for(int i=1;i<=nh;++i){
            double H=levels[i];
            kh[i]=H>=1?1:up(1-L<false>(up(H/complement(H))));
        }
        nodes.reserve(8192);
    }
    // In the notation of the proof, the local variable K here is a
    // lower bound on d*u^2-K_H. Node::K is the upper bound on K_H.
    double slack(Node const& n){
        const double H=levels[n.h],u=n.u,U=n.uh,t=divl(n.R,H);
        double A=mul(d,sq(t)),B=mul(2*d,mul(t,u));
        double G=nn(dn(mul(e,t)+mul(f,u)));
        double K=dn(mul(d,sq(u))-n.K);
        double c0=dn(A+B),c1=dn(dn(G-up(A*H))-B);
        double ans;
        if(K>=0){
            ans=conv(0,1,c0,c1,c,u,K,1,1);
        }else{
            // Linear majorants of (1-x)^2/(1-z) on [0,1] for z<=min(Hx,1/2).
            double g=up(.25/complement(.5*H));
            ans=conv(0,.5,dn(c0+K),dn(c1+dn((-2*K)*complement(g))),c,u,0,0,0);
            ans=min(ans,conv(.5,.75,dn(c0+dn(K*1.25)),dn(c1+dn(-K*1.5)),c,u,0,0,0));
            ans=min(ans,conv(.75,1,dn(c0+dn(K*.5)),dn(c1+dn(-K*.5)),c,u,0,0,0));
        }
        // At x>=1, R/H - xR - (x-1)U is a lower bound after taking the positive part.
        double a=dn(t+U),b=up(n.R+U);
        double maxx=up(up(up(2*u)+2)+up(1/H));
        ans=min(ans,conv(1,maxx,0,G,c,u,d,a,b));
        return ans;
    }
    // All nodes are closed boxes. Each retains its guaranteed slack,
    // plus bounds needed for the pair estimate on that box.
    int make(double a,double b,int h){
        const double H=levels[h];
        double bar=complement(b), barhi=up(1-a);
        double rmin=min(mul(a,complement(a)),mul(b,bar));
        double rmax=b<.5?up(b*up(1-b)):a>.5?up(a*barhi):.25;
        double u=divl(rmin,lh),U=up(rmax/l);
        double R=divl(sq(nn(max(dn(a-P),dn(p-b)))),lh);
        double K=up(2*rmax*kh[h]);
        if(a>0) K=up(K-mul(mul(divl(q,P),sq(bar)),L<false>(up(up(H*barhi)/a))));
        if(bar>0) K=up(K-mul(mul(divl(p,Q),sq(a)),L<false>(up(up(H*b)/bar))));
        if(4*P<=mul(sq(q),bar)) K=0;
        Node n={a,b,bar,barhi,0,u,U,R,nn(K),h,-1,-1};
        n.F=slack(n);
        nodes.push_back(n);
        return (int)nodes.size()-1;
    }
    void split(int i){
        Node n=nodes[i];
        if(n.left>=0)return;
        double m=(n.a+n.b)*.5;
        int left=make(n.a,m,n.h),right=make(m,n.b,n.h);
        nodes[i].left=left;
        nodes[i].right=right;
    }
    bool fine(Node const& n){return n.b-n.a<=1.e-10;}
    bool single(int i){
        Node n=nodes[i];
        if(n.F>=0)return true;
        if(fine(n)){
            fprintf(stderr,"individual %.12g %.12g H %.8g F %.12g u %.9g R %.9g K %.9g\n",n.a,n.b,levels[n.h],n.F,n.u,n.R,n.K);
            return false;
        }
        split(i);return single(nodes[i].left)&&single(nodes[i].right);
    }
    // The correction terms are all nonnegative. We may omit any suffix
    // as soon as the current upper bound is small enough.
    double bound(Node const& a,Node const& b,double target){
        double M=up(.5*up(nn(up(1-divl(a.a,Q)))*nn(up(1-divl(b.bar,P)))));
        if(M<=target)return M;
        double rho=sqr(mul(levels[a.h-1],levels[b.h-1]));
        if(!rho)return M;
        auto z=[&](double x,double Y){return Y>0?mul(rho,sqr(divl(x,Y))):0;};
        auto pos=[&](double x,double Y){return mul(x,nn(dn(.5-L<true>(z(x,Y)))));};
        auto neg=[&](double x,double Y){return divl(mul(x,z(x,Y)),6);};
        M=up(M-pos(mul(a.bar,b.a),up(a.b*b.barhi)));
        if(M<=target)return M;
        M=up(M-pos(mul(a.a,b.bar),up(a.barhi*b.b)));
        M=up(M-mul(divl(q,P),neg(mul(a.bar,b.bar),up(a.b*b.b))));
        M=up(M-mul(divl(p,Q),neg(mul(a.a,b.a),up(a.barhi*b.barhi))));
        return M;
    }
    bool cross(int i,int j){
        ++visits;
        Node a=nodes[i],b=nodes[j];
        double target=(a.F>=0 && b.F>=0)?sqr(mul(a.F,b.F)):-1;
        double M=target>=0?bound(a,b,target):2;
        if(M<=target)return true;
        if(fine(a)&&fine(b)){
            fprintf(stderr,"pair %.10g %.10g h %.7g %.7g k %.7g %.7g F %.10g %.10g M %.10g target %.10g\n",a.a,b.a,levels[a.h-1],levels[a.h],levels[b.h-1],levels[b.h],a.F,b.F,M,target);
            return false;
        }
        if(!fine(a)&&(fine(b)||a.F<0||(b.F>=0&&a.b-a.a>=b.b-b.a))){
            split(i);
            return cross(nodes[i].left,j)&&cross(nodes[i].right,j);
        }
        split(j);
        return cross(i,nodes[j].left)&&cross(i,nodes[j].right);
    }
    bool test(){
        int left[nh],right[nh];
        for(int i=0;i<nh;i++){
            left[i]=make(0,Q,i+1);right[i]=make(q,1,i+1);
            if(!single(left[i])||!single(right[i]))return false;
        }
        for(int i=0;i<nh;i++) for(int j=0;j<nh;j++)
            if(!cross(left[i],right[j]))return false;
        return true;
    }
};
int main(){
    assert(fegetround()==FE_TONEAREST);
    assert(up(0)==numeric_limits<double>::denorm_min());
    assert(dn(0)<0 && up(0)>0 && up(1)>1 && dn(1)<1);
    for(int i=1;i<=nh;i++) assert(levels[i]>levels[i-1]);
    assert(levels[0]==0 && levels[nh]==1);

    long long nodes=0,visits=0;
    for(int i=1;i<512;i++){
        Slice s(i/1024.,(i+1)/1024.);
        if(!s.test()){
            fprintf(stderr,"Unresolved slice %d/1024 to %d/1024\n",i,i+1);
            return 1;
        }
        nodes+=s.nodes.size();
        visits+=s.visits;
    }
    printf("Certified 511 parameter intervals covering [1/1024,1/2].\n");
    printf("Variance intervals per group: %d\n",nh);
    printf("Marginal intervals evaluated: %lld\n",nodes);
    printf("Pairs of intervals visited: %lld\n",visits);
    printf("All coefficient costs are strictly below 99/100.\n");
}
