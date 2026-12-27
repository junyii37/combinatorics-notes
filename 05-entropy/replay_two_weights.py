"""Replay the two-weight proof inequalities with rational and integer arithmetic.

Run alongside verify_two_weights.cpp and two-weights.txt. The program inserts
instrumentation in memory, compiles a temporary copy with GCC and GMP and
compares the result with the output of the unmodified verifier. Do not pass -O
to Python. No original source is edited.
"""
import tempfile
import subprocess
from pathlib import Path

program=Path("verify_two_weights.cpp").read_text()
def sub1(before,after):
    global program
    assert program.count(before)==1,(before,program.count(before))
    program=program.replace(before,after)

# Exact dyadic coefficient and endpoint checks.
sub1('#include <cfenv>',r"""#include <cfenv>
#include <gmpxx.h>
using Rat=mpq_class;
inline Rat sqQ(const Rat& x){return Rat(x*x);}
inline Rat posQ(const Rat& x){return x>0?x:Rat(0);}
struct AuditCross {int used; double data[4]; double vals[4];} cert;
static long long tangent_count=0,convex_count=0;
static long long exact_coeff=0,exact_box=0,exact_quadratic=0,exact_pair=0,exact_corr=0;
""")
sub1('c=divl(c,up(2.25+nn(up(up(1/l)-6))));',r"""
        c=divl(c,up(2.25+nn(up(up(1/l)-6))));
        ++exact_coeff;
        Rat low(p),high(P),lmin=low*(1-low),lmax=high*(1-high);
        assert(1024*low==long(exact_coeff) && 1024*high==long(exact_coeff)+1);
        Rat C(par.c),D(d),E(e),F(f);
        assert(C>=0 && D>0 && E>0 && F>0 && 100*(C+4*D+E+F)<99);
        assert(Rat(q)<=1-high && Rat(Q)>=1-low && Rat(l)<=lmin && Rat(lh)>=lmax);
        assert(Rat(c)*(Rat(9,4)+posQ(1/lmin-6))<=C);
""")

sub1("struct Node{",r"""
using Count=__uint128_t;
static Count tally;
static constexpr Count whole=Count(1)<<100;
static long long single_count=0;
static int max_depth=0;
static double minimum_single=1e30,minimum_cross=1e30;
struct Node{""")
sub1("int h,left,right;","int h,left,right; int depth=0;")
sub1('double h=c*.5+2*d*w*w;',r'''++convex_count;
    assert(l>=0 && l<=r && c>=0 && d>=0 && w>=0);
    double h=c*.5+2*d*w*w;''')
sub1('if(y>0 && b>0){',r'''assert(y>=0 && b>=0);
        if(y>0 && b>0){
            ++tangent_count; Rat A0(A),B0(B);''')
sub1('B=dn(B-up(up(2*b*y)*f));',r'''B=dn(B-up(up(2*b*y)*f));
            assert(Rat(A)<=A0+Rat(b)*Rat(y)*(2*Rat(e)-Rat(y)));
            assert(Rat(B)<=B0-2*Rat(b)*Rat(y)*Rat(f));''')
sub1('return dn(A+dn(B*(B>0?l:r)));',r'''
    double val=dn(A+dn(B*(B>0?l:r)));
    Rat z(val),rA(A),rB(B);
    assert(z<=rA+rB*Rat(l));
    assert(z<=rA+rB*Rat(r));
    return val;''')

# Every L call receives a second, integer-only enclosure.
sub1("template<bool upper> double L(double x){","template<bool upper> double original_L(double x){")
sub1("// Lower bound for min on [l,r] of",r"""
#include <unordered_map>
using Int=mpz_class;
static constexpr int precision_bits=80;
static const Int unit=Int(1)<<precision_bits;
static Int quotient(Int x,const Int& y,bool high){
    assert(y>0);
    if(high)mpz_cdiv_q(x.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
    else mpz_fdiv_q(x.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
    return x;
}
static Int reduced(Int x,bool high){
    if(high)mpz_cdiv_q_2exp(x.get_mpz_t(),x.get_mpz_t(),precision_bits);
    else mpz_fdiv_q_2exp(x.get_mpz_t(),x.get_mpz_t(),precision_bits);
    return x;
}
static Int scaled(double x,bool high){
    assert(isfinite(x) && x>=0);
    Rat q(x);
    return quotient(q.get_num()*unit,q.get_den(),high);
}
static const Int& coef(int j,bool high){
    static Int values[2][26];
    Int& z=values[high][j];
    if(z==0)z=quotient(unit,Int((j+1)*(j+2)),high);
    return z;
}
static Int integer_L(const Int& x,bool high){
    assert(x>=0);
    if(x==0)return unit/2;
    if(8*x<=unit){
        Int u=0;
        for(int j=high?24:25;j>=0;--j){
            bool d=(j&1)?!high:high;
            u=coef(j,d)-reduced(x*u,!d);
        }
        assert(u>=0);
        return u;
    }
    Int square=unit*(unit+x),u;
    mpz_sqrt(u.get_mpz_t(),square.get_mpz_t());
    assert(u*u<=square && (u+1)*(u+1)>square);
    if(!high)++u;
    u-=unit;
    assert(u>0 && u<x);
    Int v=integer_L(u,high),w=2*unit+u;
    return quotient(unit*(unit*unit+2*(unit+u)*v),w*w,high);
}
static long long audit_calls[2];
static unordered_map<double,double> seen[2];
static double xmax;
template<bool upper> double L(double x){
    double y=original_L<upper>(x);
    ++audit_calls[upper];
    assert(x>=0 && isfinite(x) && y>=0 && isfinite(y));
    xmax=max(xmax,x);
    auto inserted=seen[upper].emplace(x,y);
    if(!inserted.second){
        assert(inserted.first->second==y);
        return y;
    }
    Int result=integer_L(scaled(x,!upper),upper);
    Int stored=scaled(y,!upper);
    if(upper)assert(stored>=result);
    else assert(stored<=result);
    return y;
}
// Lower bound for min on [l,r] of""")

# Exact minimization of the piecewise quadratic envelopes.
sub1('    int make(double a,double b,int h){',r"""
    void exact_F(const Node& n){
        ++exact_box;
        const Rat a(n.a),b(n.b),p0(p),p1(P),q0=1-p1,q1=1-p0;
        const Rat l0=p0*q1,l1=p1*q0,H(levels[n.h]);
        const Rat u(n.u),U(n.uh),R(n.R),F(n.F),K(n.K);
        assert(a>=0 && a<b && b<=1 && H>0 && H<=1);
        const Rat rmax=a>Rat(1,2)?Rat(a*(1-a)):b<Rat(1,2)?Rat(b*(1-b)):Rat(1,4);
        assert(u>=0 && u*l1<=a*(1-a) && u*l1<=b*(1-b) && U*l0>=rmax);
        assert(R>=0 && R*l1<=sqQ(posQ(std::max(Rat(p0-b),Rat(a-p1)))));
        assert(K>=0);
        if(sqQ(q0)*(1-b)<4*p1){
            const double h=levels[n.h];
            if(h<1){
                double xi=up(h/complement(h));
                assert(Rat(xi)*(1-H)>=H);
                assert(Rat(kh[n.h])>=1-Rat(L<false>(xi)));
            }else assert(kh[n.h]>=1);
            Rat khat=2*rmax*Rat(kh[n.h]);
            if(n.a>0){
                double xi=up(up(h*n.barhi)/n.a);
                assert(Rat(xi)*a>=H*(1-a));
                khat-=q0/p1*sqQ(1-b)*Rat(L<false>(xi));
            }
            if(n.bar>0){
                double xi=up(up(h*n.b)/n.bar);
                assert(Rat(xi)*(1-b)>=H*b);
                khat-=p0/q1*sqQ(a)*Rat(L<false>(xi));
            }
            assert(K>=khat);
        }
        const Rat gamma(c),D(d),E(e),G=E*R/H+Rat(f)*u,t=R/H;
        const Rat A=D*t*t+2*D*t*u-F,B=G-H*D*t*t-2*D*t*u,kappa=D*u*u-K;
        const Rat zero(0),one(1),half(1,2),three_q(3,4);
        auto check_poly=[&](Rat xa,Rat xb,Rat aa,Rat bb,Rat cc,bool large){
            Rat cuts[4]={xa,xb,2*u,large?Rat((t+U)/(R+U)):Rat(0)};
            std::sort(cuts,cuts+4);
            for(int i=0;i<3;i++){
                const Rat& x=cuts[i];const Rat& y=cuts[i+1];
                if(x<xa||y>xb||x==y)continue;
                Rat g0(aa),g1(bb),g2(cc);
                if(u>x/2){
                    g0+=gamma*u*u;g1-=gamma*u;g2+=gamma/4;
                }
                if(large && t+U>(R+U)*x){
                    g0+=D*sqQ(t+U);g1-=2*D*(t+U)*(R+U);g2+=D*sqQ(R+U);
                }
                ++exact_quadratic;
                assert(g2>=0 && g0+x*(g1+x*g2)>=0 && g0+y*(g1+y*g2)>=0);
                if(g2>0 && 2*g2*x< -g1 && -g1<2*g2*y)
                    assert(4*g2*g0>=g1*g1);
            }
        };
        if(kappa>=0)check_poly(zero,one,A+kappa,B-2*kappa,kappa,false);
        else{
            check_poly(zero,half,A+kappa,B+kappa*(-2+1/(2-H)),zero,false);
            check_poly(half,three_q,A+5*kappa/4,B-3*kappa/2,zero,false);
            check_poly(three_q,one,A+kappa/2,B-kappa/2,zero,false);
        }
        assert(R+U>0 && G>=0);
        check_poly(one,2*u+2+1/H,-F,G,zero,true);
    }
    void exact_M(const Node& a,const Node& b,double M){
        ++exact_pair;
        assert(a.F>=0 && b.F>=0);
        assert(M<=0 || sqQ(Rat(M))<=Rat(a.F)*Rat(b.F));
        const Rat p0(p),p1(P),q0=1-p1,q1=1-p0,r0(a.a),r1(a.b),s0(b.a),s1(b.b);
        Rat val=posQ(1-r0/q1)*posQ(1-(1-s1)/p1)/2;
        const Rat rho2=Rat(levels[a.h-1])*Rat(levels[b.h-1]);
        auto corr=[&](int index,Rat lo,Rat hi){
            ++exact_corr;
            Rat z(cert.data[index]);
            assert(lo>=0 && hi>0 && z>=0 && z*z*hi<=rho2*lo);
            if(index<2){
               Rat w(cert.vals[index]);assert(w>=0);
               val-=lo*posQ(Rat(1,2)-w);
            }else if(index==2) val-=q0/p1*lo*z/6;
            else val-=p0/q1*lo*z/6;
        };
        assert(cert.used==0||cert.used==1||cert.used==4);
        if(cert.used>0)corr(0,(1-r1)*s0,r1*(1-s0));
        if(cert.used==4){
            corr(1,r0*(1-s1),(1-r0)*s1);
            corr(2,(1-r1)*(1-s1),r1*s1);
            corr(3,r0*s0,(1-r0)*(1-s0));
        }
        assert(Rat(M)>=val);
    }
    int make(double a,double b,int h){
""")

sub1("n.F=slack(n);","n.F=slack(n); exact_F(n);")

# Capture the actual directed arguments for all pair corrections.
sub1('double M=up(.5*up(nn(up(1-divl(a.a,Q)))','cert.used=0; double M=up(.5*up(nn(up(1-divl(a.a,Q)))')
sub1('auto pos=[&](double x,double Y){return mul(x,nn(dn(.5-L<true>(z(x,Y)))));};',r"""
        auto pos=[&](double x,double Y){
            double zz=z(x,Y), value=L<true>(zz);
            assert(cert.used<2);
            cert.data[cert.used]=zz;cert.vals[cert.used]=value;++cert.used;
            return mul(x,nn(dn(.5-value)));
        };""")
sub1('auto neg=[&](double x,double Y){return divl(mul(x,z(x,Y)),6);};',r"""
        auto neg=[&](double x,double Y){
            double zz=z(x,Y);
            assert(cert.used>=2&&cert.used<4);
            cert.data[cert.used++]=zz;
            return divl(mul(x,zz),6);
        };""")

# Verify the full partition and replay all accepted inequalities.
sub1('nodes[i].right=right;',r"""nodes[i].right=right;
        assert(n.a<m && m<n.b && nodes[left].a==n.a && nodes[left].b==m);
        assert(nodes[right].a==m && nodes[right].b==n.b);
        assert(nodes[left].h==n.h && nodes[right].h==n.h);
        nodes[left].depth=nodes[right].depth=n.depth+1;
""")

sub1("if(n.F>=0)return true;",r"""if(n.F>=0){
            assert(n.depth>=0 && n.depth<100);
            ++single_count;
            minimum_single=min(minimum_single,n.F);
            tally+=whole>>n.depth;
            return true;
        }""")
sub1("if(M<=target)return true;",r"""if(M<=target){
            int dep=a.depth+b.depth;
            assert(dep>=0 && dep<100);
            max_depth=max(max_depth,dep);
            tally+=whole>>dep;
            exact_M(a,b,M);
            minimum_cross=min(minimum_cross,target-M);
            return true;
        }""")
sub1('if(!single(left[i])||!single(right[i]))return false;',r"""
            assert(q<=1-P && Q>=1-p && nodes[left[i]].a==0 && nodes[left[i]].b==Q);
            assert(nodes[right[i]].a==q && nodes[right[i]].b==1 && nodes[left[i]].h==i+1 && nodes[right[i]].h==i+1);
            tally=0; if(!single(left[i]))return false; assert(tally==whole);
            tally=0; if(!single(right[i]))return false; assert(tally==whole);""")
sub1('if(!cross(left[i],right[j]))return false;',r"""{tally=0; if(!cross(left[i],right[j]))return false; assert(tally==whole);}""")
sub1('    printf("Certified',r"""
    fprintf(stderr,"L calls %lld %lld, distinct %zu %zu, maximum input %.15g\n",
            audit_calls[0],audit_calls[1],seen[0].size(),seen[1].size(),xmax);
    printf("Certified""")
sub1('    printf("Certified',r"""
    fprintf(stderr,"GMP exact coefficients %lld boxes %lld polynomial intervals %lld pairs %lld correction bounds %lld\n",exact_coeff,exact_box,exact_quadratic,exact_pair,exact_corr);
    printf("Certified""")

sub1('    printf("Certified',r"""
    fprintf(stderr,"single leaves %lld, maximum pair depth %d, tangents %lld, affine bounds %lld\n",
            single_count,max_depth,tangent_count,convex_count);
    fprintf(stderr,"minimum single %.14g, minimum pair margin %.14g\n",minimum_single,minimum_cross);
    printf("Certified""")

# Build from standard input, then remove the temporary executable.
cc=["g++","-std=c++17","-O3","-ffp-contract=off","-fno-fast-math",
    "-frounding-math","-pipe","-Wall","-Wextra","-pedantic"]
if not __debug__:
    raise RuntimeError("Keep Python assertions enabled.")
with tempfile.TemporaryDirectory(prefix="entropy-replay-") as tmp:
    exe = Path(tmp).resolve() / "checker"
    subprocess.run(cc+["-x","c++","-","-lgmpxx","-lgmp","-o",str(exe)],
                   input=program.encode(),check=True)
    result = subprocess.run([str(exe)],check=True,capture_output=True)
    assert result.stdout == Path("two-weights.txt").read_bytes()
    print(result.stderr.decode(),end="")
    print(result.stdout.decode(),end="")
