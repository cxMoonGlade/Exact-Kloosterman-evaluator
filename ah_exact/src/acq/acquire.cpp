// Scaled AH construction by block polynomial elimination. No field parameter is used.
#include "../query/fastint.hpp"
#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using Z = mpz_class;
using fastint::mul;
using std::vector;
using Clock = std::chrono::steady_clock;
using Count = unsigned long long;
struct Stats {
    Count n, T, W, scalar, nodes, leaves, divisions, strassen, mul, products,
          largest_ks, largest_mod, coeff, residuals, fft_calls, largest_limbs, gmp_bits;
    double scalars, systems, solve, verify, assembly;
};
thread_local Stats* logptr;
void need(bool ok, const char* s) { if(!ok) throw std::runtime_error(s); }
int wt(int n) { return std::popcount(unsigned(n)); }
int fac(int n) { return n-wt(n); }
void trim(Z& x,int w) { mpz_fdiv_r_2exp(x.get_mpz_t(),x.get_mpz_t(),w); }
Z residue(Z x,int w) { trim(x,w); return x; }
void divide(Z& x,int k) {
    need(k>=0 && mpz_divisible_2exp_p(x.get_mpz_t(),k),"nonintegral quotient");
    x >>= k;
    logptr->divisions++;
}
Z inv(const Z& a,int w) { return fastint::inv2(a,w); }
struct Mat {
    int n,m;
    vector<Z> a;
    Mat(int n=0,int m=0):n(n),m(m),a(size_t(n)*m){}
    Z& operator()(int i,int j){return a[size_t(i)*m+j];}
    const Z& operator()(int i,int j)const{return a[size_t(i)*m+j];}
    void add(const Mat& b,int x,int y,int sign=1) {
        for(int i=0;i<b.n && x+i<n;i++) for(int j=0;j<b.m && y+j<m;j++)
            if(sign==1) (*this)(x+i,y+j)+=b(i,j); else (*this)(x+i,y+j)-=b(i,j);
    }
    Mat block(int x,int y,int h,int w) const {
        Mat b(h,w);
        for(int i=0;i<h && x+i<n;i++) for(int j=0;j<w && y+j<m;j++)
            b(i,j)=(*this)(x+i,y+j);
        return b;
    }
};
Mat operator+(Mat a,const Mat& b) { a.add(b,0,0);return a; }
Mat operator-(Mat a,const Mat& b) { a.add(b,0,0,-1);return a; }
constexpr int cutoff=32;
// Rectangular calls are divided into square tiles before using Strassen.
Mat mul(const Mat& a,const Mat& b) {
    int n=a.n,m=b.m,k=a.m;
    need(k==b.n,"dimension mismatch");
    Mat c(n,m);
    int h=std::max({n,m,k}), d=std::min({n,m,k});
    if(!d) return c;
    if(d<=cutoff) {
        logptr->mul+=Count(n)*m*k;
        for(int i=0;i<n;i++)for(int t=0;t<k;t++)if(a(i,t)!=0)
            for(int j=0;j<m;j++)fastint::addmul(c(i,j),a(i,t),b(t,j));
        return c;
    }
    if(h>2*d) {
        for(int i=0;i<n;i+=d)for(int j=0;j<m;j+=d)for(int t=0;t<k;t+=d)
            c.add(mul(a.block(i,t,d,d),b.block(t,j,d,d)),i,j);
        return c;
    }
    logptr->strassen++;
    d=(h+1)/2;
    auto A=a.block(0,0,d,d), B=a.block(0,d,d,d), C=a.block(d,0,d,d), D=a.block(d,d,d,d);
    auto E=b.block(0,0,d,d), F=b.block(0,d,d,d), G=b.block(d,0,d,d), H=b.block(d,d,d,d);
    auto p=mul(A+D,E+H),q=mul(C+D,E),u=mul(A,F-H),v=mul(D,G-E);
    auto w=mul(A+B,H),x=mul(C-A,E+F),y=mul(B-D,G+H);
    c.add(p+v-w+y,0,0); c.add(u+w,0,d);
    c.add(q+v,d,0); c.add(p-q+u+x,d,d);
    return c;
}
using Poly=vector<Mat>;
using Limb=mp_limb_t;
static_assert(GMP_NUMB_BITS==64);
Mat pack(const Poly& a,size_t slot) {
    Mat out(a[0].n,a[0].m);
    vector<Limb> buf(slot*a.size());
    for(size_t k=0;k<out.a.size();k++) {
        std::fill(buf.begin(),buf.end(),0);
        for(size_t i=0;i<a.size();i++){
            const auto& x=a[i].a[k];
            size_t l=mpz_size(x.get_mpz_t());
            need(l<=slot && x>=0,"invalid packed coefficient");
            if(l) std::copy_n(mpz_limbs_read(x.get_mpz_t()),l,buf.data()+slot*i);
        }
        mpz_import(out.a[k].get_mpz_t(),buf.size(),-1,sizeof(Limb),0,0,buf.data());
    }
    return out;
}
Poly convolution(const Poly& a,const Poly& b,int bits) {
    int n=a[0].n,m=b[0].m,k=a[0].m;
    size_t u=a.size(),v=b.size(),terms=std::min(u,v)*k;
    size_t slot=(2*size_t(bits)+std::bit_width(terms)+63)/64;
    logptr->products++;
    logptr->largest_ks=std::max<Count>(logptr->largest_ks,64*slot*std::max(u,v));
    Mat c=mul(pack(a,slot),pack(b,slot));
    Poly out(u+v-1,Mat(n,m));
    for(size_t ij=0;ij<c.a.size();ij++){
        auto z=c.a[ij].get_mpz_t();
        size_t len=mpz_size(z);
        need(len<=slot*out.size() && mpz_sgn(z)>=0,"Kronecker overflow");
        for(size_t t=0;t*slot<len;t++){
            mpz_import(out[t].a[ij].get_mpz_t(),std::min(slot,len-t*slot),-1,sizeof(Limb),0,0,
                       mpz_limbs_read(z)+t*slot);
            trim(out[t].a[ij],bits);
        }
    }
    return out;
}
// Solve all right sides. The leading block has an integral LDU factorization,
// and the diagonal valuations are known from factorials.
Mat solve_leaf(const Mat& a,const Mat& b,int base,int p,int e){
    int s=a.n,t=b.m;
    if(s==1) {
        int shift=fac(p)-fac(base);
        Z d=a(0,0); divide(d,shift); Z u=inv(d,e-shift);
        Mat x=b;
        for(auto& v:x.a) {divide(v,shift); v=mul(v,u); trim(v,e-shift);}
        return x;
    }
    int k=s/2,l=s-k;
    Mat leading(k,l+t);
    leading.add(a.block(0,k,k,l),0,0);leading.add(b.block(0,0,k,t),0,l);
    auto z=solve_leaf(a.block(0,0,k,k),leading,base,p,e);
    Mat bottom(l,l+t);
    bottom.add(a.block(k,k,l,l),0,0); bottom.add(b.block(k,0,l,t),0,l);
    bottom.add(mul(a.block(k,0,l,k),z),0,0,-1);
    for(auto& v:bottom.a)trim(v,e);
    auto x2=solve_leaf(bottom.block(0,0,l,l),bottom.block(0,l,l,t),base,p+k,e);
    Mat x(s,t); x.add(x2,k,0); x.add(z.block(0,l,k,t),0,0);
    x.add(mul(z.block(0,0,k,l),x2),0,0,-1);
    for(auto& v:x.a)trim(v,e);
    return x;
}
struct Solver {
    int n,r,T,extra;
    bool check;
    int a(int i) const {return r*wt(i);}
    int delta(int m,int u) const {return r*u+a(m-u)-a(m);}
    // A state has r normalized displacement columns and 2r normalized right sides.
    // Polynomial Y is monic with the leading identity implicit. X is a particular solution.
    // The packed result stores [Y-I*t^d | X], each of degree less than d.
    Mat tail(const Mat& state,const Poly& y,int p,bool audit) const {
        int s=state.n, k=int(y.size())*r, d=s/r, e=T-fac(p);
        int loss=fac(p+k)-fac(p), bits=e+extra;
        Poly h(d,Mat(r,r));
        for(int m=0;m<s;m++)for(int j=0;j<r;j++)
            h[m%d](m/d,j)=state(m,j)<<a(p+m);
        Poly scaled=y;
        for(size_t u=0;u<y.size();u++)for(auto& v:scaled[u].a){
            v<<=r*u; trim(v,bits);
        }
        Poly prod=convolution(h,scaled,bits);
        Mat out(s-k,3*r);
        for(int m=audit?0:k;m<s;m++) for(int j=0;j<3*r;j++){
            int row=m/d,off=m%d;
            Z v=prod[off](row,j);
            if(row && off+d<int(prod.size())) v+=prod[off+d](row-1,j);
            divide(v,a(p+m));
            if(j<r){
                // The leading identity shifts by k/r steps. Its contribution is
                // the boundary term for the next Schur complement.
                int u=k/r;
                if(m>=u)v+=state(m-u,j)<<delta(p+m,u);
            }else v=state(m,j)-v;
            trim(v,e);
            if(m<k) {
                need(v==0,"prefix residual is nonzero");
                logptr->residuals++;
            }else{
                divide(v,loss);
                out(m-k,j)=std::move(v);
            }
        }
        return out;
    }
    Poly solve(const Mat& state,int p) const {
        logptr->nodes++;
        int s=state.n,e=T-fac(p);
        if(s==r) {
            logptr->leaves++;
            Mat b=state;
            for(int i=0;i<r;i++)for(int j=0;j<r;j++){
                b(i,j)=0;
                if(i)b(i,j)=residue(-(state(i-1,j)<<delta(p+i,1)),e);
            }
            Poly y{solve_leaf(state.block(0,0,r,r),b,p,p,e)};
            if(check)tail(state,y,p,true);
            return y;
        }
        int d=s/r,k=d/2,l=d-k;
        auto left=solve(state.block(0,0,k*r,3*r),p);
        auto right=solve(tail(state,left,p,check),p+k*r);
        Poly yl;
        yl.reserve(k);
        for(auto& x:left)yl.push_back(x.block(0,0,r,r));
        Poly y=convolution(yl,right,e);
        y.emplace_back(r,3*r);
        for(int i=0;i<k;i++){
            y[i+l].add(yl[i],0,0);
            y[i].add(left[i].block(0,r,r,2*r),0,r);
        }
        for(int i=0;i<l;i++)y[i+k].add(right[i],0,0);
        for(auto& c:y)for(auto& v:c.a)trim(v,e);
        if(check && p+s!=n)tail(state,y,p,true);
        return y;
    }
};

Z root(int bits) {
    Z w=1;
    for(int t=1;t<bits;) {
        int prev=t; t+=std::min(bits-t,t);
        Z y=1+w,d=1,pow=w,wi=inv(w,t);
        for(int j=2,deg=4;deg-j-1<t;j++,deg*=2) {
            pow=residue(mul(w,mul(pow,pow)),t);
            Z term=pow<<(deg-j-1);
            y+=term;
            d+=residue(mul(term,wi),t)*(deg-1);
        }
        need(mpz_divisible_2exp_p(y.get_mpz_t(),prev),"Hensel root");
        w=residue(w-mul(y,inv(d,t)),t);
    }
    return w;
}
struct Scalars {
    int n;
    Z pi;
    vector<Z> phi;
    Mat v;
    Scalars(int n,int W):n(n),phi(n),v(n,3){
        auto w=root(2*n);
        pi=residue(w<<1,n);
        Z pi_full=w<<1,top=pi_full,unit=w,power=pi_full;
        phi[1]=1;
        for(int d=2;d<n;d*=2) {
            power=residue(mul(power,power),2*n); unit=residue(mul(unit,unit),n);
            top=residue(2*top+power,2*n);
            Z q=top;
            divide(q,d);
            phi[d]=residue(mul(q,inv(unit,n)),n);
            need(int(mpz_scan1(phi[d].get_mpz_t(),0))==d-1,"potential valuation");
        }
        vector<Z> eps(2*n);
        eps[0]=1;
        for(int k=1;k<2*n;k++) {
            Z u=0;
            for(int j=1;j<=k;j*=2)u+=eps[k-j];
            int s=std::countr_zero(unsigned(k)),e=3*n-fac(k);
            divide(u,s); eps[k]=residue(mul(u,inv(k>>s,e)),e);
        }
        Z z=1;
        for(int k=0;k<n;k++){
            if(k)v(k,0)=residue(mul(z,eps[2*k-1]),n);
            v(k,1)=residue(mul(z,eps[2*k]),n);
            z=residue(mul(z,pi),n);
            v(k,2)=residue(mul(z,eps[2*k+1]),n);
        }
        logptr->scalar=std::max(3*n,W+n);
    }
    Mat systems(const Solver& sol,int W) const {
        int n=sol.n,r=sol.r,T=sol.T;
        vector<Z> z(n);
        z[0]=1;
        for(int m=1;m<n;m++){
            Z num=2*z[m-1];
            for(int d=2;d<=m;d*=2)num+=(mul(phi[d],z[m-d]))<<d;
            int s=std::countr_zero(unsigned(m)),e=W+n-fac(m);
            divide(num,s);
            z[m]=residue(mul(num,inv(m>>s,e)),e);
            need(int(mpz_scan1(z[m].get_mpz_t(),0))==wt(m),"zeta valuation");
        }
        Poly a(n,Mat(1,1)),b(n,Mat(1,3));
        for(int k=0;k<n;k++){
            a[k](0,0)=residue(z[k],W);
            for(int i=0;i<3;i++)b[k](0,i)=residue(v(k,i)<<k,W);
        }
        auto w=convolution(a,b,W);
        Mat out(n,3*r);
        for(int m=0;m<n;m++){
            Z zm=m?z[m-1]:Z(0);
            vector<Z> f(r+1),g(r+1),h(r+1);
            f[0]=g[0]=h[0]=1;
            for(int i=1;i<=r;i++){
                f[i]=residue(mul(f[i-1],z[m]),W);
                g[i]=residue(mul(g[i-1],w[m](0,1)),W);
                h[i]=residue(mul(h[i-1],w[m](0,2)),W);
            }
            Z u=1,vminus=1,t=1;
            for(int i=0;i<r;i++){
                out(m,i)=(mul(f[r-i],u))<<i;
                out(m,r+i)=mul(g[r-i],vminus);
                out(m,2*r+i)=mul(mul(h[r-i],g[i]),t);
                for(int j=i;j<3*r;j+=r) {
                    divide(out(m,j),sol.a(m));
                    trim(out(m,j),T);
                }
                u=residue(mul(u,zm),W);
                vminus=residue(mul(vminus,w[m](0,0)),W);
                t=residue(mul(t,pi),W);
            }
        }
        return out;
    }
};
double lap(Clock::time_point& t){
    auto now=Clock::now();double sec=std::chrono::duration<double>(now-t).count();t=now;return sec;
}
} // namespace

extern "C" int acquire(int N,int r,int mode,int audit,unsigned char* out,Stats* st,
                       char* error,size_t cap) {
    try{
        logptr=st;
        *st={};
        fastint::reset();
        need(N>=2 && r>=2 && (long long)N*r< (1<<26),"invalid dimensions or host index range exceeded");
        int M=(N*r+1)/2+r,full=((M+r-1)/r)*r,n=full;
        int T=(mode==2?2:1)*M+fac(n-1);
        if(mode==0){
            // The repeated-node bound only needs M-ru bits of coordinate ru+j.
            for(int u=1;u<=full/r;u++){
                int s=r*u, L=std::bit_width(unsigned(s-1))-1;
                int target=M+(r-1)*L;
                if(s+r*fac(u)>=target && target<=T){
                    n=s; T=target;
                    break;
                }
            }
        }
        int extra=r*(std::bit_width(unsigned(n))-1),W=T+extra;
        Solver sol{n,r,T,extra,bool(audit)};
        st->n=n;st->T=T;st->W=W;st->largest_mod=std::max(3*n,W+n);
        auto t=Clock::now();
        Scalars sc(full,W);
        st->scalar=std::max(3*full,W+n); st->largest_mod=st->scalar;
        st->scalars=lap(t);
        Mat initial=sc.systems(sol,W);
        st->systems=lap(t);
        Poly y=sol.solve(initial,0);
        st->solve=lap(t);
        sol.tail(initial,y,0,true);
        st->verify=lap(t);
        int bytes=(M+7)/8;
        std::fill_n(out,size_t(M)*r*bytes,0);
        Z piu=1,step=fastint::pow2mod(sc.pi,r,M);
        for(int d=0;d*r<M;d++){
            int u=d/2,off=r*(1+d%2);
            need(u<int(y.size()),"prefix too short for coefficient");
            for(int j=0;j<r && d*r+j<M;j++)for(int i=0;i<r;i++){
                const auto& kappa=y[u](j,off+i);
                need(mpz_divisible_2exp_p(kappa.get_mpz_t(),r*(u+d%2)+j),"coordinate valuation");
                Z coeff=residue(mul(kappa,piu),M);
                need(mpz_divisible_2exp_p(coeff.get_mpz_t(),r*d+j),"coefficient valuation");
                if(d==0 && j<=i) need(mpz_tstbit(coeff.get_mpz_t(),j)==(i==j),"row residue");
                mpz_export(out+(size_t(d*r+j)*r+i)*bytes,nullptr,-1,1,0,0,coeff.get_mpz_t());
                st->coeff++;
            }
            if(d%2)piu=residue(mul(piu,step),M);
        }
        st->assembly=lap(t);
        st->fft_calls=fastint::counts.fft_calls;
        st->largest_limbs=fastint::counts.largest_limbs;
        st->gmp_bits=fastint::limit_bits;
        return 0;
    }catch(const std::exception& ex){
        std::snprintf(error,cap,"%s",ex.what());return 1;
    }
}
