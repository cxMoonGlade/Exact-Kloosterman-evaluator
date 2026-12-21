#pragma once
#include "fastint.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>

namespace ah {
using namespace std;
using U = mp_limb_t;
static_assert(GMP_NUMB_BITS == 64 && endian::native == endian::little);

struct Stats {
    uint64_t conv, packed, simd, largest_bits, packed_input_limbs, matrix_calls;
    uint64_t products, contractions, tau, strassen_nodes, resultant_steps;
    uint64_t lift_ns, specialization_ns, flag_ns, norms_ns, verify_ns, fft_calls, largest_limbs;
};
inline thread_local Stats *stats;
inline thread_local bool audit;
inline auto now() { return chrono::steady_clock::now(); }
inline uint64_t elapsed(chrono::steady_clock::time_point start) {
    return chrono::duration_cast<chrono::nanoseconds>(now()-start).count();
}
inline void require(bool ok, const char *msg) {
    if (!ok) throw runtime_error(msg);
}
inline int limbs(int e) { return (e-1)/64+1; }
inline U mask(int e) { return ~U(0) >> ((64-e)&63); }
inline mpz_class mod(const mpz_class &a, int e) {
    mpz_class z;
    mpz_fdiv_r_2exp(z.get_mpz_t(), a.get_mpz_t(), e);
    return z;
}

// Coefficients are stored as consecutive, little-endian blocks. A narrowing
// conversion reads only the low limbs requested, even at deep recursion.
struct P {
    int n, e, w;
    vector<U> a;
    P(int n=0, int e=1): n(n),e(e),w(limbs(e)),a(size_t(n)*w) {}
    U* operator[](int i) { return a.data()+size_t(i)*w; }
    const U* operator[](int i) const { return a.data()+size_t(i)*w; }
    bool zero() const { return all_of(a.begin(),a.end(),[](U x){return !x;}); }
    bool operator==(const P &y) const { return n==y.n && e==y.e && a==y.a; }
    mpz_class get(int i) const {
        mpz_class z;
        mpz_import(z.get_mpz_t(), w, -1, sizeof(U), 0, 0, (*this)[i]);
        return z;
    }
    void set(int i, const mpz_class &x) {
        auto y=mod(x,e);
        fill_n((*this)[i],w,0);
        mpz_export((*this)[i],nullptr,-1,sizeof(U),0,0,y.get_mpz_t());
    }
    void trim() {
        if (e%64) for(int i=0;i<n;i++) (*this)[i][w-1]&=mask(e);
    }
    P slice(int begin, int length, int width=0, int stride=1) const {
        P z(length,width?width:e);
        if (stride==1 && w==z.w && begin>=0 && begin<n) {
            copy_n((*this)[begin],size_t(min(length,n-begin))*w,z.a.data());
        } else {
            for(int i=0,j=begin;i<length;i++,j+=stride)
                if(j>=0 && j<n) copy_n((*this)[j],min(w,z.w),z[i]);
        }
        if(z.e<e) z.trim();
        return z;
    }
    P fit(int width) const { return slice(0,n,width); }
    P rev() const { return slice(n-1,n,e,-1); }
    // Change precision while multiplying (s>0) or exactly dividing (s<0).
    P shift(int s, int width) const {
        if(!s) return fit(width);
        P z(n,width);
        if(s>0 && s>=width) return z;
        const int off=abs(s)/64, b=abs(s)%64;
        for(int i=0;i<n;i++) {
            const U *src=(*this)[i];
            if(s>0) {
                int L=min(z.w-off,w);
                if(b) {
                    U carry=mpn_lshift(z[i]+off,src,L,b);
                    if(z.w>off+L) z[i][off+L]=carry;
                } else copy_n(src,L,z[i]+off);
            } else {
                require(off<w && (off==0 || mpn_zero_p(src,off)) &&
                        (!b || !(src[off]&mask(b))),"inexact binary division");
                int L=min(z.w,w-off);
                if(b) {
                    mpn_rshift(z[i],src+off,L,b);
                    if(L<w-off) z[i][L-1]|=src[off+L]<<(64-b);
                } else copy_n(src+off,L,z[i]);
            }
        }
        z.trim();
        return z;
    }
    void accum(const P &y, int sign=1) {
        require(e==y.e && n==y.n,"addition shape");
        if(w==1) {
            U m=mask(e);
            if(sign>0) for(int i=0;i<n;i++) a[i]=(a[i]+y.a[i])&m;
            else for(int i=0;i<n;i++) a[i]=(a[i]-y.a[i])&m;
            return;
        }
        for(int i=0;i<n;i++) {
            if(sign>0) mpn_add_n((*this)[i],(*this)[i],y[i],w);
            else mpn_sub_n((*this)[i],(*this)[i],y[i],w);
        }
        trim();
    }
    P operator-() const {
        P z(n,e);
        z.accum(*this,-1);
        return z;
    }
};
inline P operator+(P a, const P &b){a.accum(b);return a;}
inline P operator-(P a, const P &b){a.accum(b,-1);return a;}
inline P constant(int n,int e,U value=1) {
    P z(n,e);
    z.a[0]=value; z.trim();
    return z;
}
template<class T>
inline void madd(T * __restrict__ out,const T * __restrict__ x,T q,int len) {
    for(int j=0;j<len;j++) out[j]+=unsigned(1)*q*x[j];
}
template<class T>
inline void school(const P &x,const P &y,P &z) {
    T Y[160]={},Z[320]={};
    for(int j=0;j<y.n;j++) Y[j]=T(y.a[j]);
    for(int i=0;i<x.n;i++) if(x.a[i]) madd(Z+i,Y,T(x.a[i]),y.n);
    auto m=mask(x.e);
    for(int i=0;i<z.n;i++) z.a[i]=Z[i]&m;
}
inline P mul(const P &x,const P &y) {
    require(x.e==y.e && x.n && y.n,"product shape");
    ++stats->conv;
    int e=x.e, n=x.n+y.n-1;
    P z(n,e);
    if(e<=64 && x.n<=160 && y.n<=160) {
        ++stats->simd;
        if(e<=16) school<uint16_t>(x,y,z);
        else if(e<=32) school<uint32_t>(x,y,z);
        else school<U>(x,y,z);
        return z;
    }
    if(x.zero() || y.zero()) return z;
    ++stats->packed;
    int w=x.w;
    int k=limbs(2*e+bit_width(unsigned(min(x.n,y.n)-1)));
    size_t L=size_t(x.n)*k,R=size_t(y.n)*k;
    stats->largest_bits=max<uint64_t>(stats->largest_bits,max(L,R)*64);
    stats->packed_input_limbs+=L+R;
    vector<U> storage(2*(L+R));
    U *a=storage.data(), *b=a+L, *c=b+R;
    for(int i=0;i<x.n;i++) copy_n(x[i],w,a+size_t(i)*k);
    for(int i=0;i<y.n;i++) copy_n(y[i],w,b+size_t(i)*k);
    fastint::mul_limbs(c,a,L,b,R);
    for(int i=0;i<n;i++) copy_n(c+size_t(i)*k,w,z[i]);
    z.trim();
    return z;
}
inline P inv_series(const P &h,int len) {
    require(h.get(0)==1,"non-monic modulus");
    P z=constant(1,h.e);
    while(z.n<len) {
        int k=min(2*z.n,len);
        P residual=constant(k,h.e,2)-mul(h.slice(0,k),z).slice(0,k);
        z=mul(z,residual).slice(0,k);
    }
    return z;
}
}
