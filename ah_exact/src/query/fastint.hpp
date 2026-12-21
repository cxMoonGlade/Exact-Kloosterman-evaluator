#pragma once
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <gmpxx.h>
#include <stdexcept>
#include <vector>

#ifndef AH_GMP_LEAF_BITS
#define AH_GMP_LEAF_BITS 1048576
#endif

// Local counters keep independently compiled libraries (and their cutoffs)
// separate even when both are loaded into the same Python process.
namespace fastint {
namespace {
using Z = mpz_class;
using Limb = mp_limb_t;
using Size = std::size_t;
constexpr Size limit_bits = AH_GMP_LEAF_BITS;
static_assert(limit_bits>=1024 && limit_bits%64==0 && GMP_NUMB_BITS==64);
struct Counts { std::uint64_t fft_calls, largest_limbs; };
thread_local Counts counts{};
inline void reset(){ counts={}; }
inline bool small(Size n) {
    counts.largest_limbs=std::max<std::uint64_t>(counts.largest_limbs,n);
    return n<=limit_bits/64;
}
inline Size span(const Z &x,const Z &y) {
    return std::max(mpz_size(x.get_mpz_t()),mpz_size(y.get_mpz_t()));
}
inline Z mod2(const Z &x,Size bits) {
    Z z;
    mpz_fdiv_r_2exp(z.get_mpz_t(),x.get_mpz_t(),bits);
    return z;
}
inline Z mul(const Z &,const Z &);

// Arithmetic modulo 2^b+1. Inputs are canonical, so all unreduced products
// are at most 2^(2b) and require only one subtraction of the high half.
struct Fermat {
    Size b;
    Z modulus;
    explicit Fermat(Size b):b(b),modulus((Z(1)<<b)+1){}
    Z reduce(const Z &x) const {
        Z z=mod2(x,b)-(x>>b);
        if(z<0) z+=modulus;
        return z;
    }
    Z rotate(const Z &x,Size k) const {
        if(!k) return x;
        Z z=reduce(x<<(k%b));
        if(k>=b && z!=0) z=modulus-z;
        return z;
    }
    void fft(std::vector<Z> &a,bool inverse) const {
        Size n=a.size();
        for(Size i=1,j=0;i<n;i++) {
            Size k=n/2;
            while(j&k) { j^=k; k>>=1; }
            j^=k;
            if(i<j) std::swap(a[i],a[j]);
        }
        for(Size len=2;len<=n;len*=2) {
            Size delta=2*b/len;
            for(Size i=0;i<n;i+=len) for(Size j=0;j<len/2;j++) {
                Size k=j*delta;
                Z &u=a[i+j], &v=a[i+j+len/2];
                Z y=rotate(v,inverse && k ? 2*b-k : k);
                v=u-y;
                if(v<0) v+=modulus;
                u+=y;
                if(u>=modulus) u-=modulus;
            }
        }
        if(inverse) {
            Size k=2*b-std::countr_zero(n);
            for(auto &x:a) x=rotate(x,k);
        }
    }
};
inline void read_chunks(std::vector<Z> &v,const Z &a,Size width) {
    Size len=mpz_size(a.get_mpz_t());
    auto p=mpz_limbs_read(a.get_mpz_t());
    for(Size i=0;i<len;i+=width)
        mpz_import(v[i/width].get_mpz_t(),std::min(width,len-i),-1,sizeof(Limb),0,0,p+i);
}
inline Z fft_product(const Z &a,const Z &b,Size limbs) {
    if(!a || !b) return 0;
    ++counts.fft_calls;
    Size p=(std::bit_width(limbs*64)-1)/2;
    Size m=Size(1)<<p;
    Size w=(2*limbs+m-1)/m;
    Size ring_bits=((128*w+p+m-1)/m)*m;
    Fermat F(ring_bits);
    std::vector<Z> u(m),v(m);
    read_chunks(u,a,w);
    read_chunks(v,b,w);
    F.fft(u,false);
    F.fft(v,false);
    for(Size i=0;i<m;i++) u[i]=F.reduce(mul(u[i],v[i]));
    F.fft(u,true);
    Z carry=0,z;
    std::vector<Limb> data(m*w);
    for(Size i=0;i<m;i++) {
        carry+=u[i];
        Size len=std::min(w,mpz_size(carry.get_mpz_t()));
        if(len) std::copy_n(mpz_limbs_read(carry.get_mpz_t()),len,data.data()+i*w);
        carry>>=64*w;
    }
    if(carry!=0) throw std::runtime_error("unexpected transform carry");
    mpz_import(z.get_mpz_t(),data.size(),-1,sizeof(Limb),0,0,data.data());
    if((a<0)!=(b<0)) z=-z;
    return z;
}
inline Z mul(const Z &a,const Z &b) {
    Size limbs=span(a,b);
    if(small(limbs)) return a*b;
    return fft_product(a,b,limbs);
}
inline void addmul(Z &acc,const Z &a,const Z &b) {
    Size limbs=span(a,b);
    if(small(limbs)) mpz_addmul(acc.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
    else acc+=fft_product(a,b,limbs);
}
inline void mul_limbs(Limb *out,const Limb *x,Size n,const Limb *y,Size m) {
    if(n<m) { std::swap(n,m); std::swap(x,y); }
    if(small(n)) { mpn_mul(out,x,n,y,m); return; }
    Z a,b;
    mpz_import(a.get_mpz_t(),n,-1,sizeof(Limb),0,0,x);
    mpz_import(b.get_mpz_t(),m,-1,sizeof(Limb),0,0,y);
    auto z=mul(a,b);
    std::fill_n(out,n+m,0);
    mpz_export(out,nullptr,-1,sizeof(Limb),0,0,z.get_mpz_t());
}
inline Z inv2(const Z &a,Size bits) {
    if(!bits) return 0;
    if(!mpz_odd_p(a.get_mpz_t())) throw std::domain_error("nonunit inverse");
    Z x=1;
    if(bits<=limit_bits && mpz_size(a.get_mpz_t())<=limit_bits/64) {
        Z m=Z(1)<<bits;
        if(!mpz_invert(x.get_mpz_t(),a.get_mpz_t(),m.get_mpz_t()))
            throw std::domain_error("nonunit inverse");
        return x;
    }
    for(Size j=1;j<bits;) {
        j+=std::min(j,bits-j);
        x=mod2(mul(x,2-mul(mod2(a,j),x)),j);
    }
    return x;
}
inline Z divexact(const Z &a,const Z &b) {
    if(!b) throw std::domain_error("zero divisor");
    if(!a) return 0;
    Size k=mpz_scan1(b.get_mpz_t(),0);
    if(!mpz_divisible_2exp_p(a.get_mpz_t(),k))
        throw std::domain_error("inexact quotient");
    Z x=abs(a)>>k,y=abs(b)>>k;
    Size bits=mpz_sizeinbase(x.get_mpz_t(),2);
    Z q=mod2(mul(x,inv2(y,bits)),bits);
    if(mul(q,y)!=x) throw std::domain_error("inexact quotient");
    if((a<0)!=(b<0)) q=-q;
    return q;
}
inline Z pow2mod(Z x,unsigned long exponent,Size bits) {
    Z a=mod2(1,bits);
    x=mod2(x,bits);
    while(exponent) {
        if(exponent&1) a=mod2(mul(a,x),bits);
        exponent>>=1;
        if(exponent) x=mod2(mul(x,x),bits);
    }
    return a;
}
}
}
