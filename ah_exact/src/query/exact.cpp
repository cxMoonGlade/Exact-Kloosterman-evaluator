#include "flag.hpp"
#include "norm.hpp"
#include <cstdio>

namespace ah {
inline P binary(const unsigned char *input,int length) {
    P a(length,1);
    for(int j=0;j<length;j++) a.a[j]=input[j];
    return a;
}

inline Mat specialize(Tower &t,int rank,int Pbits,const U *A) {
    int M=t.h.e;
    auto &ring=t.at(M);
    Mat B(rank,rank);
    for(int i=0;i<rank;i++) for(int j=0;j<rank;j++) {
        int len=(M-i+rank-1)/rank;
        P x(len,M);
        copy_n(A,x.a.size(),x.a.data());
        A+=x.a.size();
        if(audit) for(int l=0;l<len;l++)
            require(mpz_divisible_2exp_p(x.get(l).get_mpz_t(),l*rank+i),"coefficient divisibility");
        B(i,j)=ring.reduce(x).shift(-i,Pbits);
        auto residue=B(i,j).fit(1);
        require(residue==constant(t.d,1,residue.a[0]) &&
                (i>j || residue.a[0]==U(i==j)),"binary lower triangular flag");
    }
    return B;
}

inline mpz_class signed_trace(int N,int rank,int Pbits,Tower &t,const P &seed,const vector<P> &leaves) {
    auto &r=t.at(Pbits);
    auto den=unit_inverse(resultant(r.h,seed.fit(Pbits)),Pbits);
    mpz_class total=0;
    require(int(leaves.size())==1+(Pbits-1)/N,"wrong leaf count");
    for(int j=0;j<int(leaves.size());j++) {
        int e=Pbits-j*N;
        require(e==leaves[j].e,"diagonal precision");
        mpz_class z=norm(t.at(e),leaves[j],seed,den);
        z=fastint::pow2mod(z,N/t.d,e);
        total+=z<<(j*N);
    }
    return mod(rank%2?total:-total,Pbits);
}
inline void check_trace(int N,Tower &t,const Mat &B,const mpz_class &answer) {
    auto &r=t.at(B.e());
    Mat A=B;
    for(int i=1;i<B.m;i++) for(int j=0;j<B.m;j++) A(i,j)=B(i,j).shift(i,r.e);
    Mat out=A;
    for(int j=1;j<N;j++) {
        for(auto &x:A.a) x=r.sigma(x);
        out=mm(r,A,out);
    }
    P trace(t.d,r.e);
    for(int i=0;i<B.m;i++) trace.accum(out(i,i));
    P ref(t.d,r.e);
    ref.set(0,B.m%2?answer:-answer);
    require(trace==ref,"signed trace versus ordered product");
}

extern "C" int ah_query(int N,int rank,int d,int Pbits,
                         const unsigned char *f,const unsigned char *inverse,
                         const unsigned char *beta,const U *A,U *value,
                         Stats *measure,int check,char *error,size_t error_len) {
    fastint::reset();
    stats=measure;
    audit=check;
    try {
        auto start=now();
        Tower t(binary(f,d+1),Pbits+rank-1,binary(inverse,d));
        stats->lift_ns=elapsed(start);
        start=now();
        Mat B=specialize(t,rank,Pbits,A);
        stats->specialization_ns=elapsed(start);
        start=now();
        vector<P> leaves;
        flag(t,B,N,0,leaves);
        stats->flag_ns=elapsed(start);
        start=now();
        auto z=signed_trace(N,rank,Pbits,t,binary(beta,d),leaves);
        mpz_export(value,nullptr,-1,sizeof(U),0,0,z.get_mpz_t());
        stats->norms_ns=elapsed(start);
        if(audit) {
            start=now();
            check_trace(N,t,B,z);
            stats->verify_ns=elapsed(start);
        }
        stats->fft_calls=fastint::counts.fft_calls;
        stats->largest_limbs=fastint::counts.largest_limbs;
        return 0;
    } catch(const exception &ex) {
        snprintf(error,error_len,"%s",ex.what());
        return 1;
    }
}
}

#if defined(__PCLMUL__) && defined(__x86_64__)
#include <immintrin.h>
inline __uint128_t carryless(uint64_t a,uint64_t b) {
    __m128i x=_mm_cvtsi64_si128(a),y=_mm_cvtsi64_si128(b);
    __m128i z=_mm_clmulepi64_si128(x,y,0);
    __uint128_t out;
    std::memcpy(&out,&z,sizeof(z));
    return out;
}
extern "C" uint64_t ah_clmul(uint64_t a,uint64_t b,int n,uint64_t f,uint64_t inv) {
    auto product=carryless(a,b);
    uint64_t q=carryless(product>>n,inv)>>(n-1);
    return uint64_t(product^carryless(q,f))&ah::mask(n);
}
#endif

extern "C" size_t ah_leaf_bits() { return fastint::limit_bits; }
extern "C" int64_t ah_large_product(const char *x,const char *y,size_t len,char *out) {
    fastint::reset();
    try {
        mpz_class a,b;
        mpz_import(a.get_mpz_t(),len,-1,1,0,0,x);
        mpz_import(b.get_mpz_t(),len,-1,1,0,0,y);
        auto z=fastint::mul(a,b);
        mpz_export(out,nullptr,-1,1,0,0,z.get_mpz_t());
        return fastint::counts.fft_calls;
    } catch(const std::exception &) { return -1; }
}
