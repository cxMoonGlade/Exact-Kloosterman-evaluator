#pragma once
#include "ring.hpp"
namespace ah {
// All Euclidean degree drops here equal one. A prefix of s steps depends
// only on the leading 2s+1 slots of A and 2s slots of B.
struct Prefix {
    P a,b,c,d;
    mpz_class factor;
    pair<P,P> apply(const P &A,const P &B,int m) const {
        P x=mul(a,A), y=mul(c,A);
        P u=mul(b,B), v=mul(d,B);
        if(audit) {
            require((x+u.slice(0,x.n)).slice(m+1,x.n-m-1).zero(),"degree A");
            require((y+v.slice(0,y.n)).slice(m,y.n-m).zero(),"degree B");
        }
        return {x.slice(0,m+1)+u.slice(0,m+1),y.slice(0,m)+v.slice(0,m)};
    }
};
inline Prefix join(const Prefix &u,const Prefix &v) {
    return {mul(u.a,v.a)+mul(u.b,v.c),mul(u.a,v.b)+mul(u.b,v.d),
            mul(u.c,v.a)+mul(u.d,v.c),mul(u.c,v.b)+mul(u.d,v.d),
            mod(fastint::mul(u.factor,v.factor),u.a.e)};
}

using Vec=vector<mpz_class>;
inline Vec as_vec(const P &p) {
    Vec z(p.n);
    for(int i=0;i<p.n;i++) z[i]=p.get(i);
    return z;
}
inline P as_poly(const Vec &v,int e,int n) {
    P z(n,e);
    for(int i=0;i<int(v.size());i++) z.set(i,v[i]);
    return z;
}
inline mpz_class unit_inverse(const mpz_class &x,int e) {
    return fastint::inv2(x,e);
}

inline void update(Vec &a,Vec &b,const mpz_class &u,const mpz_class &v,int e,int len) {
    a.resize(len);
    for(int i=0;i<len;i++) {
        if(i<int(b.size())) a[i]-=fastint::mul(v,b[i]);
        if(i && i-1<int(b.size())) a[i]-=fastint::mul(u,b[i-1]);
        mpz_fdiv_r_2exp(a[i].get_mpz_t(),a[i].get_mpz_t(),e);
    }
    a.swap(b);
}
inline mpz_class euclid_small(const P &A,const P &B,int count,Prefix *T) {
    int e=A.e;
    Vec a=as_vec(A),b=as_vec(B),p={1},q={0},r={0},s={1};
    mpz_class factor=1;
    for(int j=0;j<count;j++) {
        ++stats->resultant_steps;
        int m=b.size();
        const auto &lc=b[m-1];
        auto inv=unit_inverse(lc,e);
        mpz_class u=mod(fastint::mul(a[m],inv),e), v=mod(fastint::mul(a[m-1]-fastint::mul(u,b[m-2]),inv),e);
        factor=mod(fastint::mul(fastint::mul(factor,lc),lc),e);
        update(a,b,u,v,e,m-1);
        if(T) {
            update(p,r,u,v,e,j+2);
            update(q,s,u,v,e,j+2);
            p.resize(j+2); q.resize(j+2);
        }
    }
    if(T) *T=Prefix{as_poly(p,e,count+1),as_poly(q,e,count+1),
                   as_poly(r,e,count+1),as_poly(s,e,count+1),factor};
    else {
        require(b.size()==1 && mpz_odd_p(b[0].get_mpz_t()),"terminal norm pivot");
        factor=mod(fastint::mul(factor,b[0]),e);
    }
    return factor;
}

inline Prefix prefix(const P &A,const P &B,int count) {
    if(count<=12) {
        Prefix result;
        euclid_small(A,B,count,&result);
        return result;
    }
    int s=count/2,t=count-s,m=B.n;
    Prefix u=prefix(A.slice(m-2*s,2*s+1),B.slice(m-2*s,2*s),s);
    auto [C,D]=u.apply(A,B,m-s);
    Prefix v=prefix(C.slice(m-s-2*t,2*t+1),D.slice(m-s-2*t,2*t),t);
    return join(v,u);
}
inline mpz_class resultant(const P &A,const P &B) {
    int m=B.n;
    if(m<=96) return euclid_small(A,B,m-1,nullptr);
    int s=m/2;
    Prefix T=prefix(A.slice(m-2*s,2*s+1),B.slice(m-2*s,2*s),s);
    auto [C,D]=T.apply(A,B,m-s);
    return mod(fastint::mul(T.factor,resultant(C,D)),A.e);
}
inline mpz_class norm(const Ring &r,const P &alpha,const P &beta,const mpz_class &denom_inv) {
    require(alpha.fit(1)==constant(r.d,1),"nonunit diagonal");
    mpz_class z=mod(fastint::mul(resultant(r.h,r.times(alpha,beta.fit(r.e))),mod(denom_inv,r.e)),r.e);
    if(audit) {
        P y=alpha, prod=alpha;
        for(int j=1;j<r.d;j++) {
            y=r.sigma(y);
            prod=r.times(prod,y);
        }
        P wanted(r.d,r.e);
        wanted.set(0,z);
        require(prod==wanted,"norm versus all Frobenius conjugates");
    }
    return z;
}
}
