#pragma once
#include "poly.hpp"
namespace ah {
inline P signed_flip(P x) {
    for(int i=(x.n&1);i<x.n;i+=2) mpn_neg(x[i],x[i],x.w);
    x.trim();
    return x;
}
inline P graeffe(const P &h) {
    return mul(h,signed_flip(h)).slice(0,h.n,h.e,2);
}
inline P correction(const P &b,const P &a) {
    if(b.e==1 || b.zero()) return b;
    int m=(b.e+1)/2, d=b.e-m;
    P lo=correction(b.fit(m),a);
    P T=mul(lo.fit(b.e),a.fit(b.e)).slice(0,b.n,b.e,2).shift(1,b.e);
    P hi=correction((b-lo.fit(b.e)+T).shift(-m,d),a);
    return lo.fit(b.e)+hi.shift(m,b.e);
}
inline P lift(P h,int target) {
    while(h.e<target) {
        int k=h.e,e=min(2*k,target);
        auto g=h.fit(e);
        P b=(graeffe(g)-g).slice(0,h.n-1).shift(-k,e-k);
        P v=correction(b,signed_flip(h));
        h=g+v.slice(0,h.n).shift(k,e);
        if(audit) require(graeffe(h)==h,"lift residual");
    }
    return h;
}
struct Ring {
    int d,e;
    P h,recip,xi;
    Ring(const P &H,int width):d(H.n-1),e(width),h(H.fit(width)),recip(inv_series(h.rev(),d)) {}
    P reduce(const P &a) const {
        require(a.e==e,"modular reduction precision");
        if(a.n<=d) return a.slice(0,d);
        if(a.n>2*d) {
            int start=(a.n-1)/d*d;
            P rem=a.slice(start,d);
            for(int j=start-d;j>=0;j-=d) {
                P part=a.slice(j,2*d);
                copy(rem.a.begin(),rem.a.end(),part[d]);
                rem=reduce(part);
            }
            return rem;
        }
        int l=a.n-d;
        P q=mul(a.slice(d,l).rev(),recip.slice(0,l)).slice(0,l).rev();
        return a.slice(0,d)-mul(h.slice(0,d),q).slice(0,d);
    }
    P times(const P &a,const P &b) const {
        ++stats->products;
        return reduce(mul(a,b));
    }
    P tau(const P &a) const {
        ++stats->tau;
        if(d==1) return a;
        return a.slice(0,d,e,2)+times(xi,a.slice(1,d/2,e,2));
    }
    P sigma(const P &a) const {
        P t(2*d-1,e);
        for(int j=0;j<d;j++) copy_n(a[j],a.w,t[2*j]);
        return reduce(t);
    }
    P one() const { return constant(d,e); }
};

struct Tower {
    int d;
    P h,xi;
    map<int,Ring> cache;
    const Ring &at(int e) {
        auto [it,inserted]=cache.try_emplace(e,h,e);
        if(inserted && xi.n) it->second.xi=xi.fit(e);
        return it->second;
    }
    Tower(P f,int M,P residue_inverse):d(f.n-1),h(lift(f,M)) {
        P y=residue_inverse;
        P h1=h.slice(1,(d+1)/2,M,2);
        const auto &high=at(M);
        while(y.e<M) {
            int e=min(M,2*y.e);
            const Ring &r=at(e);
            P yy=y.fit(e);
            y=r.times(yy,constant(d,e,2)-r.times(yy,h1.fit(e)));
        }
        xi=-high.times(h.slice(0,d/2+1,M,2),y);
        for(auto &[w,r]:cache) r.xi=xi.fit(w);
        if(audit) {
            require(high.times(h1,y)==high.one(),"h1 inverse");
            P t(2,M);
            t.set(1,1);
            require(high.sigma(xi)==high.reduce(t),"inverse Frobenius");
        }
    }
};
}
