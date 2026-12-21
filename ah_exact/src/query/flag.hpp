#pragma once
#include "ring.hpp"
namespace ah {
struct Mat {
    int m,n;
    vector<P> a;
    Mat(int rows,int cols):m(rows),n(cols),a(size_t(rows)*cols) {}
    Mat(int rows,int cols,int d,int e):m(rows),n(cols),a(size_t(rows)*cols,P(d,e)) {}
    P &operator()(int i,int j){return a[size_t(i)*n+j];}
    const P &operator()(int i,int j) const{return a[size_t(i)*n+j];}
    int e() const{return a.front().e;}
    int d() const{return a.front().n;}
    bool zero() const{return all_of(a.begin(),a.end(),[](auto &x){return x.zero();});}
    Mat block(int i,int j,int r,int c) const {
        Mat z(r,c);
        for(int k=0;k<r;k++) copy_n(&(*this)(i+k,j),c,&z(k,0));
        return z;
    }
    void write(int i,int j,const Mat &x){
        for(int k=0;k<x.m;k++) copy_n(&x(k,0),x.n,&(*this)(i+k,j));
    }
    Mat fit(int width) const {
        Mat z(m,n);
        for(size_t i=0;i<a.size();i++) z.a[i]=a[i].fit(width);
        return z;
    }
    Mat shift(int s,int e) const {
        Mat z(m,n);
        for(size_t i=0;i<a.size();i++) z.a[i]=a[i].shift(s,e);
        return z;
    }
    void accum(const Mat &b,int sign) {
        for(size_t i=0;i<a.size();i++) a[i].accum(b.a[i],sign);
    }
};
inline Mat operator+(Mat a,const Mat &b){a.accum(b,1);return a;}
inline Mat operator-(Mat a,const Mat &b){a.accum(b,-1);return a;}
inline Mat identity(const Ring &r,int n) {
    Mat z(n,n,r.d,r.e);
    for(int i=0;i<n;i++) z(i,i).a[0]=1;
    return z;
}
inline Mat mm(const Ring &r,const Mat &a,const Mat &b) {
    ++stats->matrix_calls;
    require(a.n==b.m && a.e()==r.e && b.e()==r.e,"matrix product shape");
    int size=max({a.m,a.n,b.n});
    if(size<=16) {
        Mat z(a.m,b.n,r.d,r.e);
        for(int i=0;i<a.m;i++) for(int j=0;j<b.n;j++) {
            P sum;
            for(int k=0;k<a.n;k++) {
                const auto &x=a(i,k), &y=b(k,j);
                if(x.zero() || y.zero()) continue;
                ++stats->products;
                if(!sum.n) sum=mul(x,y);
                else sum.accum(mul(x,y));
            }
            if(sum.n) z(i,j)=r.reduce(sum);
        }
        return z;
    }
    if(size!=a.m || size!=a.n || size!=b.n || size%2) {
        int s=size+(size&1);
        Mat x(s,s,r.d,r.e),y(s,s,r.d,r.e);
        x.write(0,0,a); y.write(0,0,b);
        return mm(r,x,y).block(0,0,a.m,b.n);
    }
    ++stats->strassen_nodes;
    int k=size/2;
    auto A=a.block(0,0,k,k),B=a.block(0,k,k,k),C=a.block(k,0,k,k),D=a.block(k,k,k,k);
    auto E=b.block(0,0,k,k),F=b.block(0,k,k,k),G=b.block(k,0,k,k),H=b.block(k,k,k,k);
    auto p=mm(r,A+D,E+H);
    auto q=mm(r,C+D,E);
    auto u=mm(r,A,F-H);
    auto v=mm(r,D,G-E);
    auto x=mm(r,A+B,H);
    auto y=mm(r,C-A,E+F);
    auto z=mm(r,B-D,G+H);
    Mat out(size,size);
    out.write(0,0,p+v-x+z); out.write(0,k,u+x);
    out.write(k,0,q+v); out.write(k,k,p-q+u+y);
    return out;
}
inline Mat triangular(const Ring &r,const Mat &a) {
    if(a.m==1) return a;
    int k=a.m/2,l=a.m-k;
    auto X=triangular(r,a.block(0,0,k,k));
    auto Y=triangular(r,a.block(k,k,l,l));
    auto Z=mm(r,Y,mm(r,a.block(k,0,l,k),X));
    Mat out(a.m,a.n,r.d,r.e);
    out.write(0,0,X);out.write(k,k,Y);out.write(k,0,Z);
    return out;
}
inline Mat zmap(const Ring &r,const Mat &y) {
    Mat z(y.m,y.n,r.d,r.e);
    for(int i=0;i<y.m;i++) for(int j=0;j<y.n;j++) {
        int s=y.n+i-j;
        if(s>=r.e || y(i,j).zero()) continue;
        z(i,j)=r.tau(y(i,j).fit(r.e)).shift(s,r.e);
    }
    return z;
}
// Solve H - V Z(H) X = b. V and X are held at the Newton-step precision.
inline Mat solve(Tower &t,const Mat &b,const Mat &V,const Mat &X) {
    int e=b.e();
    if(e==1 || b.zero()) return b;
    ++stats->contractions;
    int k=(e+1)/2;
    const auto &r=t.at(e);
    Mat lo=solve(t,b.fit(k),V,X);
    Mat T=mm(r,V.fit(e),mm(r,zmap(r,lo),X.fit(e)));
    Mat residual=(b-lo.fit(e)+T).shift(-k,e-k);
    Mat hi=solve(t,residual,V,X);
    return lo.fit(e)+hi.shift(k,e);
}

inline void flag(Tower &t,const Mat &B,int N,int base,vector<P> &leaves) {
    int e=B.e(), size=B.m;
    if(size==1) { leaves.push_back(B(0,0)); return; }
    int k=size/2,l=size-k;
    auto A=B.block(0,0,k,k), C=B.block(0,k,k,l);
    auto D=B.block(k,0,l,k), E=B.block(k,k,l,l);
    auto &binary=t.at(1);
    Mat X=triangular(binary,A.fit(1));
    Mat Y=mm(binary,D.fit(1),X);
    int a=1;
    while(a<e-1) {
        int width=min(2*a,e-1), g=width-a;
        const Ring &r=t.at(width), &low=t.at(g);
        Mat Z=zmap(r,Y);
        Mat U=A.fit(width)+mm(r,C.fit(width),Z);
        Mat F=D.fit(width)+mm(r,E.fit(width),Z)-mm(r,Y.fit(width),U);
        // X from the previous step is an inverse of U modulo 2^X.e().
        // Refresh at just the width of the correction.
        Mat U0=U.fit(g);
        X=X.fit(g);
        if(g>1) {
            Mat defect=identity(low,k)-mm(low,U0,X);
            X=X+mm(low,X,defect);
            if(audit) require((identity(low,k)-mm(low,U0,X)).zero(),"Newton inverse");
        }
        Mat V=E.fit(g)-mm(low,Y.fit(g),C.fit(g));
        Mat b=mm(low,F.shift(-a,g),X);
        Mat H=solve(t,b,V,X);
        Y=Y.fit(width)+H.shift(a,width);
        a=width;
    }
    auto &r=t.at(e);
    Mat Z=zmap(r,Y);
    Mat U=A+mm(r,C,Z);
    if(e>1) Y=Y.fit(e);
    if(audit) {
        require((D+mm(r,E,Z)-mm(r,Y,U)).fit(max(e-1,1)).zero(),"block equation");
        for(int i=0;i<l;i++) for(int j=0;j<k;j++)
            require(r.sigma(Z(i,j))==Y(i,j).shift(k+i-j,e),"twisted change of basis");
    }
    flag(t,U,N,base,leaves);
    // The common scalar 2^k contributes 2^(kN) to the trace.
    int low_e=e-k*N;
    if(low_e>0) {
        Mat V=E.fit(low_e)-mm(t.at(low_e),Y.fit(low_e),C.fit(low_e));
        flag(t,V,N,base+k,leaves);
    }
}
}
