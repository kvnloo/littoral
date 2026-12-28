#pragma once
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <limits>

namespace litd::linked::census {
using Real=long double;
// Remainder after (z-1/2) log z - z + 1/2 log(2 pi). For positive
// arguments the truncation error is bounded by the next Bernoulli term.
inline Real remainder(Real z) {
    const Real v=1/(z*z);
    return (1.L/12+v*(-1.L/360+v*(1.L/1260+v*(-1.L/1680+v*(1.L/1188+v*(-691.L/360360+v/156))))))/z;
}
// log Gamma(z + a) - log Gamma(z) without subtracting large numbers.
inline Real rising(Real z,Real a){
    constexpr auto eps=std::numeric_limits<Real>::epsilon();
    static const Real safe=std::pow((3617.L/122400)/eps,1.L/15);
    Real adjust=0;
    for(;z<safe;z+=1)adjust-=std::log1p(a/z);
    return adjust+a*std::log(z)+(z+a-.5L)*std::log1p(a/z)-a+remainder(z+a)-remainder(z);
}
// If P is beta-distributed, the number of occupied sites is beta-binomial.
// Sum the survival relative to its first term. For k >= j the ratio is
// (a+k)/(1+k) * (n-k)/(n-k-1+b). Each factor is monotonic; either endpoint
// supplies an upper bound. No cutoff based on dose or tail probability.
inline Real log_tail(uint64_t n,uint64_t d,Real a,Real b){
    if(!d || b==0)return 0; // degenerate all-success or empty threshold
    if(d>n || (a==0) || std::isinf(b))return -std::numeric_limits<Real>::infinity();
    const Real logfirst=rising(n-d+1,d)+rising(a,d)-std::lgamma(d+1.L)
                         +rising(b,a)-rising(n-d+b,a+d);
    Real sum=1,term=1,scale=0;
    const Real hi=(n-1+a)/n;constexpr Real epsilon=std::numeric_limits<Real>::epsilon();
    static const Real range=std::sqrt(std::numeric_limits<Real>::max());
    for(uint64_t j=d;j<n;++j){
        const Real r=(a+j)/(1.L+j),s=Real(n-j)/((n-j-1)+b);
        const Real bound=std::max(r,hi)*std::max(s,1/b);
        if(bound<1 && term*bound<=epsilon*(1-bound)*sum)break;
        term*=r*s;sum+=term;
        if(sum>range){scale+=std::log(sum);term/=sum;sum=1;}
    }
    return std::min(logfirst+scale+std::log(sum),0.L);
}
}
