// Fixed-step log-coordinate propagation of the static radial modes.
#include <cmath>
#include <array>
#include <algorithm>
using namespace std;
using Y = array<double,4>;
template<typename F>
Y evolve(Y a, double l, double r, double rate, F f){
    int n = max(1,int(ceil((r-l)*rate)));
    double h = (r-l)/n;
    auto plus_h = [h](Y a, Y v, double k){
        for(int i=0;i<4;i++) a[i] += h*k*v[i];
        return a;
    };
    for(int j=0;j<n;j++){
        double t=l+j*h;
        Y u=f(t,a), v=f(t+.5*h,plus_h(a,u,.5));
        Y w=f(t+.5*h,plus_h(a,v,.5)), z=f(t+h,plus_h(a,w,1));
        for(int i=0;i<4;i++) a[i]+=h*(u[i]+2*v[i]+2*w[i]+z[i])/6;
    }
    return a;
}
extern "C" double density(int d, double u, double rate, double L, double *out){
    double e=1./d, lam=1-2*e,c=(1-e)/(2*lam),b=u*u;
    double m=1+b, t0=.5/m;
    auto w=[=](double x){return 1/(1+b*pow(x,-lam));};
    double start=-L-log(m);
    double a0=b*exp(2*e*start);
    double B0=2*c/(1+sqrt(1+4*c*a0/lam));
    // Propagate (F - P Z'/Z)/w to avoid cancellation at large d.
    auto flow=[=](double s,Y y){
        double x=exp(s),g=b/(b+exp(lam*s)),v=y[0];
        double h=e/(2*lam)+g/2-v;
        return Y{(x+b*exp(2*e*s))*h*h/(1-x)-lam*g*v,0,0,0};
    };
    double delta=evolve({c-B0,0,0,0},start,log1p(-t0),rate*(1+u),flow)[0];
    double B=e/(2*lam)+.5*b/(b+pow(1-t0,lam))-delta;
    double r=B*w(1-t0)*m*m;
    auto basis=[&](double t){
        auto modes=[&](double s,Y y){
            double h=copysign(exp(s),t),x=1+h,p=w(x);
            double j=1/(m*p*m*p), l=-h*(c-p)*lam*p*(1-p)*m*m/x;
            return Y{j*y[1],l*y[0],j*y[3],l*y[2]};
        };
        return evolve({1,0,-start,-1},start,log(abs(t)),rate*(1+(t>0?u:0)),modes);
    };
    Y f=basis(-t0);
    double tau=-(f[3]+r*f[2])/(f[1]+r*f[0]);
    double x=1+1/lam, p=w(x), j=x*lam/((1-e)*m*p*m*p);
    Y v=basis(x-1);
    double G=v[0]-j*v[1],H=v[2]-j*v[3],S=H+tau*G;
    double z=m*m*pow(p,4);
    out[0]=tau;out[1]=G;out[2]=H;
    out[3]=z*S*S;out[4]=z*M_PI*M_PI*G*G;
    return out[3]+out[4];
}
