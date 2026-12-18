// Integrate the compact radial weights in Lagrangian coordinates.
// Samples form a regular displaced lattice, spaced one grid cell apart.
#include <cmath>
#include <algorithm>
#include <cstddef>

extern "C" void integrate_cells(int n, const double *xyz, int order,
                                const double *nodes, const double *weights, double *out) {
    const size_t stride[3]={size_t(n)*n*3,size_t(n)*3,3};
    for(int i=0;i<n-1;++i) for(int j=0;j<n-1;++j) for(int k=0;k<n-1;++k) {
        const double *base=xyz+i*stride[0]+j*stride[1]+k*stride[2];
        for(int p=0;p<order;++p) for(int q=0;q<order;++q) {
            double v[2][3]={};
            for(int a=0;a<2;++a) for(int b=0;b<2;++b) {
                const double w=(a?nodes[p]:1-nodes[p])*(b?nodes[q]:1-nodes[q]);
                const double *face=base+a*stride[0]+b*stride[1];
                for(int d=0;d<3;++d) {
                    v[0][d]+=w*face[d];
                    v[1][d]+=w*face[d+3];
                }
            }
            for(int t=0;t<order;++t) {
                const double w=weights[p]*weights[q]*weights[t];
                double x[3];
                int first[3];
                for(int d=0;d<3;++d) {
                    x[d]=(1-nodes[t])*v[0][d]+nodes[t]*v[1][d];
                    first[d]=int(std::floor(x[d]/16.))+3;
                }
                for(int a=std::max(0,first[0]);a<=std::min(6,first[0]+1);++a)
                for(int b=std::max(0,first[1]);b<=std::min(6,first[1]+1);++b)
                for(int c=std::max(0,first[2]);c<=std::min(6,first[2]+1);++c) {
                    double dx=x[0]-16*(a-3),dy=x[1]-16*(b-3),dz=x[2]-16*(c-3);
                    double r2=dx*dx+dy*dy+dz*dz;
                    int idx=(a*7+b)*7+c;
                    for(int u=3;u>=0;--u) {
                        double f=1-r2/(4<<(2*u));
                        if(f<=0) break;
                        out[u*343+idx]+=w*f*f*f;
                    }
                }
            }
        }
    }
}
