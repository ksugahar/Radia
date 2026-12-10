#pragma once

#include "bem_p1_entries.cuh"

#if defined(__CUDACC__)
#define RADIA_FLAT_HD __host__ __device__
#else
#define RADIA_FLAT_HD
#endif

namespace radia_bem_device {

struct FlatTriangle {
    double origin[3], edge0[3], edge1[3], normal[3], jacobian;
};

RADIA_FLAT_HD inline FlatTriangle flat_triangle(const double* xyz) {
    FlatTriangle g{};
    for (int i=0;i<3;++i) {
        g.origin[i]=xyz[i];
        g.edge0[i]=xyz[3+i]-xyz[i];
        g.edge1[i]=xyz[6+i]-xyz[i];
    }
    double norm_squared=0.;
    for (int i=0;i<3;++i) {
        const int j=(i+1)%3,k=(i+2)%3;
        g.normal[i]=g.edge0[j]*g.edge1[k]-g.edge0[k]*g.edge1[j];
        norm_squared+=g.normal[i]*g.normal[i];
    }
    g.jacobian=sqrt(norm_squared);
    for (double& n:g.normal) n/=g.jacobian;
    return g;
}

#if defined(__CUDACC__)
static __global__ void prepare_flat_triangles(const double* nodes,int count,FlatTriangle* result) {
    const int face=blockIdx.x*blockDim.x+threadIdx.x;
    if (face<count) result[face]=flat_triangle(nodes+18*std::size_t(face));
}
#endif

template<bool DoubleLayer>
RADIA_FLAT_HD double affine_entry_term(const FlatTriangle& a,const FlatTriangle& b,
        double aa,double ab,double ba,double bb,double weight) {
    double r2=0.,normal_distance=0.;
    for (int k=0;k<3;++k) {
        const double dx=(a.origin[k]-b.origin[k])+aa*a.edge0[k]+ab*a.edge1[k]
                                                  -ba*b.edge0[k]-bb*b.edge1[k];
        r2+=dx*dx;
        if constexpr(DoubleLayer) normal_distance+=dx*b.normal[k];
    }
    r2=fmax(r2,1e-300);
    constexpr double inverse_four_pi=0.079577471545947667884441881686;
    const double sl=weight*a.jacobian*b.jacobian*inverse_four_pi/sqrt(r2);
    if constexpr(DoubleLayer) return sl*normal_distance/r2;
    return sl;
}

struct FlatEntries {
    P1Entries rules;
    const FlatTriangle* triangles;

    template<bool DoubleLayer,bool Constant=false>
    RADIA_FLAT_HD double pair(int a,int b,int i,int j) const {
        int a_shared[3],b_shared[3];
        const int shared=find_shared(rules.triangles+3*std::size_t(a),
            rules.triangles+3*std::size_t(b),a_shared,b_shared);
        if constexpr(DoubleLayer) if (shared==3) return 0.;
        const auto& ga=triangles[a];
        const auto& gb=triangles[b];
        double integral=0.;
        if (shared==0) {
            double distance_squared=0.;
            for (int k=0;k<3;++k) {
                const double d=rules.tri_centroid[3*std::size_t(a)+k]-rules.tri_centroid[3*std::size_t(b)+k];
                distance_squared+=d*d;
            }
            const double sum_diameter=rules.tri_diam[a]+rules.tri_diam[b];
            const auto& q=distance_squared>16.*sum_diameter*sum_diameter ? rules.far_rule :
                          distance_squared>4.*sum_diameter*sum_diameter ? rules.mid_rule : rules.near_rule;
            for (int p=0;p<q.count;++p) {
                const double wa[3]={1.-q.xi[p]-q.eta[p],q.xi[p],q.eta[p]};
                for (int s=0;s<q.count;++s) {
                    const double wb[3]={1.-q.xi[s]-q.eta[s],q.xi[s],q.eta[s]};
                    double weight=q.w[p]*q.w[s];
                    if constexpr(!Constant) weight*=wa[i]*wb[j];
                    integral+=affine_entry_term<DoubleLayer>(ga,gb,q.xi[p],q.eta[p],q.xi[s],q.eta[s],weight);
                }
            }
            return integral;
        }
        // Singular quadrature coordinates refer to the canonical common
        // vertex/edge. Map them back to the original face so the original
        // outward normal is used for the double layer.
        int pa[3],pb[3];
        const SSQuad* q;
        if (shared==1) {
            for (int k=0;k<3;++k) {
                pa[k]=(a_shared[0]+k)%3;
                pb[k]=(b_shared[0]+k)%3;
            }
            q=&rules.ss_cv;
        } else if (shared==2) {
            pa[0]=a_shared[0]; pa[1]=a_shared[1]; pa[2]=3-pa[0]-pa[1];
            pb[0]=b_shared[0]; pb[1]=b_shared[1]; pb[2]=3-pb[0]-pb[1];
            q=&rules.ss_ce;
        } else {
            for (int k=0;k<3;++k) {
                pa[k]=k;
                pb[a_shared[k]]=b_shared[k];
            }
            q=&rules.ss_id;
        }
        for (int k=0;k<q->n();++k) {
            double wa[3],wb[3];
            wa[pa[0]]=1.-q->xi_a[k]-q->eta_a[k];
            wa[pa[1]]=q->xi_a[k]; wa[pa[2]]=q->eta_a[k];
            wb[pb[0]]=1.-q->xi_b[k]-q->eta_b[k];
            wb[pb[1]]=q->xi_b[k]; wb[pb[2]]=q->eta_b[k];
            double weight=q->w[k];
            if constexpr(!Constant) weight*=wa[i]*wb[j];
            integral+=affine_entry_term<DoubleLayer>(ga,gb,wa[1],wa[2],wb[1],wb[2],weight);
        }
        return integral;
    }

    template<bool DoubleLayer>
    RADIA_FLAT_HD double entry(int i,int j) const {
        double value=0.;
        for (int p=rules.support_offsets[i];p<rules.support_offsets[i+1];++p) {
            const auto a=rules.supports[p];
            for (int q=rules.support_offsets[j];q<rules.support_offsets[j+1];++q) {
                const auto b=rules.supports[q];
                value+=pair<DoubleLayer>(a.triangle,b.triangle,a.local,b.local);
            }
        }
        return value;
    }
};

template<bool DoubleLayer>
struct AffineP1Entry {
    FlatEntries source;
    RADIA_FLAT_HD double operator()(int i,int j) const { return source.entry<DoubleLayer>(i,j); }
};

}  // namespace radia_bem_device

#undef RADIA_FLAT_HD
