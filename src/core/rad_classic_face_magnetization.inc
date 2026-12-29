#ifndef RAD_CLASSIC_REAL
#define RAD_CLASSIC_REAL double
#define RAD_CLASSIC_VALUE(value) (value)
#define RAD_CLASSIC_NAMESPACE rad_classic_field
#define RAD_CLASSIC_LOCAL_SCALAR
#endif

if(!basis.valid || std::abs(sigma) < RAD_CLASSIC_VALUE(1.0e-15)) {
    return RAD_CLASSIC_VEC{RAD_CLASSIC_VALUE(0.), RAD_CLASSIC_VALUE(0.), RAD_CLASSIC_VALUE(0.)};
}

// Optimized field computation using pre-computed edge parameters

const RAD_CLASSIC_VEC& AA = basis.basis_a;
const RAD_CLASSIC_VEC& BB = basis.basis_b;
const RAD_CLASSIC_VEC& CC = basis.basis_c;

// Weight: sigma / (4*pi)
RAD_CLASSIC_REAL W = RAD_CLASSIC_INV_FOUR_PI * sigma;

// Form vertex rays before projection so distances close to a corner
// survive rotations of the face basis.
const auto dot = [](const RAD_CLASSIC_VEC& a, const RAD_CLASSIC_VEC& b) {
    return a.x*b.x+a.y*b.y+a.z*b.z;
};
RAD_CLASSIC_VEC rays[3];
RAD_CLASSIC_REAL r[3];
for(int j=0; j<3; ++j) {
    rays[j] = obsPoint-basis.vertices[j];
    r[j] = std::sqrt(dot(rays[j],rays[j]));
}

RAD_CLASSIC_REAL h1 = RAD_CLASSIC_VALUE(0.), h2 = RAD_CLASSIC_VALUE(0.);
for(int j=0; j<3; ++j) {
    const int k = (j+1)%3;
    const auto length = basis.DS[j];
    const auto sum = r[j]+r[k]+length;
    const auto u = -RAD_CLASSIC_VALUE(2.)*length/sum;
    auto edge_log = RAD_CLASSIC_VALUE(0.);
    if(u > -RAD_CLASSIC_VALUE(.5)) {
        edge_log = std::log1p(u);
    } else {
        const auto product = r[j]*r[k];
        const auto projection = dot(rays[j],rays[k]);
        auto numerator = product+projection;
        if(projection < RAD_CLASSIC_VALUE(0.)) {
            const auto edge = basis.vertices[k]-basis.vertices[j];
            const auto& ray = r[j] < r[k] ? rays[j] : rays[k];
            const auto difference = [](RAD_CLASSIC_REAL a, RAD_CLASSIC_REAL b,
                                       RAD_CLASSIC_REAL c, RAD_CLASSIC_REAL d) {
                const auto cd = c*d;
                return std::fma(a,b,-cd)+std::fma(-c,d,cd);
            };
            const RAD_CLASSIC_VEC wedge{difference(ray.y,edge.z,ray.z,edge.y),
                                        difference(ray.z,edge.x,ray.x,edge.z),
                                        difference(ray.x,edge.y,ray.y,edge.x)};
            numerator = dot(wedge,wedge)/(product-projection);
        }
        const auto ratio = RAD_CLASSIC_VALUE(2.)*numerator/(sum*sum);
        edge_log = std::log(ratio > RAD_CLASSIC_VALUE(0.) ? ratio : RAD_CLASSIC_VALUE(1.e-20));
    }
    h1 -= basis.YD[j]*edge_log;
    h2 -= basis.XD[j]*edge_log;
}
const RAD_CLASSIC_REAL HH1 = W*h1, HH2 = W*h2;
const RAD_CLASSIC_REAL HH3 = -W*RAD_CLASSIC_NAMESPACE::TraceSolidAngle(
    obsPoint,basis.vertices[0],basis.vertices[1],basis.vertices[2]);

// Transform field back to global coordinates
RAD_CLASSIC_VEC result;
result.x = HH1*AA.x + HH2*BB.x + HH3*CC.x;
result.y = HH1*AA.y + HH2*BB.y + HH3*CC.y;
result.z = HH1*AA.z + HH2*BB.z + HH3*CC.z;

return result;

#ifdef RAD_CLASSIC_LOCAL_SCALAR
#undef RAD_CLASSIC_LOCAL_SCALAR
#undef RAD_CLASSIC_NAMESPACE
#undef RAD_CLASSIC_VALUE
#undef RAD_CLASSIC_REAL
#endif
