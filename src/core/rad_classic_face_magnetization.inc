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
const RAD_CLASSIC_VEC& YY = basis.face_origin;

// Weight: sigma / (4*pi)
RAD_CLASSIC_REAL W = RAD_CLASSIC_INV_FOUR_PI * sigma;

// Transform observation point to local coordinates
RAD_CLASSIC_VEC DD = obsPoint - YY;
RAD_CLASSIC_REAL EE1 = DD.x*AA.x + DD.y*AA.y + DD.z*AA.z;
RAD_CLASSIC_REAL EE2 = DD.x*BB.x + DD.y*BB.y + DD.z*BB.z;
RAD_CLASSIC_REAL EE3 = DD.x*CC.x + DD.y*CC.y + DD.z*CC.z;

const RAD_CLASSIC_REAL z2 = EE3*EE3;
RAD_CLASSIC_REAL x[3], y[3], r[3];
for(int j=0; j<3; ++j) {
    x[j] = EE1-basis.local_v[j].x;
    y[j] = EE2-basis.local_v[j].y;
    r[j] = std::sqrt(x[j]*x[j]+y[j]*y[j]+z2);
}

RAD_CLASSIC_REAL h1 = RAD_CLASSIC_VALUE(0.), h2 = RAD_CLASSIC_VALUE(0.);
for(int j=0; j<3; ++j) {
    const int k = (j+1)%3;
    const RAD_CLASSIC_REAL edge_log = RAD_CLASSIC_NAMESPACE::TriangleEdgeLog(
        x[j],y[j],x[k],y[k],z2,r[j],r[k],basis.DS[j],
        basis.local_v[k].x-basis.local_v[j].x, basis.local_v[k].y-basis.local_v[j].y);
    h1 -= basis.YD[j]*edge_log;
    h2 -= basis.XD[j]*edge_log;
}
const RAD_CLASSIC_REAL HH1 = W*h1, HH2 = W*h2;
const RAD_CLASSIC_REAL HH3 = std::abs(EE3) > basis.EPSG
    ? W*RAD_CLASSIC_NAMESPACE::TriangleNormalAngle(basis.local_v,x,y,r,EE3,basis.EPSG*RAD_CLASSIC_VALUE(1.e12))
    : RAD_CLASSIC_VALUE(0.);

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
