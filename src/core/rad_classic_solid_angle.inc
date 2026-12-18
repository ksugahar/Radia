#ifndef RAD_CLASSIC_REAL
#define RAD_CLASSIC_REAL double
#define RAD_CLASSIC_VALUE(value) (value)
#define RAD_CLASSIC_LOCAL_SCALAR
#endif

RAD_CLASSIC_VEC r0, r1, r2;
r0.x = v0.x - obs.x; r0.y = v0.y - obs.y; r0.z = v0.z - obs.z;
r1.x = v1.x - obs.x; r1.y = v1.y - obs.y; r1.z = v1.z - obs.z;
r2.x = v2.x - obs.x; r2.y = v2.y - obs.y; r2.z = v2.z - obs.z;

RAD_CLASSIC_REAL R0 = std::sqrt(r0.x*r0.x + r0.y*r0.y + r0.z*r0.z);
RAD_CLASSIC_REAL R1 = std::sqrt(r1.x*r1.x + r1.y*r1.y + r1.z*r1.z);
RAD_CLASSIC_REAL R2 = std::sqrt(r2.x*r2.x + r2.y*r2.y + r2.z*r2.z);

const RAD_CLASSIC_REAL eps = 1e-15;
if (R0 < eps || R1 < eps || R2 < eps) {
    return RAD_CLASSIC_VALUE(0.0);
}

RAD_CLASSIC_VEC r1_cross_r2;
r1_cross_r2.x = r1.y * r2.z - r1.z * r2.y;
r1_cross_r2.y = r1.z * r2.x - r1.x * r2.z;
r1_cross_r2.z = r1.x * r2.y - r1.y * r2.x;

RAD_CLASSIC_REAL numerator = r0.x * r1_cross_r2.x + r0.y * r1_cross_r2.y + r0.z * r1_cross_r2.z;
RAD_CLASSIC_REAL r0_dot_r1 = r0.x*r1.x + r0.y*r1.y + r0.z*r1.z;
RAD_CLASSIC_REAL r0_dot_r2 = r0.x*r2.x + r0.y*r2.y + r0.z*r2.z;
RAD_CLASSIC_REAL r1_dot_r2 = r1.x*r2.x + r1.y*r2.y + r1.z*r2.z;
RAD_CLASSIC_REAL denominator = R0*R1*R2 + R2*r0_dot_r1 + R1*r0_dot_r2 + R0*r1_dot_r2;

return RAD_CLASSIC_VALUE(2.0) * std::atan2(numerator, denominator);

#ifdef RAD_CLASSIC_LOCAL_SCALAR
#undef RAD_CLASSIC_LOCAL_SCALAR
#undef RAD_CLASSIC_VALUE
#undef RAD_CLASSIC_REAL
#endif
