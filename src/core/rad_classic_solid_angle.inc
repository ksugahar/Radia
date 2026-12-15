RAD_CLASSIC_VEC r0, r1, r2;
r0.x = v0.x - obs.x; r0.y = v0.y - obs.y; r0.z = v0.z - obs.z;
r1.x = v1.x - obs.x; r1.y = v1.y - obs.y; r1.z = v1.z - obs.z;
r2.x = v2.x - obs.x; r2.y = v2.y - obs.y; r2.z = v2.z - obs.z;

double R0 = std::sqrt(r0.x*r0.x + r0.y*r0.y + r0.z*r0.z);
double R1 = std::sqrt(r1.x*r1.x + r1.y*r1.y + r1.z*r1.z);
double R2 = std::sqrt(r2.x*r2.x + r2.y*r2.y + r2.z*r2.z);

const double eps = 1e-15;
if (R0 < eps || R1 < eps || R2 < eps) {
    return 0.0;
}

RAD_CLASSIC_VEC r1_cross_r2;
r1_cross_r2.x = r1.y * r2.z - r1.z * r2.y;
r1_cross_r2.y = r1.z * r2.x - r1.x * r2.z;
r1_cross_r2.z = r1.x * r2.y - r1.y * r2.x;

double numerator = r0.x * r1_cross_r2.x + r0.y * r1_cross_r2.y + r0.z * r1_cross_r2.z;
double r0_dot_r1 = r0.x*r1.x + r0.y*r1.y + r0.z*r1.z;
double r0_dot_r2 = r0.x*r2.x + r0.y*r2.y + r0.z*r2.z;
double r1_dot_r2 = r1.x*r2.x + r1.y*r2.y + r1.z*r2.z;
double denominator = R0*R1*R2 + R2*r0_dot_r1 + R1*r0_dot_r2 + R0*r1_dot_r2;

return 2.0 * std::atan2(numerator, denominator);
