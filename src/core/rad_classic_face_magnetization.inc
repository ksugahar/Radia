if(!basis.valid || std::abs(sigma) < 1.0e-15) {
    return RAD_CLASSIC_VEC(0., 0., 0.);
}

// Optimized field computation using pre-computed edge parameters
// No edge parameter recomputation - uses basis.DS, basis.AM, basis.XD, basis.YD
const double EPS = 1.0e-20;

const RAD_CLASSIC_VEC& AA = basis.basis_a;
const RAD_CLASSIC_VEC& BB = basis.basis_b;
const RAD_CLASSIC_VEC& CC = basis.basis_c;
const RAD_CLASSIC_VEC& YY = basis.face_origin;

// Weight: sigma / (4*pi)
double W = RAD_CLASSIC_INV_FOUR_PI * sigma;

// Transform observation point to local coordinates
RAD_CLASSIC_VEC DD = obsPoint - YY;
double EE1 = DD.x*AA.x + DD.y*AA.y + DD.z*AA.z;
double EE2 = DD.x*BB.x + DD.y*BB.y + DD.z*BB.z;
double EE3 = DD.x*CC.x + DD.y*CC.y + DD.z*CC.z;

// Distances from observation point to vertices
double X[4], Y[4], H[4], E[4], R[4];

for(int J = 0; J < 3; J++) {
    X[J] = EE1 - basis.local_v[J].x;
    Y[J] = EE2 - basis.local_v[J].y;
    H[J] = Y[J] * X[J];
}
X[3] = X[0]; Y[3] = Y[0]; H[3] = H[0];

double Z = EE3;
double Z2 = Z * Z;

for(int J = 0; J < 4; J++) {
    E[J] = Z2 + X[J]*X[J];
    R[J] = std::sqrt(X[J]*X[J] + Y[J]*Y[J] + Z*Z);
}

// Edge contributions (use pre-computed DS from basis)
double RM[4], RP[4], RR[4], AL[4];

for(int J = 0; J < 4; J++) {
    int JP1 = (J + 1) % 4;
    RM[J] = R[J] + R[JP1] - basis.DS[J];
    RP[J] = R[J] + R[JP1] + basis.DS[J];
    RR[J] = RAD_CLASSIC_MAX(RM[J] / RP[J], EPS);
    AL[J] = std::log(RR[J]);
}

// Field components in local frame (use pre-computed XD, YD from basis)
double HH1 = W * (-basis.YD[0]*AL[0] - basis.YD[1]*AL[1] - basis.YD[2]*AL[2] - basis.YD[3]*AL[3]);
double HH2 = W * (-basis.XD[0]*AL[0] - basis.XD[1]*AL[1] - basis.XD[2]*AL[2] - basis.XD[3]*AL[3]);
double HH3 = 0.0;

// Z-component (solid angle) - use pre-computed EPSG and AM from basis
if(std::abs(Z) > basis.EPSG) {
    double ZR[4], AT[4], BT[4];

    for(int J = 0; J < 4; J++) {
        ZR[J] = Z * R[J];
    }

    for(int J = 0; J < 4; J++) {
        int JP1 = (J + 1) % 4;
        AT[J] = (basis.AM[J]*E[J] - H[J]) / ZR[J];
        BT[J] = (basis.AM[J]*E[JP1] - H[JP1]) / ZR[JP1];
    }

    // Triangle: 4th term = 0
    AT[3] = 0.0;
    BT[3] = 0.0;

    HH3 = W * (-std::atan(AT[0]) - std::atan(AT[1]) - std::atan(AT[2]) - std::atan(AT[3])
              + std::atan(BT[0]) + std::atan(BT[1]) + std::atan(BT[2]) + std::atan(BT[3]));
}

// Transform field back to global coordinates
RAD_CLASSIC_VEC result;
result.x = HH1*AA.x + HH2*BB.x + HH3*CC.x;
result.y = HH1*AA.y + HH2*BB.y + HH3*CC.y;
result.z = HH1*AA.z + HH2*BB.z + HH3*CC.z;

return result;
