// Analytic field from uniformly charged triangle
// Implements BOTH tangential (log terms) AND normal (atan terms) components
// Returns field WITHOUT 4pi divisor (4pi is applied in matrix assembly)


const double EPS = 1.0e-20;

// Build the local coordinate system
// basis_a = edge (v1-v0) normalized (local X)
// basis_c = face normal (local Z)
// basis_b = basis_c x basis_a (local Y)

RAD_CLASSIC_VEC e1, e2;
e1.x = v1.x - v0.x; e1.y = v1.y - v0.y; e1.z = v1.z - v0.z;
e2.x = v2.x - v0.x; e2.y = v2.y - v0.y; e2.z = v2.z - v0.z;

// Face normal = e1 x e2 (basis_c)
RAD_CLASSIC_VEC basis_c;
basis_c.x = e1.y * e2.z - e1.z * e2.y;
basis_c.y = e1.z * e2.x - e1.x * e2.z;
basis_c.z = e1.x * e2.y - e1.y * e2.x;

double cLen = sqrt(basis_c.x*basis_c.x + basis_c.y*basis_c.y + basis_c.z*basis_c.z);
if(cLen < EPS) return RAD_CLASSIC_VEC(0.0, 0.0, 0.0);
basis_c.x /= cLen; basis_c.y /= cLen; basis_c.z /= cLen;

// basis_a = e1 normalized (e1 = v1 - v0)
RAD_CLASSIC_VEC basis_a = e1;
double aLen = sqrt(basis_a.x*basis_a.x + basis_a.y*basis_a.y + basis_a.z*basis_a.z);
if(aLen < EPS) return RAD_CLASSIC_VEC(0.0, 0.0, 0.0);
basis_a.x /= aLen; basis_a.y /= aLen; basis_a.z /= aLen;

// basis_b = basis_c x basis_a
RAD_CLASSIC_VEC basis_b;
basis_b.x = basis_c.y * basis_a.z - basis_c.z * basis_a.y;
basis_b.y = basis_c.z * basis_a.x - basis_c.x * basis_a.z;
basis_b.z = basis_c.x * basis_a.y - basis_c.y * basis_a.x;
double bLen = sqrt(basis_b.x*basis_b.x + basis_b.y*basis_b.y + basis_b.z*basis_b.z);
if(bLen < EPS) return RAD_CLASSIC_VEC(0.0, 0.0, 0.0);
basis_b.x /= bLen; basis_b.y /= bLen; basis_b.z /= bLen;

RAD_CLASSIC_VEC AA = basis_a;  // Local X
RAD_CLASSIC_VEC BB = basis_b;  // Local Y

// Convert vertices to local 2D coordinates (v0 = origin)
double xy0_x = 0.0, xy0_y = 0.0;

double xy1_x = e1.x*AA.x + e1.y*AA.y + e1.z*AA.z;
double xy1_y = e1.x*BB.x + e1.y*BB.y + e1.z*BB.z;

double xy2_x = e2.x*AA.x + e2.y*AA.y + e2.z*AA.z;
double xy2_y = e2.x*BB.x + e2.y*BB.y + e2.z*BB.z;

// Edge parameters (3 edges for triangle)
double XY[3][2] = {{xy0_x, xy0_y}, {xy1_x, xy1_y}, {xy2_x, xy2_y}};
double DS[3], AM[3], SM[3], XD[3], YD[3];
double EPSG = 0.0;

for(int j = 0; j < 3; j++)
{
    int l = (j + 1) % 3;
    double dx = XY[l][0] - XY[j][0];
    double dy = XY[l][1] - XY[j][1];
    if(fabs(dx) < EPS) dx = (dx >= 0) ? EPS : -EPS;

    DS[j] = sqrt(dx*dx + dy*dy);
    AM[j] = dy / dx;
    SM[j] = sqrt(AM[j]*AM[j] + 1.0);
    XD[j] = -dx / DS[j];
    YD[j] =  dy / DS[j];

    if(DS[j] > EPSG) EPSG = DS[j];
}
EPSG *= 1.0e-12;

// Transform observation point to local coordinates
RAD_CLASSIC_VEC d;
d.x = obs.x - v0.x;
d.y = obs.y - v0.y;
d.z = obs.z - v0.z;

double EE1 = d.x*AA.x + d.y*AA.y + d.z*AA.z;  // local X
double EE2 = d.x*BB.x + d.y*BB.y + d.z*BB.z;  // local Y
double EE3 = d.x*basis_c.x + d.y*basis_c.y + d.z*basis_c.z;  // local Z (height)

// Distances from observation point to vertices
double X[3], Y[3], H[3], E[3], R[3];
for(int j = 0; j < 3; j++)
{
    X[j] = EE1 - XY[j][0];
    Y[j] = EE2 - XY[j][1];
    H[j] = Y[j] * X[j];
    E[j] = EE3*EE3 + X[j]*X[j];
    R[j] = sqrt(X[j]*X[j] + Y[j]*Y[j] + EE3*EE3);
}

double Z = EE3;

// Edge contributions
double RM[3], RP[3], RR[3], AL[3];
for(int j = 0; j < 3; j++)
{
    int jp1 = (j + 1) % 3;
    RM[j] = R[j] + R[jp1] - DS[j];
    RP[j] = R[j] + R[jp1] + DS[j];
    RR[j] = (RM[j] / RP[j] > EPS) ? (RM[j] / RP[j]) : EPS;
    AL[j] = log(RR[j]);
}

// Field components in local frame WITHOUT 4pi divisor
// (4pi is applied in matrix assembly)
// Tangential components (log terms): H_tan = sigma * sum of log terms
double HH1 = sigma * (-YD[0]*AL[0] - YD[1]*AL[1] - YD[2]*AL[2]);
double HH2 = sigma * (-XD[0]*AL[0] - XD[1]*AL[1] - XD[2]*AL[2]);
double HH3 = 0.0;

// Normal component (atan terms) - only if not on surface
if(fabs(Z) > EPSG)
{
    double ZR[3];
    for(int j = 0; j < 3; j++)
    {
        ZR[j] = Z * R[j];
    }

    double AT[3], BT[3];
    for(int j = 0; j < 3; j++)
    {
        int jp1 = (j + 1) % 3;
        AT[j] = (AM[j]*E[j] - H[j]) / ZR[j];
        BT[j] = (AM[j]*E[jp1] - H[jp1]) / ZR[jp1];
    }

    HH3 = sigma * (-atan(AT[0]) - atan(AT[1]) - atan(AT[2])
                   +atan(BT[0]) + atan(BT[1]) + atan(BT[2]));
}

// Transform back to global coordinates
RAD_CLASSIC_VEC Hfield;
Hfield.x = HH1*AA.x + HH2*BB.x + HH3*basis_c.x;
Hfield.y = HH1*AA.y + HH2*BB.y + HH3*basis_c.y;
Hfield.z = HH1*AA.z + HH2*BB.z + HH3*basis_c.z;

return Hfield;
