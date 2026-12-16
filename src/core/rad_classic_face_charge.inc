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

struct LocalVertex { double x, y; };
const LocalVertex v[3] = {{xy0_x,xy0_y}, {xy1_x,xy1_y}, {xy2_x,xy2_y}};
const auto d = obs-v0;
const double local_x = d.x*AA.x+d.y*AA.y+d.z*AA.z;
const double local_y = d.x*BB.x+d.y*BB.y+d.z*BB.z;
const double z = d.x*basis_c.x+d.y*basis_c.y+d.z*basis_c.z;
const double z2 = z*z;
double x[3], y[3], r[3];
for(int j=0; j<3; ++j) {
    x[j] = local_x-v[j].x;
    y[j] = local_y-v[j].y;
    r[j] = std::sqrt(x[j]*x[j]+y[j]*y[j]+z2);
}

double h1 = 0., h2 = 0., longest_edge = 0.;
for(int j=0; j<3; ++j) {
    const int k = (j+1)%3;
    const double dx = v[k].x-v[j].x, dy = v[k].y-v[j].y;
    const double length = std::sqrt(dx*dx+dy*dy);
    if(length > longest_edge) longest_edge = length;
    const double edge_log = rad_classic_field::TriangleEdgeLog(
        x[j],y[j],x[k],y[k],z2,r[j],r[k],length,dx,dy);
    h1 -= (dy/length)*edge_log;
    h2 += (dx/length)*edge_log;
}
const double HH1 = sigma*h1, HH2 = sigma*h2;
const double HH3 = std::abs(z) > longest_edge*1.e-12
    ? sigma*rad_classic_field::TriangleNormalAngle(v,x,y,r,z,longest_edge)
    : 0.;

// Transform back to global coordinates
RAD_CLASSIC_VEC Hfield;
Hfield.x = HH1*AA.x + HH2*BB.x + HH3*basis_c.x;
Hfield.y = HH1*AA.y + HH2*BB.y + HH3*basis_c.y;
Hfield.z = HH1*AA.z + HH2*BB.z + HH3*basis_c.z;

return Hfield;
