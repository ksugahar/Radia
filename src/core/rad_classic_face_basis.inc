const double EPS = 1.0e-15;

basis.valid = false;
basis.charge_sign = 1.0;
basis.face_origin = V0;

// Compute face edges
RAD_CLASSIC_VEC e1 = V1 - V0;
RAD_CLASSIC_VEC e2 = V2 - V0;

// Compute face normal from cross product (V1-V0) x (V2-V0)
RAD_CLASSIC_VEC normal;
normal.x = e1.y * e2.z - e1.z * e2.y;
normal.y = e1.z * e2.x - e1.x * e2.z;
normal.z = e1.x * e2.y - e1.y * e2.x;

double normalLen = std::sqrt(normal.x*normal.x + normal.y*normal.y + normal.z*normal.z);
if(normalLen < EPS) {
    return;  // Degenerate triangle
}

// Normalize to get basis_c (local Z-axis = face normal)
basis.basis_c.x = normal.x / normalLen;
basis.basis_c.y = normal.y / normalLen;
basis.basis_c.z = normal.z / normalLen;

// Check if normal points outward from element centroid
RAD_CLASSIC_VEC faceCenter;
faceCenter.x = (V0.x + V1.x + V2.x) / 3.0;
faceCenter.y = (V0.y + V1.y + V2.y) / 3.0;
faceCenter.z = (V0.z + V1.z + V2.z) / 3.0;

RAD_CLASSIC_VEC outwardVec;
outwardVec.x = faceCenter.x - elemCentroid.x;
outwardVec.y = faceCenter.y - elemCentroid.y;
outwardVec.z = faceCenter.z - elemCentroid.z;

double dotProduct = basis.basis_c.x * outwardVec.x +
                    basis.basis_c.y * outwardVec.y +
                    basis.basis_c.z * outwardVec.z;

if(dotProduct < 0.0) {
    basis.charge_sign = -1.0;  // Normal points inward, negate charge
}

// Build local coordinate system using triple cross product method
// Same as RadFieldFromTriangleFaceGlobal for consistency
RAD_CLASSIC_VEC tmp_basis_a = e2;
RAD_CLASSIC_VEC tmp_basis_b;
tmp_basis_b.x = e2.x - e1.x * 0.5;
tmp_basis_b.y = e2.y - e1.y * 0.5;
tmp_basis_b.z = e2.z - e1.z * 0.5;

// Triple cross product #1: basis_c = basis_a x basis_b (normalized)
RAD_CLASSIC_VEC tmp_c;
tmp_c.x = tmp_basis_a.y * tmp_basis_b.z - tmp_basis_a.z * tmp_basis_b.y;
tmp_c.y = tmp_basis_a.z * tmp_basis_b.x - tmp_basis_a.x * tmp_basis_b.z;
tmp_c.z = tmp_basis_a.x * tmp_basis_b.y - tmp_basis_a.y * tmp_basis_b.x;
double cLen = std::sqrt(tmp_c.x*tmp_c.x + tmp_c.y*tmp_c.y + tmp_c.z*tmp_c.z);
if(cLen < EPS) return;
tmp_c.x /= cLen; tmp_c.y /= cLen; tmp_c.z /= cLen;

// Triple cross product #2: basis_a = basis_b x basis_c (normalized)
RAD_CLASSIC_VEC new_a;
new_a.x = tmp_basis_b.y * tmp_c.z - tmp_basis_b.z * tmp_c.y;
new_a.y = tmp_basis_b.z * tmp_c.x - tmp_basis_b.x * tmp_c.z;
new_a.z = tmp_basis_b.x * tmp_c.y - tmp_basis_b.y * tmp_c.x;
double aLen = std::sqrt(new_a.x*new_a.x + new_a.y*new_a.y + new_a.z*new_a.z);
if(aLen < EPS) return;
basis.basis_a.x = new_a.x / aLen;
basis.basis_a.y = new_a.y / aLen;
basis.basis_a.z = new_a.z / aLen;

// Triple cross product #3: basis_b = basis_c x basis_a (normalized)
RAD_CLASSIC_VEC new_b;
new_b.x = tmp_c.y * basis.basis_a.z - tmp_c.z * basis.basis_a.y;
new_b.y = tmp_c.z * basis.basis_a.x - tmp_c.x * basis.basis_a.z;
new_b.z = tmp_c.x * basis.basis_a.y - tmp_c.y * basis.basis_a.x;
double bLen = std::sqrt(new_b.x*new_b.x + new_b.y*new_b.y + new_b.z*new_b.z);
if(bLen < EPS) return;
basis.basis_b.x = new_b.x / bLen;
basis.basis_b.y = new_b.y / bLen;
basis.basis_b.z = new_b.z / bLen;

// Use tmp_c as the local Z-axis (may differ from basis.basis_c in sign)
basis.basis_c = tmp_c;

// Convert vertices to local 2D coordinates
basis.local_v[0] = RAD_CLASSIC_VEC2(0.0, 0.0);

RAD_CLASSIC_VEC d1 = V1 - V0;
basis.local_v[1].x = d1.x*basis.basis_a.x + d1.y*basis.basis_a.y + d1.z*basis.basis_a.z;
basis.local_v[1].y = d1.x*basis.basis_b.x + d1.y*basis.basis_b.y + d1.z*basis.basis_b.z;

RAD_CLASSIC_VEC d2 = V2 - V0;
basis.local_v[2].x = d2.x*basis.basis_a.x + d2.y*basis.basis_a.y + d2.z*basis.basis_a.z;
basis.local_v[2].y = d2.x*basis.basis_b.x + d2.y*basis.basis_b.y + d2.z*basis.basis_b.z;

// Precompute edge parameters (saves recomputation for each M direction)
const double ONE = 1.0;
const double ZER = 0.0;
const double EDGE_EPS = 1.0e-20;

basis.EPSG = 0.0;

for(int J = 0; J < 3; J++) {
    int L = (J + 1) % 3;
    double XS1 = basis.local_v[L].x - basis.local_v[J].x;
    double XS2 = basis.local_v[L].y - basis.local_v[J].y;

    if(std::abs(XS1) < EDGE_EPS) XS1 = EDGE_EPS;

    basis.DS[J] = std::sqrt(XS2*XS2 + XS1*XS1);
    basis.AM[J] = XS2 / XS1;
    basis.XD[J] = -XS1 / basis.DS[J];
    basis.YD[J] = XS2 / basis.DS[J];

    basis.EPSG = RAD_CLASSIC_MAX(basis.EPSG, basis.DS[J]);
}

basis.EPSG = basis.EPSG * 1.0e-12;

// Triangle: set 4th edge to dummy values
basis.DS[3] = ONE;
basis.AM[3] = ZER;
basis.XD[3] = ZER;
basis.YD[3] = ZER;

basis.valid = true;
