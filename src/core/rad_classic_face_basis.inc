#ifndef RAD_CLASSIC_REAL
#define RAD_CLASSIC_REAL double
#define RAD_CLASSIC_VALUE(value) (value)
#define RAD_CLASSIC_LOCAL_SCALAR
#endif

const RAD_CLASSIC_REAL EPS = RAD_CLASSIC_VALUE(1.0e-15);

basis.valid = false;
basis.charge_sign = RAD_CLASSIC_VALUE(1.0);
basis.face_origin = V0;
basis.vertices[0] = V0;
basis.vertices[1] = V1;
basis.vertices[2] = V2;

// Compute face edges
RAD_CLASSIC_VEC e1 = V1 - V0;
RAD_CLASSIC_VEC e2 = V2 - V0;

// Compute face normal from cross product (V1-V0) x (V2-V0)
RAD_CLASSIC_VEC normal;
normal.x = e1.y * e2.z - e1.z * e2.y;
normal.y = e1.z * e2.x - e1.x * e2.z;
normal.z = e1.x * e2.y - e1.y * e2.x;

RAD_CLASSIC_REAL normalLen = std::sqrt(normal.x*normal.x + normal.y*normal.y + normal.z*normal.z);
const auto scale2 = RAD_CLASSIC_MAX(e1.x*e1.x+e1.y*e1.y+e1.z*e1.z,
                                     e2.x*e2.x+e2.y*e2.y+e2.z*e2.z);
if(normalLen <= EPS*scale2) {
    return;  // Degenerate triangle
}

// Normalize to get basis_c (local Z-axis = face normal)
basis.basis_c.x = normal.x / normalLen;
basis.basis_c.y = normal.y / normalLen;
basis.basis_c.z = normal.z / normalLen;

// Check if normal points outward from element centroid
RAD_CLASSIC_VEC faceCenter;
faceCenter.x = (V0.x + V1.x + V2.x) / RAD_CLASSIC_VALUE(3.0);
faceCenter.y = (V0.y + V1.y + V2.y) / RAD_CLASSIC_VALUE(3.0);
faceCenter.z = (V0.z + V1.z + V2.z) / RAD_CLASSIC_VALUE(3.0);

RAD_CLASSIC_VEC outwardVec;
outwardVec.x = faceCenter.x - elemCentroid.x;
outwardVec.y = faceCenter.y - elemCentroid.y;
outwardVec.z = faceCenter.z - elemCentroid.z;

RAD_CLASSIC_REAL dotProduct = basis.basis_c.x * outwardVec.x +
                    basis.basis_c.y * outwardVec.y +
                    basis.basis_c.z * outwardVec.z;

if(dotProduct < RAD_CLASSIC_VALUE(0.0)) {
    basis.charge_sign = -RAD_CLASSIC_VALUE(1.0);  // Normal points inward, negate charge
}

// Build local coordinate system using triple cross product method
// Same as RadFieldFromTriangleFaceGlobal for consistency
RAD_CLASSIC_VEC tmp_basis_a = e2;
RAD_CLASSIC_VEC tmp_basis_b;
tmp_basis_b.x = e2.x - e1.x * RAD_CLASSIC_VALUE(0.5);
tmp_basis_b.y = e2.y - e1.y * RAD_CLASSIC_VALUE(0.5);
tmp_basis_b.z = e2.z - e1.z * RAD_CLASSIC_VALUE(0.5);

// Triple cross product #1: basis_c = basis_a x basis_b (normalized)
RAD_CLASSIC_VEC tmp_c;
tmp_c.x = tmp_basis_a.y * tmp_basis_b.z - tmp_basis_a.z * tmp_basis_b.y;
tmp_c.y = tmp_basis_a.z * tmp_basis_b.x - tmp_basis_a.x * tmp_basis_b.z;
tmp_c.z = tmp_basis_a.x * tmp_basis_b.y - tmp_basis_a.y * tmp_basis_b.x;
RAD_CLASSIC_REAL cLen = std::sqrt(tmp_c.x*tmp_c.x + tmp_c.y*tmp_c.y + tmp_c.z*tmp_c.z);
if(cLen <= EPS*scale2) return;
tmp_c.x /= cLen; tmp_c.y /= cLen; tmp_c.z /= cLen;

// Triple cross product #2: basis_a = basis_b x basis_c (normalized)
RAD_CLASSIC_VEC new_a;
new_a.x = tmp_basis_b.y * tmp_c.z - tmp_basis_b.z * tmp_c.y;
new_a.y = tmp_basis_b.z * tmp_c.x - tmp_basis_b.x * tmp_c.z;
new_a.z = tmp_basis_b.x * tmp_c.y - tmp_basis_b.y * tmp_c.x;
RAD_CLASSIC_REAL aLen = std::sqrt(new_a.x*new_a.x + new_a.y*new_a.y + new_a.z*new_a.z);
if(aLen <= EPS*std::sqrt(scale2)) return;
basis.basis_a.x = new_a.x / aLen;
basis.basis_a.y = new_a.y / aLen;
basis.basis_a.z = new_a.z / aLen;

// Triple cross product #3: basis_b = basis_c x basis_a (normalized)
RAD_CLASSIC_VEC new_b;
new_b.x = tmp_c.y * basis.basis_a.z - tmp_c.z * basis.basis_a.y;
new_b.y = tmp_c.z * basis.basis_a.x - tmp_c.x * basis.basis_a.z;
new_b.z = tmp_c.x * basis.basis_a.y - tmp_c.y * basis.basis_a.x;
RAD_CLASSIC_REAL bLen = std::sqrt(new_b.x*new_b.x + new_b.y*new_b.y + new_b.z*new_b.z);
if(bLen < EPS) return;
basis.basis_b.x = new_b.x / bLen;
basis.basis_b.y = new_b.y / bLen;
basis.basis_b.z = new_b.z / bLen;

// Use tmp_c as the local Z-axis (may differ from basis.basis_c in sign)
basis.basis_c = tmp_c;

// Convert vertices to local 2D coordinates
basis.local_v[0] = RAD_CLASSIC_VEC2{RAD_CLASSIC_VALUE(0.0), RAD_CLASSIC_VALUE(0.0)};

RAD_CLASSIC_VEC d1 = V1 - V0;
basis.local_v[1].x = d1.x*basis.basis_a.x + d1.y*basis.basis_a.y + d1.z*basis.basis_a.z;
basis.local_v[1].y = d1.x*basis.basis_b.x + d1.y*basis.basis_b.y + d1.z*basis.basis_b.z;

RAD_CLASSIC_VEC d2 = V2 - V0;
basis.local_v[2].x = d2.x*basis.basis_a.x + d2.y*basis.basis_a.y + d2.z*basis.basis_a.z;
basis.local_v[2].y = d2.x*basis.basis_b.x + d2.y*basis.basis_b.y + d2.z*basis.basis_b.z;

// Precompute edge parameters (saves recomputation for each M direction)
basis.EPSG = RAD_CLASSIC_VALUE(0.0);

for(int J = 0; J < 3; J++) {
    int L = (J + 1) % 3;
    RAD_CLASSIC_REAL XS1 = basis.local_v[L].x - basis.local_v[J].x;
    RAD_CLASSIC_REAL XS2 = basis.local_v[L].y - basis.local_v[J].y;

    basis.DS[J] = std::sqrt(XS2*XS2 + XS1*XS1);
    basis.XD[J] = -XS1 / basis.DS[J];
    basis.YD[J] = XS2 / basis.DS[J];

    basis.EPSG = RAD_CLASSIC_MAX(basis.EPSG, basis.DS[J]);
}

basis.EPSG = basis.EPSG * RAD_CLASSIC_VALUE(1.0e-12);

basis.valid = true;

#ifdef RAD_CLASSIC_LOCAL_SCALAR
#undef RAD_CLASSIC_LOCAL_SCALAR
#undef RAD_CLASSIC_VALUE
#undef RAD_CLASSIC_REAL
#endif
