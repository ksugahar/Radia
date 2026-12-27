/*-------------------------------------------------------------------------
*
* File name:      radarccu.cpp
*
* Project:        RADIA
*
* Description:    Magnetic field source:
*                 rectangular cross-section arc with azimuthal current
*
* Author(s):      Oleg Chubar, Pascal Elleaume
*
* First release:  1997
*
* Copyright (C):  1997 by European Synchrotron Radiation Facility, France
*
* References for analytical formulas:
*   [1] Full circular coil B-field: See rad_elliptic_integral.cpp
*       - J.C. Simpson et al., NASA Tech Report, 2001
*       - J.C. Maxwell, "A Treatise on Electricity and Magnetism", 1873
*
*   [2] Arc coil B-field (analytical azimuthal integration):
*       - A. Kameari, "Calculation of Transient 3D Eddy Current using
*         Edge-Elements", IEEE Trans. Magn., Vol. 26, No. 2, 1990
*       - T. Nakata, N. Takahashi, K. Fujiwara, "Summary of Results for
*         TEAM Problem 7", COMPEL, Vol. 9, No. 2, 1990
*
*   [3] Rectangular cross-section integration (1/r integral over rectangle):
*       - A. Kameari, "Transient Eddy Current Analysis on the Two-Dimensional
*         Finite Element Method with Edge Elements", IEEJ Trans., Vol. 110-D,
*         No. 5, 1990 (in Japanese, known as "Kameari formula")
*       - D.R. Wilton, S.M. Rao, A.W. Glisson, "Potential Integrals for
*         Uniform and Linear Source Distributions on Polygonal and Polyhedral
*         Domains", IEEE Trans. AP, Vol. 32, No. 3, March 1984
*
*   [4] Adaptive quadrature for near-field azimuthal integration:
*       - R. Piessens, E. de Doncker-Kapenga, C.W. Ueberhuber, D.K. Kahaner,
*         "QUADPACK: A Subroutine Package for Automatic Integration",
*         Springer-Verlag, 1983 - Gauss-Kronrod 7-15 adaptive quadrature
*
-------------------------------------------------------------------------*/

#include "rad_application.h"
#include "rad_arc_current.h"
// #include "rad_subdivided_arc_current.h" REMOVED (Phase C, 2026-04-16)
#include "rad_elliptic_integral.h"
#include "rad_arc_section.h" // Regularized near sections and smooth far moments.

#include <algorithm>
#include <limits>
#include <math.h>
#include <sstream>
#include <stdexcept>

namespace {

// With both corners on each radial edge, reuse their distances and
// the inverse hyperbolic sines shared by the constant and linear moments.
double VectorPotentialSection(double a, double q, double zi, double zo,
                              double ri, double ro)
{
    const double q2 = q*q;
    const double vi = std::sqrt(zi*zi+q2), vo = std::sqrt(zo*zo+q2);
    auto edge = [=](double radius) {
        const double u = radius-a, k2 = u*u+q2;
        const double k = std::sqrt(k2);
        auto corner = [=](double v, double axial) {
            const double d = std::sqrt(u*u+axial*axial);
            const double radial = k != 0. ? std::asinh(v/k) : 0.;
            double value = (a*u+k2/2)*radial+v*d/2;
            if (v != 0.) value += a*v*std::asinh(u/axial);
            if (q != 0.) value -= a*q*std::atan2(u*v,q*d);
            return value;
        };
        return corner(zo,vo)-corner(zi,vi);
    };
    return edge(ro)-edge(ri);
}

// After exact integration through the winding height, the swept sector
// has radial weight r'*(ro-max(ri,r')). Integrate it at each axial face.
double SolidAngleFace(double a, double q, double ri, double ro)
{
    if (q == 0. && a <= 0.) {
        if (a == 0.) return (ro-ri)*(ro+ri)/2;
        q = std::numeric_limits<double>::min();
    }
    auto inner = [=](double r) {
        const double u = r-a;
        return std::hypot(u,q)+a*std::asinh(u/q);
    };
    auto outer = [=](double r) {
        const double u = r-a, d = std::hypot(u,q);
        return (ro-2*a-u/2)*d+(a*(ro-a)+q*q/2)*std::asinh(u/q);
    };
    return (ro-ri)*(inner(ri)-inner(0.))+outer(ro)-outer(ri);
}

using RadArcSection::Vec;

template<class F>
Vec RefinePotential(const F& f, double lo, double hi, const Vec& coarse,
                    const Vec& floor, int depth)
{
    const double mid = (lo+hi)/2;
    const Vec left = RadArcSection::Gauss4(f,lo,mid);
    const Vec right = RadArcSection::Gauss4(f,mid,hi);
    Vec fine{};
    bool converged = true;
    for (int k=0; k<3; ++k) {
        fine[k] = left[k]+right[k];
        converged &= std::abs(fine[k]-coarse[k]) <= 1.e-10*(std::abs(fine[k])+floor[k]);
    }
    if (converged) return fine;
    if (depth == 0) return RadArcSection::IntegrationFailure("Arc potential did not converge");
    const auto a = RefinePotential(f,lo,mid,left,floor,depth-1);
    const auto b = RefinePotential(f,mid,hi,right,floor,depth-1);
    for (int k=0; k<3; ++k) fine[k] = a[k]+b[k];
    return fine;
}

Vec ArcPotentials(double r, double z, double ri, double ro, double h,
                  double lo, double hi, bool vector, bool scalar)
{
    using namespace RadArcSection;
    constexpr double pi = 3.14159265358979323846;
    const double span = hi-lo;
    const bool ring = IsFullCircle(lo,hi);
    const double zi = -h/2-z, zo = h/2-z;
    auto section = [=](double phi) -> Vec {
        const double c = std::cos(phi), s = std::sin(phi);
        const double a = r*c, q = std::abs(r*s);
        const double ap = vector ? VectorPotentialSection(a,q,zi,zo,ri,ro) : 0.;
        const double omega = scalar && z != 0.
            ? SolidAngleFace(a,std::hypot(q,zo),ri,ro)
              - SolidAngleFace(a,std::hypot(q,zi),ri,ro) : 0.;
        return {-s*ap,c*ap,omega};
    };
    if (r == 0.) {
        const Vec value = section(0.);
        return {ring ? 0. : value[1]*(std::cos(hi)-std::cos(lo)),
                ring ? 0. : value[1]*(std::sin(hi)-std::sin(lo)), value[2]*span};
    }

    const double distance = std::hypot(r-std::clamp(r,ri,ro),std::max(0.,std::abs(z)-h/2));
    const bool far = distance >= 2*std::max(ro,h);
    Vec result{};
    auto add = [&](const Vec& value, double odd, double even) {
        result[0] += odd*value[0];
        result[1] += even*value[1];
        result[2] += even*value[2];
    };
    if (ring && far) {
        // Periodic trapezoidal rule, pairing conjugate azimuths.
        constexpr int count = 24;
        add(section(0.),0.,1.);
        for (int i=1; i<count/2; ++i) add(section(2*pi*i/count),0.,2.);
        add(section(pi),0.,1.);
        for (double& component : result) component *= 2*pi/count;
        return result;
    }
    auto integrate = [&](double start, double end, double odd, double even) {
        if (end <= start) return;
        auto integrand = [&](double phi) {
            Vec value = section(phi);
            if (odd == 0.) value[0] = 0.;
            return value;
        };
        if (far) {
            add(GaussFixed(integrand,start,end,16),odd,even);
            return;
        }
        // Cluster nodes towards the closest azimuth when it is an endpoint.
        auto graded = [&](double t) {
            const double t2 = t*t;
            const bool grade = start == 0.;
            Vec value = integrand(start+(end-start)*(grade ? t2*t : t));
            for (double& component : value) component *= (end-start)*(grade ? 3*t2 : 1.);
            return value;
        };
        const Vec coarse = Gauss4(graded,0.,1.);
        const Vec floor = {std::abs(coarse[0])*0.01,std::abs(coarse[1])*0.01,std::abs(coarse[2])*0.01};
        add(RefinePotential(graded,0.,1.,coarse,floor,20),odd,even);
    };
    if (ring) {
        integrate(0.,pi,0.,2.);
    } else {
        // Split at reflection axes, then combine positive and negative
        // azimuth intervals over their common range.
        lo = std::remainder(lo,2*pi);
        hi = lo+span;
        struct Piece { double lo, hi, sign; };
        std::array<Piece,4> pieces{};
        std::array<double,8> knots{};
        int count = 0;
        while (lo < hi) {
            const double end = std::min(hi,(std::floor(lo/pi)+1)*pi);
            if (end <= lo || count == 4) return IntegrationFailure("Arc potential interval collapsed");
            const double a = std::abs(std::remainder(lo,2*pi));
            const double b = std::abs(std::remainder(end,2*pi));
            pieces[count] = {std::min(a,b),std::max(a,b),b>a ? 1. : -1.};
            knots[2*count] = std::min(a,b);
            knots[2*count+1] = std::max(a,b);
            ++count;
            lo = end;
        }
        std::sort(knots.begin(),knots.begin()+2*count);
        for (int i=1; i<2*count; ++i) {
            const double start = knots[i-1], end = knots[i];
            double odd = 0., even = 0.;
            for (int k=0; k<count; ++k) {
                if (pieces[k].lo <= start && pieces[k].hi >= end) {
                    odd += pieces[k].sign;
                    even += 1.;
                }
            }
            if (even != 0.) integrate(start,end,odd,even);
        }
    }
    return result;
}

} // namespace

void radTArcCur::B_compElliptic(radTField* FieldPtr)
{
	const double Pi = 3.141592653589793238;
	const double TwoPi = 2.0 * Pi;
	// Biot-Savart constant: B = (mu_0/4*pi) * integral(I dl x r / r^3)
	// Radia now uses SI units (meters) internally.
	// ConstForJ = mu_0/(4*pi) = 1e-7 H/m
	const double ConstForJ = 1.0e-7;

	TVector3d P_mi_CenPo = FieldPtr->P - CircleCentrPoint;

	double r2_xy = P_mi_CenPo.x*P_mi_CenPo.x + P_mi_CenPo.y*P_mi_CenPo.y;
	// Preserve the exact axis so the circular-loop analytic axis branch runs.
	// A fixed squared-radius offset changes both the field and its direction.
	double r = sqrt(r2_xy);
	double phi_obs = (r == 0.0) ? 0.0 : atan2(P_mi_CenPo.y, P_mi_CenPo.x);
	double z = P_mi_CenPo.z;

	// Check if this is a full circular coil or an arc
	double delta_phi = Phi_max - Phi_min;
	// Only absorb endpoint subtraction roundoff, not a physically missing sector.
	bool is_full_circle = (fabs(delta_phi - TwoPi) <= 8.0*2.2204460492503131e-16*TwoPi);

	double IntForAx = 0.0, IntForAy = 0.0;
	double IntForBx = 0.0, IntForBy = 0.0, IntForBz = 0.0;
	double IntForPhi = 0.0;  // Magnetic scalar potential [A]

	if (is_full_circle) {
		if (FieldPtr->FieldKey.B_ || FieldPtr->FieldKey.H_) {
			const auto b = (r < 1.e-5*R_min)
				? RadArcSection::FullCircleAxis(r,z,R_min,R_max,Height)
				: RadArcSection::Field(r,z,R_min,R_max,Height,0.,TwoPi);
			IntForBx = ConstForJ*J_azim*b[0]*cos(phi_obs);
			IntForBy = ConstForJ*J_azim*b[0]*sin(phi_obs);
			IntForBz = ConstForJ*J_azim*b[2];
		}
	} else {
		if (FieldPtr->FieldKey.B_ || FieldPtr->FieldKey.H_) {
			const auto b = RadArcSection::Field(r, z, R_min, R_max, Height,
			                                    Phi_min-phi_obs, Phi_max-phi_obs);
			const double c = cos(phi_obs), s = sin(phi_obs);
			IntForBx = ConstForJ*J_azim*(c*b[0]-s*b[1]);
			IntForBy = ConstForJ*J_azim*(s*b[0]+c*b[1]);
			IntForBz = ConstForJ*J_azim*b[2];
		}

    }

    if (FieldPtr->FieldKey.A_ || FieldPtr->FieldKey.Phi_) {
        const double lo = is_full_circle ? 0. : Phi_min-phi_obs;
        const double hi = is_full_circle ? TwoPi : Phi_max-phi_obs;
        const auto potential = ArcPotentials(r,z,R_min,R_max,Height,lo,hi,
                                             FieldPtr->FieldKey.A_,FieldPtr->FieldKey.Phi_);
        const double c = cos(phi_obs), s = sin(phi_obs);
        IntForAx = ConstForJ*J_azim*(c*potential[0]-s*potential[1]);
        IntForAy = ConstForJ*J_azim*(s*potential[0]+c*potential[1]);
        IntForPhi = J_azim*potential[2]/(4*Pi);
    }

	if (!PerturbGeometry &&
	    !(std::isfinite(IntForAx) && std::isfinite(IntForAy) &&
	      std::isfinite(IntForBx) && std::isfinite(IntForBy) &&
	      std::isfinite(IntForBz) && std::isfinite(IntForPhi)))
		throw std::domain_error("Non-finite field at an exact arc evaluation point");

	// Apply results
	// Note: CircularLoopBField outputs B in Tesla.
	// However, Radia stores B internally as "equivalent magnetization" (B/mu_0 in A/m)
	// because OutFieldCompRes multiplies by mu_0 when returning B values.
	// So we divide by mu_0 here to store B/mu_0, then OutFieldCompRes will multiply
	// by mu_0 to give the correct B value in Tesla.
	const double InvMu0 = 1.0 / (4.0 * 3.141592653589793238 * 1.0e-7);  // 1/mu_0 = 795774.715 (A/m)/T

	if (FieldPtr->FieldKey.A_) {
		TVector3d BufA(IntForAx, IntForAy, 0.0);
		FieldPtr->A += BufA;
	}
	if (FieldPtr->FieldKey.B_ || FieldPtr->FieldKey.H_) {
		// Convert from Tesla to A/m (internal format)
		TVector3d BufB(IntForBx * InvMu0, IntForBy * InvMu0, IntForBz * InvMu0);
		FieldPtr->B += BufB;
		FieldPtr->H += BufB;  // For coils in air, H = B/mu_0 = same as internal representation
	}
	if (FieldPtr->FieldKey.Phi_) {
		// Magnetic scalar potential in Amperes
		// An open arc contributes the solid angle of its swept sector.
		FieldPtr->Phi += IntForPhi;
	}
}

//-------------------------------------------------------------------------

// radTArcCur::Dump / DumpPureObjInfo / DumpBin REMOVED (Phase B2b/B2c, 2026-04-15)


// radTArcCur::SubdivideItself REMOVED (Phase C, 2026-04-16)


//-------------------------------------------------------------------------

void radTArcCur::Push_backCenterPointAndField(radTFieldKey* pFieldKey, radTVectPairOfVect3d* pVectPairOfVect3d, radTrans* pBaseTrans, radTg3d* g3dSrcPtr, radTApplication* pAppl)
{// Attention: this assumes no more than one transformation with mult. no more than 1 !!!
	if(pFieldKey->M_) return;
	else
	{
		TVector3d CP = CentrPoint;
		radTrans* pTrans = (g3dListOfTransform.empty())? 0 : (radTrans*)((*(g3dListOfTransform.begin())).Handler_g.rep);

		radTrans TotTrans;
		if(pTrans != 0)
		{
			if(pBaseTrans != 0) 
			{
				TrProduct(pBaseTrans, pTrans, TotTrans);
				pTrans = &TotTrans;
			}
		}
		else
		{
			if(pBaseTrans != 0) pTrans = pBaseTrans;
		}

		if(pTrans != 0) CP = pTrans->TrPoint(CP);
		radTPairOfVect3d Pair(CP);
		if(pFieldKey->J_)
		{
			double Phic = 0.5*(Phi_min + Phi_max);
			TVector3d J(-J_azim*sin(Phic), J_azim*cos(Phic), 0.);
			if(pTrans != 0) J = pTrans->TrVectField(J);
			Pair.V2 = J;
		}
		else
		{
			radTCompCriterium CompCriterium;
			TVector3d ZeroVect(0.,0.,0.);
			radTField Field(*pFieldKey, CompCriterium, CP, ZeroVect, ZeroVect, ZeroVect, ZeroVect, 0.);
			g3dSrcPtr->B_genComp(&Field);
			Pair.V2 = (pFieldKey->M_)? Field.M : ((pFieldKey->B_)? Field.B : ((pFieldKey->H_)? Field.H : ((pFieldKey->A_)? Field.A : ZeroVect)));
		}
		pVectPairOfVect3d->push_back(Pair);
	}
}

//-------------------------------------------------------------------------

void radTArcCur::VerticesInLocFrame(radTVectorOfVector3d& OutVect, bool EnsureUnique) 
{//adds vertices of sectors 
	
	double HalfHeight = 0.5*Height;
	double dPhi = 0.;
	if(NumberOfSectors > 0) dPhi = (Phi_max - Phi_min)/NumberOfSectors;
	double CurPhi = Phi_min;
	
	for(int i=0; i<=NumberOfSectors; i++)
	{
		double CosPhi = cos(CurPhi), SinPhi = sin(CurPhi);
		double RelInnerX = R_min*CosPhi, RelOuterX = R_max*CosPhi;
		double RelInnerY = R_min*SinPhi, RelOuterY = R_max*SinPhi;

		double x = CircleCentrPoint.x + RelInnerX;
		double y = CircleCentrPoint.y + RelInnerY;
		double z = CircleCentrPoint.z - HalfHeight;
		TVector3d LowerInner(x, y, z);

		TVector3d UpperInner = LowerInner;
		UpperInner.z += Height;

		x = CircleCentrPoint.x + RelOuterX;
		y = CircleCentrPoint.y + RelOuterY;
		TVector3d LowerOuter(x, y, z);

		TVector3d UpperOuter = LowerOuter;
		UpperOuter.z += Height;

		OutVect.push_back(LowerInner);
		OutVect.push_back(UpperInner);
		OutVect.push_back(LowerOuter);
		OutVect.push_back(UpperOuter);

		CurPhi += dPhi;
	}
}


//-------------------------------------------------------------------------
//-------------------------------------------------------------------------


//-------------------------------------------------------------------------
