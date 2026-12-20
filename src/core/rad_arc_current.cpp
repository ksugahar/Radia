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

#include <math.h>
#include <sstream>
#include <stdexcept>

//-------------------------------------------------------------------------
// Analytical 1/r integral over a line segment (Wilton formula)
// Reference: Wilton et al., IEEE Trans. AP, 1984
//
// Computes: integral_{line AB} 1/|r-r'| dl'
// where r = (0, 0, z) and the line goes from A to B in the xy-plane
//-------------------------------------------------------------------------
static double InverseRIntegralLine(const double A[2], const double B[2], double z)
{
	const double EPS = 1.0e-15;

	if (z < 0.0) z = -z;  // Use |z| for symmetry

	double ax = B[0] - A[0];
	double ay = B[1] - A[1];
	double AB = sqrt(ax*ax + ay*ay);

	if (AB < EPS) return 0.0;

	// Project A and B onto the line direction
	double dA = (A[0]*ax + A[1]*ay) / AB;  // Projection of A
	double dB = (B[0]*ax + B[1]*ay) / AB;  // Projection of B
	double d = (A[1]*ax - A[0]*ay) / AB;   // Perpendicular distance to line

	double rA = sqrt(A[0]*A[0] + A[1]*A[1] + z*z);  // Distance to A
	double rB = sqrt(B[0]*B[0] + B[1]*B[1] + z*z);  // Distance to B

	// Logarithmic term: d * log((rB+dB)/(rA+dA)) with numerical safeguards
	double log_term = 0.0;
	double ff;
	if (dA > 0.0) {
		double num = rB + dB;
		double den = rA + dA;
		if (fabs(den) > EPS) {
			log_term = log(fabs(num / den));
		}
	} else if ((ff = rB - dB) <= 0.0) {
		if (dA * dB <= 0.0) {
			log_term = 0.0;
		} else if (fabs(dB) > EPS) {
			log_term = log(fabs(dA / dB));
		}
	} else if (fabs(ff) > EPS) {
		log_term = log(fabs((rA - dA) / ff));
	}

	// Arctan term: z * [atan2(d,dA) - atan2(d,dB) - atan2(rA*d, dA*z) + atan2(rB*d, dB*z)]
	double ang = 0.0;
	if (fabs(d) > EPS) {
		ang = atan2(d, dA) - atan2(d, dB) - atan2(rA*d, dA*z) + atan2(rB*d, dB*z);
	}

	return -d * log_term + z * ang;
}

//-------------------------------------------------------------------------
// Analytical 1/r integral over a rectangle (Kameari/Wilton formula)
// Reference: Kameari (1990), Wilton et al. (1984)
//
// Computes: integral_{rectangle} 1/|r-r'| dS'
// where r = (x, y, z) and rectangle has half-sizes (s1, s2) centered at origin
//-------------------------------------------------------------------------
static double InverseRIntegralRectangle(double s1, double s2, double x, double y, double z)
{
	double A[2], B[2];
	double sum = 0.0;

	// Four edges of the rectangle, traversed in order
	// Edge 1: (s1, -s2) -> (s1, s2)
	A[0] = s1 - x;  A[1] = -s2 - y;
	B[0] = s1 - x;  B[1] = s2 - y;
	sum += InverseRIntegralLine(A, B, z);

	// Edge 2: (s1, s2) -> (-s1, s2)
	A[0] = B[0];  A[1] = B[1];
	B[0] = -s1 - x;  B[1] = s2 - y;
	sum += InverseRIntegralLine(A, B, z);

	// Edge 3: (-s1, s2) -> (-s1, -s2)
	A[0] = B[0];  A[1] = B[1];
	B[0] = -s1 - x;  B[1] = -s2 - y;
	sum += InverseRIntegralLine(A, B, z);

	// Edge 4: (-s1, -s2) -> (s1, -s2)
	A[0] = B[0];  A[1] = B[1];
	B[0] = s1 - x;  B[1] = -s2 - y;
	sum += InverseRIntegralLine(A, B, z);

	return sum;
}

//-------------------------------------------------------------------------
// Analytical method using elliptic integrals for full circular coils
// and Kameari/Wilton analytical integration for arc coils
//-------------------------------------------------------------------------

void radTArcCur::B_compElliptic(radTField* FieldPtr)
{
	const double Pi = 3.141592653589793238;
	const double TwoPi = 2.0 * Pi;
	// Biot-Savart constant: B = (mu_0/4*pi) * integral(I dl x r / r^3)
	// Radia now uses SI units (meters) internally.
	// ConstForJ = mu_0/(4*pi) = 1e-7 H/m
	const double ConstForJ = 1.0e-7;

	TVector3d P_mi_CenPo = FieldPtr->P - CircleCentrPoint;

	const double SmallPositive = 1.E-10;
	double r2_xy = P_mi_CenPo.x*P_mi_CenPo.x + P_mi_CenPo.y*P_mi_CenPo.y;
	// Preserve the exact axis so the circular-loop analytic axis branch runs.
	// A fixed squared-radius offset changes both the field and its direction.
	double r = sqrt(r2_xy);
	double r_exact = r;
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
		// A and scalar potential retain elliptic-loop section quadrature.
		// B/H uses closed axis primitives, analytic sections and far-field moments.

		// Integration over cross-section using Gaussian quadrature (4x4)
		// These potential paths require their own section-convergence check.
		// Reference: Abramowitz & Stegun, Table 25.4
		static const int GAUSS_ORDER = 4;
		static const double gp[] = {
			-0.8611363115940526,
			-0.3399810435848563,
			 0.3399810435848563,
			 0.8611363115940526
		};
		static const double gw[] = {
			0.3478548451374538,
			0.6521451548625461,
			0.6521451548625461,
			0.3478548451374538
		};

		double r_mid = 0.5 * (R_max + R_min);
		double r_half = 0.5 * (R_max - R_min);
		double z_half = 0.5 * Height;

		for (int ir = 0; ir < GAUSS_ORDER; ++ir) {
			double r_coil = r_mid + r_half * gp[ir];
			double w_r = gw[ir] * r_half;

			for (int iz = 0; iz < GAUSS_ORDER; ++iz) {
				double z_coil = z_half * gp[iz];  // z relative to coil center
				double w_z = gw[iz] * z_half;

				double w_total = w_r * w_z;

				// Current density J_azim is in A/m^2 (SI units)
				// Integration weights w_r and w_z are in meters
				// dI = J_azim [A/m^2] * w_total [m^2] = J_azim * w_total [A]
				double dI = J_azim * w_total;

				const double cos_phi = cos(phi_obs);
				const double sin_phi = sin(phi_obs);

				// Vector potential
				if (FieldPtr->FieldKey.A_) {
					if (!PerturbGeometry && r > 0.0) {
						const double dz = z_coil - z;
						const double product = r_coil * r;
						const double sum = r_coil*r_coil + r*r + dz*dz;
						// The elliptic routine returns zero when its parameter reaches one.
						if (4.0 * product >= sum + 2.0 * product)
							throw std::domain_error("Singular vector potential at an exact arc quadrature point");
					}
					double dAphi = RadElliptic::CircularLoopAPhi(r, z, r_coil, z_coil, dI);
					// A = A_phi * (-sin(phi), cos(phi), 0) in Cartesian
					IntForAx += dAphi * (-sin_phi);
					IntForAy += dAphi * cos_phi;
				}

				// Magnetic scalar potential: Phi = I * Omega / (4*pi)
				// Omega is the solid angle subtended by the loop
				if (FieldPtr->FieldKey.Phi_) {
					double dOmega = RadElliptic::CircularLoopSolidAngle(r_exact, z, r_coil, z_coil);
					IntForPhi += dI * dOmega / (4.0 * Pi);
				}
			}
		}
		if (FieldPtr->FieldKey.B_ || FieldPtr->FieldKey.H_) {
			const auto b = (r < 1.e-5*R_min)
				? RadArcSection::FullCircleAxis(r,z,R_min,R_max,Height)
				: RadArcSection::Field(r,z,R_min,R_max,Height,0.,TwoPi);
			IntForBx = ConstForJ*J_azim*b[0]*cos(phi_obs);
			IntForBy = ConstForJ*J_azim*b[0]*sin(phi_obs);
			IntForBz = ConstForJ*J_azim*b[2];
		}
	} else {
		const double r_mid = 0.5 * (R_max + R_min);
		const double r_half = 0.5 * (R_max - R_min);
		const double z_half = 0.5 * Height;

		if (FieldPtr->FieldKey.B_ || FieldPtr->FieldKey.H_) {
			const auto b = RadArcSection::Field(r, z, R_min, R_max, Height,
			                                    Phi_min-phi_obs, Phi_max-phi_obs);
			const double c = cos(phi_obs), s = sin(phi_obs);
			IntForBx = ConstForJ*J_azim*(c*b[0]-s*b[1]);
			IntForBy = ConstForJ*J_azim*(s*b[0]+c*b[1]);
			IntForBz = ConstForJ*J_azim*b[2];
		}

		// Vector potential and scalar potential still use numerical integration
		if (FieldPtr->FieldKey.A_ || FieldPtr->FieldKey.Phi_) {
			// Split arc into segments and integrate using analytical 1/r integral for cross-section

			int n_phi = NumberOfSectors;
			if (n_phi < 4) n_phi = 4;

			double dphi = delta_phi / n_phi;

			for (int iphi = 0; iphi < n_phi; ++iphi) {
				double phi_coil = Phi_min + (iphi + 0.5) * dphi;
				double w_phi = dphi;

				double cos_phi_coil = cos(phi_coil);
				double sin_phi_coil = sin(phi_coil);

				// Distance from observation point to coil center at this phi
				double x_coil_center = r_mid * cos_phi_coil;
				double y_coil_center = r_mid * sin_phi_coil;

				double dx = P_mi_CenPo.x - x_coil_center;
				double dy = P_mi_CenPo.y - y_coil_center;

				// Local coordinates relative to coil cross-section center
				double x_local = dx * cos_phi_coil + dy * sin_phi_coil;  // Radial component
				double y_local = -dx * sin_phi_coil + dy * cos_phi_coil; // Tangential component

				// Use analytical 1/r integral over rectangle for vector potential
				if (FieldPtr->FieldKey.A_) {
					double I_rect = InverseRIntegralRectangle(r_half, z_half, x_local, y_local, z);
					double dl = r_mid * w_phi;
					double factor_A = ConstForJ * J_azim * dl * I_rect;

					IntForAx += factor_A * (-sin_phi_coil);
					IntForAy += factor_A * cos_phi_coil;
				}

				// Scalar potential: Phi = sum_filaments dI * Omega_sector / (4*pi)
				// where Omega_sector is the solid angle of the planar sector
				// surface enclosed by the filament arc segment.
				//
				// For each cross-section quadrature point (r_coil, z_coil) and
				// each phi-segment of angular width dphi at phi_coil:
				//   dOmega = dphi * integral_0^{r_coil} h*r'/ D^3 dr'
				// where h = z_obs - z_coil,
				//   D = sqrt((x-r'cos(phi))^2 + (y-r'sin(phi))^2 + h^2)
				// The r' integral is computed via 8-point Gauss-Legendre.
				if (FieldPtr->FieldKey.Phi_) {
					// Cross-section quadrature (2x2 Gauss-Legendre)
					static const double gp2[] = {-0.5773502691896257, 0.5773502691896257};
					static const double gw2[] = {1.0, 1.0};
					// Radial surface integral (8-point Gauss-Legendre on [0, r_coil])
					static const int N_RAD_QUAD = 8;
					static const double gp8[] = {
						-0.9602898564975363, -0.7966664774136267,
						-0.5255324099163290, -0.1834346424956498,
						 0.1834346424956498,  0.5255324099163290,
						 0.7966664774136267,  0.9602898564975363
					};
					static const double gw8[] = {
						0.1012285362903763, 0.2223810344533745,
						0.3137066458778873, 0.3626837833783620,
						0.3626837833783620, 0.3137066458778873,
						0.2223810344533745, 0.1012285362903763
					};

					for (int ir = 0; ir < 2; ++ir) {
						double r_coil = r_mid + r_half * gp2[ir];
						double w_r = gw2[ir] * r_half;

						for (int iz = 0; iz < 2; ++iz) {
							double z_coil = z_half * gp2[iz];
							double w_z = gw2[iz] * z_half;

							double dI = J_azim * w_r * w_z;
							double h = z - z_coil;  // signed height

							// Integrate solid angle of sector strip:
							// integral_0^{r_coil} h * r' / D^3 dr'
							// using 8-point Gauss-Legendre on [0, r_coil]
							double r_integral = 0.0;
							for (int iq = 0; iq < N_RAD_QUAD; ++iq) {
								double r_prime = 0.5 * r_coil * (1.0 + gp8[iq]);
								double w_rp = 0.5 * r_coil * gw8[iq];

								double dx = P_mi_CenPo.x - r_prime * cos_phi_coil;
								double dy = P_mi_CenPo.y - r_prime * sin_phi_coil;
								double D2 = dx*dx + dy*dy + h*h;
								if (PerturbGeometry) D2 += SmallPositive;
								else if (D2 == 0.0)
									throw std::domain_error("Singular scalar potential at an exact arc quadrature point");
								double D = sqrt(D2);

								r_integral += w_rp * h * r_prime / (D * D2);
							}
							// dOmega_sector = dphi * r_integral
							double dOmega = w_phi * r_integral;
							IntForPhi += dI * dOmega / (4.0 * Pi);
						}
					}
				}
			}
		}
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
		// Only computed for full circular coils; arcs return 0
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
