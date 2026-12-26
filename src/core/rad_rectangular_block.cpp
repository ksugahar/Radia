/*-------------------------------------------------------------------------
*
* File name:      radrec.cpp
*
* Project:        RADIA
*
* Description:    Magnetic field source:
*                 rectangular parallelepiped with constant (Ampere) current
*                 density -- the current block behind ObjRecCur / ObjArcCur.
*                 (Magnetized rectangular blocks are surface-charge surface-charge
*                 polyhedra now; see radTApplication::SetRecMag.)
*
* Author(s):      Oleg Chubar
*
* First release:  1997
* 
* Copyright (C):  1997 by European Synchrotron Radiation Facility, France
*
-------------------------------------------------------------------------*/

//-------------------------------------------------------------------------
// Implementation of class radTRecCur - a rectangular current-carrying block
// (uniform current density J, volume Biot-Savart field). radTRecCur derives
// from radTg3dRelax. Magnetized rectangular blocks are surface-charge polyhedra now.
//-------------------------------------------------------------------------

#include "rad_rectangular_block.h"
#include "rad_classic_current_block_kernel.h"
#include "rad_classic_far_box.h"
#include "rad_group.h"
#include "rad_application.h"
#include "rad_geometry_3d_aux.h"

#ifndef _INC_MATH
#include <math.h>
#endif

//#ifdef __GNUC__
//#include <strstream.h>
//#else
#include <sstream>
//#endif

//-------------------------------------------------------------------------

extern radTYield radYield;

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

void radTRecCur::B_comp(radTField* FieldPtr)
{
    if(radYield.Check()==0) return;
    const rad_classic_field::LengthRepair repair{
        radCR.AbsRand, radCR.RelRand, radCR.ZeroRand, radCR.ActOnDoubles != 0};
    B_comp_with_repair(FieldPtr, repair);
}

// Keep one compiled CPU implementation for live and captured current blocks.
#if defined(_MSC_VER)
__declspec(noinline)
#elif defined(__GNUC__)
__attribute__((noinline))
#endif
void radTRecCur::B_comp_with_repair(
    radTField* FieldPtr, const rad_classic_field::LengthRepair& repair)
{
    const auto& p = FieldPtr->P;
    const auto& center = CentrPoint;
    const auto& dimensions = Dimensions;
    const auto& key = FieldPtr->FieldKey;
    const bool has_current = J.x!=0. || J.y!=0. || J.z!=0.;
    if((key.B_ || key.H_) && !key.A_ && !key.Phi_ && !key.PreRelax_ && has_current) {
        using rad_classic_field::Vec3;
        constexpr std::array<Vec3,3> axes{{{1.,0.,0.},{0.,1.,0.},{0.,0.,1.}}};
        Vec3 far_field{};
        if(rad_classic_field::EvaluateFarBox<false>(
               {p.x-center.x,p.y-center.y,p.z-center.z}, axes,
               {.5*dimensions.x,.5*dimensions.y,.5*dimensions.z}, {J.x,J.y,J.z}, far_field)) {
            const TVector3d contribution(far_field.x,far_field.y,far_field.z);
            if(key.B_) FieldPtr->B += contribution;
            if(key.H_) FieldPtr->H += contribution;
            return;
        }
    }
    const auto corners = rad_classic_field::CurrentBlockCorners(
        {p.x,p.y,p.z}, {center.x,center.y,center.z},
        {dimensions.x,dimensions.y,dimensions.z}, repair);
    const auto [x0,x1,y0,y1,z0,z1] = corners;
    if(key.J_ && has_current && x0*x1<0 && y0*y1<0 && z0*z1<0) FieldPtr->J += J;
    if(!key.B_ && !key.H_ && !key.A_ && !key.Phi_ && !key.PreRelax_) return;
    if(!key.A_ && !key.Phi_ && !has_current) return;

    const auto [integral,D000,D100,D010,D110,D001,D101,D011,D111] =
        rad_classic_field::CurrentBlockMoments(corners);
    constexpr double ConstForJ = 1.e-7;
	if(FieldPtr->FieldKey.A_)
	{
		// Vector potential A from uniform current density J:
		// A = (mu_0 / 4*pi) * J * integral(1/|r-r'|) dV'
		//
		// For a rectangular parallelepiped, the integral has the form (Durand):
		// I = -sum over 8 corners of (+/-) * f(X,Y,Z)
		// where f(X,Y,Z) = X*Y*asinh(Z/sqrt(X^2+Y^2)) + Y*Z*asinh(X/sqrt(Y^2+Z^2)) + Z*X*asinh(Y/sqrt(Z^2+X^2))
		//                  - X^2/2*atan(YZ/XR) - Y^2/2*atan(ZX/YR) - Z^2/2*atan(XY/ZR)
		// with R = sqrt(X^2 + Y^2 + Z^2)
		//
		// Note: asinh(z/sqrt(x^2+y^2)) = ln((z+R)/sqrt(x^2+y^2)), which differs from ln(|z|+R)
		//
		// Corners are at (x0,y0,z0), (x1,y0,z0), (x0,y1,z0), (x1,y1,z0),
		//                (x0,y0,z1), (x1,y0,z1), (x0,y1,z1), (x1,y1,z1)
		// with signs: +, -, -, +, -, +, +, -

		// Small epsilon to avoid division by zero
		const double eps = 1e-30;

		// Helper function macro for asinh terms
		// asinh(z/sqrt(x^2+y^2)) where we need to handle the sqrt carefully
		#define ASINH_TERM(x,y,z) ((x)*(y)*asinh((z)/(sqrt((x)*(x)+(y)*(y)+eps))))
		#define ATAN_TERM(x,y,z,R) ((x)*(x)/2.*atan((y)*(z)/((x)*(R)+eps)))

		// Compute f(X,Y,Z) for each corner using asinh form
		// f = X*Y*asinh(Z/sqrt(X^2+Y^2)) + Y*Z*asinh(X/sqrt(Y^2+Z^2)) + Z*X*asinh(Y/sqrt(Z^2+X^2))
		//     - X^2/2*atan(YZ/XR) - Y^2/2*atan(ZX/YR) - Z^2/2*atan(XY/ZR)

		// Corner 000: (x0, y0, z0), sign = +1
		double f000 = ASINH_TERM(x0,y0,z0) + ASINH_TERM(y0,z0,x0) + ASINH_TERM(z0,x0,y0)
		            - ATAN_TERM(x0,y0,z0,D000) - ATAN_TERM(y0,z0,x0,D000) - ATAN_TERM(z0,x0,y0,D000);

		// Corner 100: (x1, y0, z0), sign = -1
		double f100 = ASINH_TERM(x1,y0,z0) + ASINH_TERM(y0,z0,x1) + ASINH_TERM(z0,x1,y0)
		            - ATAN_TERM(x1,y0,z0,D100) - ATAN_TERM(y0,z0,x1,D100) - ATAN_TERM(z0,x1,y0,D100);

		// Corner 010: (x0, y1, z0), sign = -1
		double f010 = ASINH_TERM(x0,y1,z0) + ASINH_TERM(y1,z0,x0) + ASINH_TERM(z0,x0,y1)
		            - ATAN_TERM(x0,y1,z0,D010) - ATAN_TERM(y1,z0,x0,D010) - ATAN_TERM(z0,x0,y1,D010);

		// Corner 110: (x1, y1, z0), sign = +1
		double f110 = ASINH_TERM(x1,y1,z0) + ASINH_TERM(y1,z0,x1) + ASINH_TERM(z0,x1,y1)
		            - ATAN_TERM(x1,y1,z0,D110) - ATAN_TERM(y1,z0,x1,D110) - ATAN_TERM(z0,x1,y1,D110);

		// Corner 001: (x0, y0, z1), sign = -1
		double f001 = ASINH_TERM(x0,y0,z1) + ASINH_TERM(y0,z1,x0) + ASINH_TERM(z1,x0,y0)
		            - ATAN_TERM(x0,y0,z1,D001) - ATAN_TERM(y0,z1,x0,D001) - ATAN_TERM(z1,x0,y0,D001);

		// Corner 101: (x1, y0, z1), sign = +1
		double f101 = ASINH_TERM(x1,y0,z1) + ASINH_TERM(y0,z1,x1) + ASINH_TERM(z1,x1,y0)
		            - ATAN_TERM(x1,y0,z1,D101) - ATAN_TERM(y0,z1,x1,D101) - ATAN_TERM(z1,x1,y0,D101);

		// Corner 011: (x0, y1, z1), sign = +1
		double f011 = ASINH_TERM(x0,y1,z1) + ASINH_TERM(y1,z1,x0) + ASINH_TERM(z1,x0,y1)
		            - ATAN_TERM(x0,y1,z1,D011) - ATAN_TERM(y1,z1,x0,D011) - ATAN_TERM(z1,x0,y1,D011);

		// Corner 111: (x1, y1, z1), sign = -1
		double f111 = ASINH_TERM(x1,y1,z1) + ASINH_TERM(y1,z1,x1) + ASINH_TERM(z1,x1,y1)
		            - ATAN_TERM(x1,y1,z1,D111) - ATAN_TERM(y1,z1,x1,D111) - ATAN_TERM(z1,x1,y1,D111);

		#undef ASINH_TERM
		#undef ATAN_TERM

		// Sum with alternating signs, then negate (from derivation matching scipy)
		// I = -(f000 - f100 - f010 + f110 - f001 + f101 + f011 - f111)
		double scalarIntegral = -(f000 - f100 - f010 + f110 - f001 + f101 + f011 - f111);

		// A = (mu_0 / 4*pi) * J * scalarIntegral
		FieldPtr->A += ConstForJ * scalarIntegral * J;
	}
    if(key.B_ || key.H_)
    {
        const auto field = rad_classic_field::CurrentBlockField({J.x,J.y,J.z}, integral);
        const TVector3d contribution(field.x,field.y,field.z);
        FieldPtr->B += contribution;
        FieldPtr->H += contribution;
    }
// [magnetization demag-tensor B/H + PreRelax block REMOVED 2026-06-28: current-only]
}

//-------------------------------------------------------------------------

// radTRecCur::B_compMultipole (magnetization multipole expansion) REMOVED 2026-06-28 (current-only)

//-------------------------------------------------------------------------

void radTRecCur::B_intUtilSpecCaseZeroVxVy(const TVector3d& P1, const TVector3d& P2, short J_is_Zero, TMatrix3d& F, TVector3d& G)
{
	double z2_m_z1 = P2.z - P1.z;

	const double Pi = 3.141592653589793238;
	double PiMult1, PiMult2, PiMult3;
	PiMult1 = PiMult2 = PiMult3 = 0.;

	double x1x1 = P1.x*P1.x;
	double y1y1 = P1.y*P1.y;
	double x2x2 = P2.x*P2.x;
	double y2y2 = P2.y*P2.y;

	if(J_is_Zero)
	{
		F.Str0.x = F.Str1.x = F.Str2.x = F.Str2.y = F.Str2.z = 0.;
		double SumAtan1 = atan(TransAtans(TransAtans(-P2.x/P1.y, P1.x/P1.y, PiMult1), TransAtans(P2.x/P2.y, -P1.x/P2.y, PiMult2), PiMult3)) 
			            + Pi*(PiMult1+PiMult2+PiMult3);
		F.Str1.y = -z2_m_z1*SumAtan1;
		double SumAtan2 = atan(TransAtans(TransAtans(-P2.y/P1.x, P1.y/P1.x, PiMult1), TransAtans(P2.y/P2.x, -P1.y/P2.x, PiMult2), PiMult3)) 
			            + Pi*(PiMult1+PiMult2+PiMult3);
		F.Str0.z = -z2_m_z1*SumAtan2;
		F.Str0.y = F.Str1.z = 0.5*z2_m_z1*log(((x1x1+y2y2)*(x2x2+y1y1))/((x1x1+y1y1)*(x2x2+y2y2)));
	}
	else
	{
		double SumAtan_x1 = atan(TransAtans(-P1.y/P1.x, P2.y/P1.x, PiMult1)) + Pi*PiMult1;
		double SumAtan_x2 = atan(TransAtans(-P2.y/P2.x, P1.y/P2.x, PiMult1)) + Pi*PiMult1;
		G.x = z2_m_z1*(P1.x*SumAtan_x1 + P2.x*SumAtan_x2 + 0.5*(P1.y*log((x2x2+y1y1)/(x1x1+y1y1)) + P2.y*log((x1x1+y2y2)/(x2x2+y2y2))));
		double SumAtan_y1 = atan(TransAtans(-P1.x/P1.y, P2.x/P1.y, PiMult1)) + Pi*PiMult1;
		double SumAtan_y2 = atan(TransAtans(-P2.x/P2.y, P1.x/P2.y, PiMult1)) + Pi*PiMult1;
		G.y = z2_m_z1*(P1.y*SumAtan_y1 + P2.y*SumAtan_y2 + 0.5*(P1.x*log((x1x1+y2y2)/(x1x1+y1y1)) + P2.x*log((x2x2+y1y1)/(x2x2+y2y2))));
		G.z = 0.;
	}
}

//-------------------------------------------------------------------------


//-------------------------------------------------------------------------

// radTRecCur::SubdivideItself REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTRecCur::Dump / DumpPureObjInfo REMOVED (Phase B2b, 2026-04-15)

//-------------------------------------------------------------------------

// DumpBin / DumpBin_RecMag / DumpBinParse_RecMag REMOVED (Phase B2c, 2026-04-15)

//-------------------------------------------------------------------------

// radTRecCur::ConvertToPolyhedron body REMOVED 2026-06-28: a current block is never converted
// (the magnet path now builds the surface-charge polyhedron directly in SetRecMag). The override is now an
// inline { return 1; } in rad_rectangular_block.h (1 = "handled", so radTGroup conversion succeeds).

//-------------------------------------------------------------------------

// radTRecCur::SubdivideItselfByOneSetOfParPlanes REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTRecCur::SubdivideItselfByPlanesParToFace REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTRecCur::CutItself REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTRecCur::FindLowestAndUppestVertices REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTRecCur::CheckVertexPtsPositionsWithRespectToPlane REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

void radTRecCur::Push_backCenterPointAndField(radTFieldKey* pFieldKey, radTVectPairOfVect3d* pVectPairOfVect3d, radTrans* pBaseTrans, radTg3d* g3dSrcPtr, radTApplication* pAppl)
{// Attention: this assumes no more than one transformation with mult. no more than 1 !!!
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

	if(pFieldKey->M_)
	{
		if(J_IsNotZero) return;
		Pair.V2 = (pTrans == 0)? Magn : pTrans->TrVectField(Magn);
	}
	else if(pFieldKey->J_)
	{
		if(!J_IsNotZero) return;
		Pair.V2 = (pTrans == 0)? J : pTrans->TrVectField(J);
	}
	else
	{
		radTCompCriterium CompCriterium;
		TVector3d ZeroVect(0.,0.,0.);
		radTField Field(*pFieldKey, CompCriterium, CP, ZeroVect, ZeroVect, ZeroVect, ZeroVect, 0.);
		g3dSrcPtr->B_genComp(&Field);
		Pair.V2 = (pFieldKey->B_)? Field.B : ((pFieldKey->H_)? Field.H : ((pFieldKey->A_)? Field.A : ZeroVect));
	}
	pVectPairOfVect3d->push_back(Pair);
}

//-------------------------------------------------------------------------

void radTRecCur::VerticesInLocFrame(radTVectorOfVector3d& OutVect, bool EnsureUnique)
{
	TVector3d HalfDim = 0.5*Dimensions;
	double xMin = CentrPoint.x - HalfDim.x, xMax = CentrPoint.x + HalfDim.x;
	double yMin = CentrPoint.y - HalfDim.y, yMax = CentrPoint.y + HalfDim.y;
	double zMin = CentrPoint.z - HalfDim.z, zMax = CentrPoint.z + HalfDim.z;

	TVector3d P1(xMin, yMin, zMin); OutVect.push_back(P1);
	TVector3d P2(xMax, yMin, zMin); OutVect.push_back(P2);
	TVector3d P3(xMin, yMax, zMin); OutVect.push_back(P3);
	TVector3d P4(xMax, yMax, zMin); OutVect.push_back(P4);

	TVector3d P5(xMin, yMin, zMax); OutVect.push_back(P5);
	TVector3d P6(xMax, yMin, zMax); OutVect.push_back(P6);
	TVector3d P7(xMin, yMax, zMax); OutVect.push_back(P7);
	TVector3d P8(xMax, yMax, zMax); OutVect.push_back(P8);
}

//-------------------------------------------------------------------------
