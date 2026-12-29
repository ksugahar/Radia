/*-------------------------------------------------------------------------
*
* File name:      radexpgn.cpp
*
* Project:        RADIA
*
* Description:    Magnetic field source: extruded polygon (prism)
*
* Author(s):      Oleg Chubar, Pascal Elleaume
*
* First release:  1997
* 
* Copyright (C):  1997 by European Synchrotron Radiation Facility, France
*
-------------------------------------------------------------------------*/

#include "rad_application.h"
#include "rad_constants.h"  // Unified mathematical/physical constants
#include "rad_extruded_polygon.h"
// #include "rad_subdivided_extruded_polygon.h" REMOVED (Phase C, 2026-04-16)
#include "rad_geometry_3d_aux.h"

//-------------------------------------------------------------------------

extern radTYield radYield;
#include "rad_classic_hexahedron_kernel.h"

extern radTConvergRepair& radCR;

// Local alias for PI constant (using unified constant from rad_constants.h)
static const double PI = RadConst::PI;

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

// radTExtrPolygon::Dump / DumpPureObjInfo / DumpBin REMOVED (Phase B2b/B2c, 2026-04-15)

//-------------------------------------------------------------------------


//-------------------------------------------------------------------------

void radTExtrPolygon::B_comp(radTField* FieldPtr)
{
	const auto& key = FieldPtr->FieldKey;
	if(!key.PreRelax_ && (key.B_ || key.H_ || key.M_))
	{
		using namespace rad_classic_field;
		const auto& base = static_cast<radTPolygon*>(BasePolygonHandle.rep)->EdgePointsVector;
		const auto& p = FieldPtr->P;
		const Vec3 point{p.x,p.y,p.z}, m{Magn.x,Magn.y,Magn.z};
		const double end = FirstPoint.x + Thickness;
		const auto vertex = [&](std::size_t i, double x) {
			return Vec3{x, FirstPoint.y+(base[i].x-base[0].x), FirstPoint.z+(base[i].y-base[0].y)};
		};
		double area = 0.;
		for(std::size_t i=1; i+1<base.size(); ++i)
		{
			const auto a = base[i]-base[0], b = base[i+1]-base[0];
			area += a.x*b.y-a.y*b.x;
		}
		const bool reverse = (area < 0.) != (end < FirstPoint.x);
		Vec3 field{};
		double angle = 0.;
		const auto triangle = [&](const Vec3& a, const Vec3& b, const Vec3& c) {
			const auto& second = reverse ? c : b;
			const auto& third = reverse ? b : c;
			if(key.B_ || key.M_) angle += TraceSolidAngle(point,a,second,third);
			if(key.B_ || key.H_) field += OrientedMagnetizedFace(a,second,third,m,point);
		};
		for(std::size_t i=0; i<base.size(); ++i)
		{
			const auto j = (i+1)%base.size();
			const Vec3 face[] = {vertex(i,FirstPoint.x),vertex(j,FirstPoint.x),vertex(j,end),vertex(i,end)};
			ForEachQuadTriangle(face,triangle);
		}
		for(std::size_t i=1; i+1<base.size(); ++i)
		{
			triangle(vertex(0,FirstPoint.x),vertex(i+1,FirstPoint.x),vertex(i,FirstPoint.x));
			triangle(vertex(0,end),vertex(i,end),vertex(i+1,end));
		}
		const auto localM = (angle*RadConst::INV_FOUR_PI)*Magn;
		const TVector3d h(field.x,field.y,field.z);
		if(key.B_) FieldPtr->B += h + localM;
		if(key.H_) FieldPtr->H += h;
		if(key.M_) FieldPtr->M += localM;
		if(key.A_)
		{
			radTField potential = *FieldPtr;
			potential.FieldKey.B_ = potential.FieldKey.H_ = potential.FieldKey.M_ = 0;
			potential.A = TVector3d(0.,0.,0.);
			B_comp(&potential);
			FieldPtr->A += potential.A;
		}
		return;
	}
	// Orientation: The prism exis parallel to X !!!
	// Uses RadConst::INV_FOUR_PI for 1/(4*pi) factor
	const double ConstForH = RadConst::INV_FOUR_PI;

	const double Max_k = 1.E+08; // To skip segments in general field computation loop.

	double AbsRandX = radCR.AbsRandMagnitude(FirstPoint.x - CentrPoint.x);
	double AbsRandY = radCR.AbsRandMagnitude(FirstPoint.y - CentrPoint.y);
	double AbsRandZ = radCR.AbsRandMagnitude(FirstPoint.z - CentrPoint.z);
	double RelRandMagn = radCR.AbsRandMagnitude(1.);

	if(radYield.Check()==0) return; // To allow multitasking on Mac: consider better places for this

	radTPolygon* BasePolygonPtr = (radTPolygon*)(BasePolygonHandle.rep);
	int AmOfEdPoInBase = BasePolygonPtr->AmOfEdgePoints;

	TVector3d& ObsPo = FieldPtr->P;

	double z1 = FirstPoint.x - ObsPo.x;  // If this is zero, we get error !
	double z2 = z1 + Thickness;  // If this is zero, we get error !

// Artificial shift of an observation point a bit right of the block's border
// if the point is exactly on the boarder (to avoid "divide by zero" error):
	if(z1==0.) z1 = AbsRandX;
	if(z2==0.) z2 = AbsRandX;

	double z1e2 = z1*z1, z2e2 = z2*z2;
	double absz1 = Abs(z1), absz2 = Abs(z2);

	auto BaseIter = (BasePolygonPtr->EdgePointsVector).begin();

	TVector2d First2d(FirstPoint.y - ObsPo.y, FirstPoint.z - ObsPo.z);
	TVector2d Vect2dToAdd(First2d.x - (*BaseIter).x, First2d.y - (*BaseIter).y);

	double x1 = First2d.x;  // If this is zero, we get error ?
	double y1 = First2d.y;  // If this is zero, we get error ?

// Artificial shift of an observation point a bit right of the block's border
// if the point is exactly on the boarder (to avoid "divide by zero" error):
	if(x1==0.) x1 = AbsRandY;
	if(y1==0.) y1 = AbsRandZ;

	double x1e2 = x1*x1, y1e2 = y1*y1;
	double x2, y2, x2e2, y2e2;

	short A_CompNeeded = FieldPtr->FieldKey.A_;
	short B_orH_CompNeeded = FieldPtr->FieldKey.B_ || FieldPtr->FieldKey.H_;
	short FieldCompNeeded = FieldPtr->FieldKey.PreRelax_ || B_orH_CompNeeded || A_CompNeeded;

	short InsideZ = (z1*z2<0);
	int X_In_Count=0, X_Out_Count=0;
	int Y_In_Count=0, Y_Out_Count=0;

	short OutsideGateX=1, OutsideGateY=1;

	short MagnCompNeeded = (FieldPtr->FieldKey.M_ || FieldPtr->FieldKey.B_) && InsideZ;
	// This is not final yet!

	int AmOfEdPoInBase_mi_1 = AmOfEdPoInBase - 1;

	double S11=0., S12=0., S13=0., S22=0., S23=0., S33=0.;
	double ArgSumAtans1=0., PiMultSumAtans1=0.;
	double ArgSumLogs2=1., ArgSumLogs4=1.;

	double SumLogs1, SumLogs3;
	double SumLogs4A, SumLogs5A, SumLogs6A, SumLogs7A;

	double AS12, AS13, AS23;
	double ArgSumAtans3A, ArgSumAtans4A, ArgSumAtans5A, ArgSumAtans6A, ArgSumAtans8A, ArgSumAtans9A,
		   PiMultSumAtans3A, PiMultSumAtans4A, PiMultSumAtans5A, PiMultSumAtans6A, PiMultSumAtans8A, PiMultSumAtans9A,
		   PhCorrSumAtans3A, PhCorrSumAtans4A;
	if(A_CompNeeded)
	{
		AS12 = AS13 = AS23 = 0.;
		ArgSumAtans3A = ArgSumAtans4A = ArgSumAtans5A = ArgSumAtans6A = ArgSumAtans8A = ArgSumAtans9A = 0.;
		PiMultSumAtans3A = PiMultSumAtans4A = PiMultSumAtans5A = PiMultSumAtans6A = PiMultSumAtans8A = PiMultSumAtans9A = 0.;
		PhCorrSumAtans3A = PhCorrSumAtans4A = 0.;
	}

	double four_be2ke2, four_be2be2ke2, be2mke2z2e2, be2pke2z2e2, be2mke2z2e2e2, be2pke2z2e2e2, 
		   DFlipRepSumAtans1, BufDen,
		   be2mke2z1e2, be2pke2z1e2, be2mke2z1e2e2, be2pke2z1e2e2,
		   Buf1Num, Buf2Num, xFlp1, xFlp2, xFlp,
		   xFlpe2, kxFlp, kxFlppb, kxFlpmb, kxFlppbe2, SqRoot;

	for(int i=0; i<AmOfEdPoInBase; i++)
	{
		++BaseIter;
		if(i!=AmOfEdPoInBase_mi_1)
		{
			x2 = (*BaseIter).x + Vect2dToAdd.x;  // If this is zero, we get error !
			y2 = (*BaseIter).y + Vect2dToAdd.y;  // If this is zero, we get error !
		}
		else
		{
			x2 = First2d.x;  // If this is zero, we get error !
			y2 = First2d.y;  // If this is zero, we get error !
		}

		// Artificial shift of an observation point a bit right of the block's border
		// if the point is exactly on the boarder (to avoid "divide by zero" error):
		// Removing this may be dangerous for the Checking-If-Inside
		if(x2==0.) x2 = AbsRandY;
		if(y2==0.) y2 = AbsRandZ;

		x2e2 = x2*x2; y2e2 = y2*y2;

		double x2mx1 = x2-x1;
		double y2my1 = y2-y1;
		double abs_x2mx1 = Abs(x2mx1), abs_y2my1 = Abs(y2my1);

		if(abs_x2mx1*Max_k > abs_y2my1)
		{
			double k = y2my1/x2mx1, b = y1 - k*x1;  // If b is zero, we get error !
			if(b==0.) b = AbsRandZ;

			if(MagnCompNeeded)
			{
				if(x1*x2 <= 0.)
				{
					short LocInside = ((x2>x1)? (b<=0) : (b>=0));
					X_In_Count += LocInside? 1 : 0;
					X_Out_Count += (!LocInside)? 1 : 0;

					OutsideGateX = 0;
				}
				if(y1*y2 <= 0.)	OutsideGateY = 0;
			}

			if(FieldCompNeeded)
			{
				double bk = b*k, ke2 = k*k, be2 = b*b, twob = 2.*b;
				double ke2p1 = ke2+1.;
				if(ke2p1==0.) ke2p1 = RelRandMagn;
				double sqrtke2p1 = sqrt(ke2p1);

				double kx1 = k*x1, kx2 = k*x2;
				double bpkx1 = b+kx1, bpkx2 = b+kx2;
				if(bpkx1==0.) bpkx1 = AbsRandZ;
				if(bpkx2==0.) bpkx2 = AbsRandZ;

				double bpkx1e2 = bpkx1*bpkx1, bpkx2e2 = bpkx2*bpkx2;
				double kx1mb = -b+kx1, kx2mb = -b+kx2; 
				//double R11 = sqrt(x1e2 + bpkx1e2 + z1e2), R12 = sqrt(x1e2 + bpkx1e2 + z2e2), R21 = sqrt(x2e2 + bpkx2e2 + z1e2), R22 = sqrt(x2e2 + bpkx2e2 + z2e2);
				double R11 = radCR.DoublePlus(sqrt(x1e2 + bpkx1e2 + z1e2)), R12 = radCR.DoublePlus(sqrt(x1e2 + bpkx1e2 + z2e2)), R21 = radCR.DoublePlus(sqrt(x2e2 + bpkx2e2 + z1e2)), R22 = radCR.DoublePlus(sqrt(x2e2 + bpkx2e2 + z2e2));

				double x1e2pz1e2 = x1e2+z1e2, x1e2pz2e2 = x1e2+z2e2, x2e2pz1e2 = x2e2+z1e2, x2e2pz2e2 = x2e2+z2e2;
				double bkpx1pke2x1 = bk+ke2p1*x1, bkpx2pke2x2 = bk+ke2p1*x2;  // If this is zero, we get error !
				if(bkpx1pke2x1==0.) bkpx1pke2x1 = AbsRandY;
				if(bkpx2pke2x2==0.) bkpx2pke2x2 = AbsRandY;

				double kz1e2 = k*z1e2, kz2e2 = k*z2e2;
				double ke2z1e2 = k*kz1e2, ke2z2e2 = k*kz2e2;
				double ke2z1e2mbe2 = ke2z1e2-be2, ke2z2e2mbe2 = ke2z2e2-be2, ke2z1e2pbe2 = ke2z1e2+be2, ke2z2e2pbe2 = ke2z2e2+be2;
				double bdz1 = b/z1, bdz2 = b/z2, bx1 = b*x1, bx2 = b*x2;
				double R11pbpkx1 = bpkx1+R11, R12pbpkx1 = bpkx1+R12, R21pbpkx2 = bpkx2+R21, R22pbpkx2 = bpkx2+R22;

				double AbsRandR11 = 100.*radCR.AbsRandMagnitude(R11);
				double AbsRandR12 = 100.*radCR.AbsRandMagnitude(R12);
				double AbsRandR21 = 100.*radCR.AbsRandMagnitude(R21);
				double AbsRandR22 = 100.*radCR.AbsRandMagnitude(R22);

				if(R11pbpkx1 < AbsRandR11) R11pbpkx1 = 0.5*(x1e2 + z1e2)/Abs(bpkx1);
				if(R12pbpkx1 < AbsRandR12) R12pbpkx1 = 0.5*(x1e2 + z2e2)/Abs(bpkx1);
				if(R21pbpkx2 < AbsRandR21) R21pbpkx2 = 0.5*(x2e2 + z1e2)/Abs(bpkx2);
				if(R22pbpkx2 < AbsRandR22) R22pbpkx2 = 0.5*(x2e2 + z2e2)/Abs(bpkx2);

				double bdz1R11 = bdz1*R11, bdz2R12 = bdz2*R12, bdz1R21 = bdz1*R21, bdz2R22 = bdz2*R22;
				double R11pz1 = R11+z1, R12pz2 = R12+z2, R21pz1 = R21+z1, R22pz2 = R22+z2;

				if(R11pz1 < AbsRandR11) R11pz1 = 0.5*(x1e2 + bpkx1e2)/Abs(z1);
				if(R12pz2 < AbsRandR12) R12pz2 = 0.5*(x1e2 + bpkx1e2)/Abs(z2);
				if(R21pz1 < AbsRandR21) R21pz1 = 0.5*(x2e2 + bpkx2e2)/Abs(z1);
				if(R22pz2 < AbsRandR22) R22pz2 = 0.5*(x2e2 + bpkx2e2)/Abs(z2);

				double bkpx1pke2x1dsqrtke2p1 = bkpx1pke2x1/sqrtke2p1;
				double R11_p_bkpx1pke2x1dsqrtke2p1 = R11 + bkpx1pke2x1dsqrtke2p1;
				double R12_p_bkpx1pke2x1dsqrtke2p1 = R12 + bkpx1pke2x1dsqrtke2p1;
				double bkpx2pke2x2dsqrtke2p1 = bkpx2pke2x2/sqrtke2p1;
				double R21_p_bkpx2pke2x2dsqrtke2p1 = R21 + bkpx2pke2x2dsqrtke2p1;
				double R22_p_bkpx2pke2x2dsqrtke2p1 = R22 + bkpx2pke2x2dsqrtke2p1;

				if(R11_p_bkpx1pke2x1dsqrtke2p1 < AbsRandR11) R11_p_bkpx1pke2x1dsqrtke2p1 = 0.5*(be2 + z1e2)/(Abs(x1)*sqrtke2p1);
				if(R12_p_bkpx1pke2x1dsqrtke2p1 < AbsRandR12) R12_p_bkpx1pke2x1dsqrtke2p1 = 0.5*(be2 + z2e2)/(Abs(x1)*sqrtke2p1);
				if(R21_p_bkpx2pke2x2dsqrtke2p1 < AbsRandR21) R21_p_bkpx2pke2x2dsqrtke2p1 = 0.5*(be2 + z1e2)/(Abs(x2)*sqrtke2p1);
				if(R22_p_bkpx2pke2x2dsqrtke2p1 < AbsRandR22) R22_p_bkpx2pke2x2dsqrtke2p1 = 0.5*(be2 + z2e2)/(Abs(x2)*sqrtke2p1);

				double FlpRep1ForSumAtans1 = 0., FlpRep1z1ForSumAtansA1 = 0., FlpRep1z2ForSumAtansA1 = 0.;

				four_be2ke2 = 4.*be2*ke2; four_be2be2ke2 = be2*four_be2ke2;

				be2mke2z2e2 = be2-ke2z2e2; be2pke2z2e2 = be2+ke2z2e2;
				be2mke2z2e2e2 = be2mke2z2e2*be2mke2z2e2; be2pke2z2e2e2 = be2pke2z2e2*be2pke2z2e2;
				DFlipRepSumAtans1 = (be2+ke2p1*z2e2)*(four_be2ke2*(be2+ke2z2e2)-be2mke2z2e2e2);
				BufDen = four_be2be2ke2-ke2p1*be2mke2z2e2e2;

				if((DFlipRepSumAtans1 >= 0.) && BufDen!=0.)
				{
					Buf1Num = bk*be2pke2z2e2e2;
					Buf2Num = be2mke2z2e2*sqrt(DFlipRepSumAtans1);
					xFlp1 = (Buf1Num - Buf2Num)/BufDen;
					xFlp2 = (Buf1Num + Buf2Num)/BufDen;

					xFlp = xFlp1;
					if((x1<x2)? ((xFlp>x1) && (xFlp<x2)) : ((xFlp<x1) && (xFlp>x2)))
					{
						xFlpe2 = xFlp*xFlp; kxFlp = k*xFlp;
						kxFlppb = kxFlp+b; kxFlpmb = kxFlp-b;
						kxFlppbe2 = kxFlppb*kxFlppb;
						SqRoot = sqrt(xFlpe2+kxFlppbe2+z2e2);
						if(Sign((xFlpe2+z2e2)*(-be2mke2z2e2) + (-be2+ke2*xFlpe2)*be2pke2z2e2) == Sign(-kxFlpmb)) // RootIsReal?
						{
							double DenomDerivSign = Sign(-2.*xFlp*be2mke2z2e2 + kxFlpmb*be2pke2z2e2*(k+(bk+ke2p1*xFlp)/SqRoot) + k*be2pke2z2e2*(kxFlppb + SqRoot));
							double NumSign = Sign((2.*bk*z2e2*(xFlpe2+z2e2) + (b*xFlp+kz2e2)*be2pke2z2e2*(kxFlppb + SqRoot))/z2);
							double Buf = DenomDerivSign*NumSign*Sign(x2mx1);

							FlpRep1ForSumAtans1 += Buf;
							FlpRep1z2ForSumAtansA1 -= Buf;
						}
					}

					xFlp = xFlp2;
					if((x1<x2)? ((xFlp>x1) && (xFlp<x2)) : ((xFlp<x1) && (xFlp>x2)))
					{
						xFlpe2 = xFlp*xFlp; kxFlp = k*xFlp;
						kxFlppb = kxFlp+b; kxFlpmb = kxFlp-b;
						kxFlppbe2 = kxFlppb*kxFlppb;
						SqRoot = sqrt(xFlpe2+kxFlppbe2+z2e2);
						if(Sign((xFlpe2+z2e2)*(-be2mke2z2e2) + (-be2+ke2*xFlpe2)*be2pke2z2e2) == Sign(-kxFlpmb))
						{
							double DenomDerivSign = Sign(-2.*xFlp*be2mke2z2e2 + kxFlpmb*be2pke2z2e2*(k+(bk+ke2p1*xFlp)/SqRoot) + k*be2pke2z2e2*(kxFlppb + SqRoot));
							double NumSign = Sign((2.*bk*z2e2*(xFlpe2+z2e2) + (b*xFlp+kz2e2)*be2pke2z2e2*(kxFlppb + SqRoot))/z2);
							double Buf = DenomDerivSign*NumSign*Sign(x2mx1);

							FlpRep1ForSumAtans1 += Buf;
							FlpRep1z2ForSumAtansA1 -= Buf;
						}
					}
				}

				be2mke2z1e2 = be2-ke2z1e2; be2pke2z1e2 = be2+ke2z1e2;
				be2mke2z1e2e2 = be2mke2z1e2*be2mke2z1e2; be2pke2z1e2e2 = be2pke2z1e2*be2pke2z1e2;
				DFlipRepSumAtans1 = (be2+ke2p1*z1e2)*(four_be2ke2*(be2+ke2z1e2)-be2mke2z1e2e2);
				BufDen = four_be2be2ke2-ke2p1*be2mke2z1e2e2;

				if((DFlipRepSumAtans1 >= 0.) && BufDen!=0.)
				{
					Buf1Num = bk*be2pke2z1e2e2;
					Buf2Num = be2mke2z1e2*sqrt(DFlipRepSumAtans1);
					xFlp1 = (Buf1Num - Buf2Num)/BufDen;
					xFlp2 = (Buf1Num + Buf2Num)/BufDen;

					xFlp = xFlp1;
					if((x1<x2)? ((xFlp>x1) && (xFlp<x2)) : ((xFlp<x1) && (xFlp>x2)))
					{
						xFlpe2 = xFlp*xFlp; kxFlp = k*xFlp;
						kxFlppb = kxFlp+b; kxFlpmb = kxFlp-b;
						kxFlppbe2 = kxFlppb*kxFlppb;
						SqRoot = sqrt(xFlpe2+kxFlppbe2+z1e2);
						if(Sign((xFlpe2+z1e2)*(-be2mke2z1e2) + (-be2+ke2*xFlpe2)*be2pke2z1e2) == Sign(-kxFlpmb))
						{
							double DenomDerivSign = Sign(-2.*xFlp*be2mke2z1e2 + kxFlpmb*be2pke2z1e2*(k+(bk+ke2p1*xFlp)/SqRoot) + k*be2pke2z1e2*(kxFlppb + SqRoot));
							double NumSign = Sign((2.*bk*z1e2*(xFlpe2+z1e2) + (b*xFlp+kz1e2)*be2pke2z1e2*(kxFlppb + SqRoot))/z1);
							double Buf = DenomDerivSign*NumSign*Sign(x2mx1);

							FlpRep1ForSumAtans1 -= Buf;
							FlpRep1z1ForSumAtansA1 += Buf;
						}
					}

					xFlp = xFlp2;
					if((x1<x2)? ((xFlp>x1) && (xFlp<x2)) : ((xFlp<x1) && (xFlp>x2)))
					{
						xFlpe2 = xFlp*xFlp; kxFlp = k*xFlp;
						kxFlppb = kxFlp+b; kxFlpmb = kxFlp-b;
						kxFlppbe2 = kxFlppb*kxFlppb;
						SqRoot = sqrt(xFlpe2+kxFlppbe2+z1e2);
						if(Sign((xFlpe2+z1e2)*(-be2mke2z1e2) + (-be2+ke2*xFlpe2)*be2pke2z1e2) == Sign(-kxFlpmb))
						{
							double DenomDerivSign = Sign(-2.*xFlp*be2mke2z1e2 + kxFlpmb*be2pke2z1e2*(k+(bk+ke2p1*xFlp)/SqRoot) + k*be2pke2z1e2*(kxFlppb + SqRoot));
							double NumSign = Sign((2.*bk*z1e2*(xFlpe2+z1e2) + (b*xFlp+kz1e2)*be2pke2z1e2*(kxFlppb + SqRoot))/z1);
							double Buf = DenomDerivSign*NumSign*Sign(x2mx1);

							FlpRep1ForSumAtans1 -= Buf;
							FlpRep1z1ForSumAtansA1 += Buf;
						}
					}
				}

				double mbkdke2p1 = -bk/ke2p1;
				double FlpRep2ForSumAtans1 = (1./ke2p1)*Sign(b)*(Sign(z2)-Sign(z1))*(Step(mbkdke2p1-x1)*Step(x2-mbkdke2p1)*Step(x2mx1) - Step(x1-mbkdke2p1)*Step(mbkdke2p1-x2)*Step(-x2mx1));
				double FlpRep3ForSumAtans1 = (Step(-x1)*Step(x2)*Step(x2mx1) - Step(x1)*Step(-x2)*Step(-x2mx1))*Step(-z1)*Step(z2)*((-2.- Sign(b)*(Sign(z2)-Sign(z1)))*(Step(-y1)*Step(y2)*Step(y2my1) + Step(y1)*Step(-y2)*Step(-y2my1)) - 4.*Step((y1<y2)? y1 : y2));

				double PiMult1=0., PiMult2=0., PiMult3=0., PiMult4=0.;

				if(A_CompNeeded)
				{
					SumLogs4A = log(R12pz2/R11pz1);
					SumLogs5A = log(R21pz1/R22pz2);

					SumLogs6A = log(R21_p_bkpx2pke2x2dsqrtke2p1/R11_p_bkpx1pke2x1dsqrtke2p1);
					SumLogs7A = log(R12_p_bkpx1pke2x1dsqrtke2p1/R22_p_bkpx2pke2x2dsqrtke2p1);

					SumLogs1 = SumLogs4A + SumLogs5A;
					SumLogs3 = -SumLogs6A - SumLogs7A;
				}
				else if(B_orH_CompNeeded)
				{
					SumLogs1 = log((R21pz1*R12pz2)/(R11pz1*R22pz2));
					SumLogs3 = log(R11_p_bkpx1pke2x1dsqrtke2p1*R22_p_bkpx2pke2x2dsqrtke2p1/(R12_p_bkpx1pke2x1dsqrtke2p1*R21_p_bkpx2pke2x2dsqrtke2p1));
				}

				double Arg1ForSumAtans1 = -(ke2z1e2pbe2*(bx1 + kz1e2)*R11pbpkx1 + kz1e2*twob*x1e2pz1e2);
				double Arg2ForSumAtans1 = (ke2z1e2pbe2*kx1mb*R11pbpkx1 + ke2z1e2mbe2*x1e2pz1e2)*z1;
				double Arg3ForSumAtans1 = ke2z1e2pbe2*(bx2 + kz1e2)*R21pbpkx2 + kz1e2*twob*x2e2pz1e2;
				double Arg4ForSumAtans1 = (ke2z1e2pbe2*kx2mb*R21pbpkx2 + ke2z1e2mbe2*x2e2pz1e2)*z1;
				double Arg5ForSumAtans1 = ke2z2e2pbe2*(bx1 + kz2e2)*R12pbpkx1 + kz2e2*twob*x1e2pz2e2;
				double Arg6ForSumAtans1 = (ke2z2e2pbe2*kx1mb*R12pbpkx1 + ke2z2e2mbe2*x1e2pz2e2)*z2;
				double Arg7ForSumAtans1 = -(ke2z2e2pbe2*(bx2 + kz2e2)*R22pbpkx2 + kz2e2*twob*x2e2pz2e2);
				double Arg8ForSumAtans1 = (ke2z2e2pbe2*kx2mb*R22pbpkx2 + ke2z2e2mbe2*x2e2pz2e2)*z2;

				if(B_orH_CompNeeded)
				{
					double BufTransAtans1 = TransAtans(Arg1ForSumAtans1/Arg2ForSumAtans1, Arg3ForSumAtans1/Arg4ForSumAtans1, PiMult1);
					double BufTransAtans2 = TransAtans(Arg5ForSumAtans1/Arg6ForSumAtans1, Arg7ForSumAtans1/Arg8ForSumAtans1, PiMult2);
					double CurArgSumAtans1 = TransAtans(BufTransAtans1, BufTransAtans2, PiMult3);

					ArgSumAtans1 = TransAtans(ArgSumAtans1, CurArgSumAtans1, PiMult4);
					PiMultSumAtans1 += PiMult1+PiMult2+PiMult3+PiMult4 + FlpRep1ForSumAtans1;

					double SumAtans2 = atan(TransAtans(TransAtans(-bdz1R11/bkpx1pke2x1, bdz2R12/bkpx1pke2x1, PiMult1), TransAtans(bdz1R21/bkpx2pke2x2, -bdz2R22/bkpx2pke2x2, PiMult2), PiMult3));
					SumAtans2 += (PiMult1+PiMult2+PiMult3)*PI;
					double PhCorrSumAtans2 = PhCorrForArcTanTwo(bkpx1pke2x1, -bdz1R11) + PhCorrForArcTanTwo(bkpx1pke2x1, bdz2R12) + PhCorrForArcTanTwo(bkpx2pke2x2, bdz1R21) + PhCorrForArcTanTwo(bkpx2pke2x2, -bdz2R22);
					double SumAtans3 = atan(TransAtans(TransAtans(bkpx1pke2x1/bdz1R11, -bkpx1pke2x1/bdz2R12, PiMult1), TransAtans(-bkpx2pke2x2/bdz1R21, bkpx2pke2x2/bdz2R22, PiMult2), PiMult3));
					SumAtans3 += (PiMult1+PiMult2+PiMult3)*PI;

					ArgSumLogs2 *= R11pbpkx1*R22pbpkx2/(R12pbpkx1*R21pbpkx2);
					ArgSumLogs4 *= x1e2pz2e2*x2e2pz1e2/(x1e2pz1e2*x2e2pz2e2);

					S11 += SumAtans2/ke2p1 + k*SumLogs1/ke2p1 + PI*(FlpRep2ForSumAtans1 + FlpRep3ForSumAtans1);
					S12 += (k*SumAtans3 - SumLogs1)/ke2p1;
					S13 -= k*SumLogs3/sqrtke2p1;
					S22 += (-(SumAtans2 + PhCorrSumAtans2) - k*SumLogs1)/ke2p1;
					S23 += SumLogs3/sqrtke2p1;
				}
				if(A_CompNeeded)
				{
					double PiMult1=0., PiMult2=0.;
					double CurArgSumAtans3A = TransAtans(-Arg1ForSumAtans1/Arg2ForSumAtans1, -Arg3ForSumAtans1/Arg4ForSumAtans1, PiMult1);
					ArgSumAtans3A = (ArgSumAtans3A==0.)? CurArgSumAtans3A : TransAtans(ArgSumAtans3A, CurArgSumAtans3A, PiMult2);
					PiMultSumAtans3A += PiMult1 + PiMult2 + FlpRep1z1ForSumAtansA1;

					PiMult1=0., PiMult2=0.;
					double CurArgSumAtans4A = TransAtans(-Arg5ForSumAtans1/Arg6ForSumAtans1, -Arg7ForSumAtans1/Arg8ForSumAtans1, PiMult1);
					ArgSumAtans4A = (ArgSumAtans4A==0.)? CurArgSumAtans4A : TransAtans(ArgSumAtans4A, CurArgSumAtans4A, PiMult2);
					PiMultSumAtans4A += PiMult1 + PiMult2 + FlpRep1z2ForSumAtansA1;

					double SumLogs1A = B_orH_CompNeeded? SumLogs3 : log(R11_p_bkpx1pke2x1dsqrtke2p1*R22_p_bkpx2pke2x2dsqrtke2p1/(R12_p_bkpx1pke2x1dsqrtke2p1*R21_p_bkpx2pke2x2dsqrtke2p1));

					double SumLogs2A = log(R11pbpkx1/R12pbpkx1);
					double SumLogs3A = log(R22pbpkx2/R21pbpkx2);

					AS12 += b*SumLogs1A/sqrtke2p1 + x1*SumLogs2A + x2*SumLogs3A;

					double FirstArgForSumAtansA = bkpx1pke2x1/bdz1;
					double SecondArgForSumAtansA = -R11;
					double ThirdArgForSumAtansA = bkpx2pke2x2/bdz1;
					double FourthArgForSumAtansA = R21;
					double CurArgSumAtans7A1 = TransAtans(SecondArgForSumAtansA/FirstArgForSumAtansA, FourthArgForSumAtansA/ThirdArgForSumAtansA, PiMult1);
					double CurPhCorrSumAtans7A1 = PhCorrForArcTanTwo(FirstArgForSumAtansA, SecondArgForSumAtansA) + PhCorrForArcTanTwo(ThirdArgForSumAtansA, FourthArgForSumAtansA);
					FirstArgForSumAtansA = bkpx1pke2x1/bdz2;
					SecondArgForSumAtansA = R12;
					ThirdArgForSumAtansA = bkpx2pke2x2/bdz2;
					FourthArgForSumAtansA = -R22;
					double CurArgSumAtans7A2 = TransAtans(SecondArgForSumAtansA/FirstArgForSumAtansA, FourthArgForSumAtansA/ThirdArgForSumAtansA, PiMult2);
					double CurPhCorrSumAtans7A2 = PhCorrForArcTanTwo(FirstArgForSumAtansA, SecondArgForSumAtansA) + PhCorrForArcTanTwo(ThirdArgForSumAtansA, FourthArgForSumAtansA);
					double SumAtans7A = atan(TransAtans(CurArgSumAtans7A1, CurArgSumAtans7A2, PiMult3));
					SumAtans7A += (PiMult1 + PiMult2 + PiMult3)*PI + CurPhCorrSumAtans7A1 + CurPhCorrSumAtans7A2;

					AS13 += (b*SumAtans7A + bkpx1pke2x1*SumLogs4A + bkpx2pke2x2*SumLogs5A)/ke2p1
						  + (z1*SumLogs6A + z2*SumLogs7A)/sqrtke2p1;
				}
			}
		}
		else
		{
			if(MagnCompNeeded) 
				if(y1*y2 <= 0.)
				{
					short LocInside = ((y2>y1)? (x1>=0) : (x1<=0));
					Y_In_Count += LocInside? 1 : 0;
					Y_Out_Count += (!LocInside)? 1 : 0;

					OutsideGateY = 0;
				}
		}

		if(abs_y2my1*Max_k > abs_x2mx1)
		{
			if(A_CompNeeded)
			{
				double k1 = (x2-x1)/(y2-y1), b1 = x1 - k1*y1;  // If b1 is zero, we get error !
				if(b1==0.) b1 = AbsRandY;

				double b1k1 = b1*k1, k1e2p1 = k1*k1+1;
				if(k1e2p1==0.) k1e2p1 = RelRandMagn;

				double sqrtk1e2p1 = sqrt(k1e2p1);
				double b1k1py1pk1e2y1 = b1k1+k1e2p1*y1, b1k1py2pk1e2y2 = b1k1+k1e2p1*y2;  // If this is zero, we get error !
				double b1pk1y1 = b1+k1*y1, b1pk1y2 = b1+k1*y2;
				double b1pk1y1e2 = b1pk1y1*b1pk1y1, b1pk1y2e2 = b1pk1y2*b1pk1y2;
				double RY11 = radCR.DoublePlus(sqrt(y1e2 + b1pk1y1e2 + z1e2)), RY12 = radCR.DoublePlus(sqrt(y1e2 + b1pk1y1e2 + z2e2)), RY21 = radCR.DoublePlus(sqrt(y2e2 + b1pk1y2e2 + z1e2)), RY22 = radCR.DoublePlus(sqrt(y2e2 + b1pk1y2e2 + z2e2));
				double RY11pz1 = RY11+z1, RY12pz2 = RY12+z2, RY21pz1 = RY21+z1, RY22pz2 = RY22+z2;

				double AbsRandRY11 = 100.*radCR.AbsRandMagnitude(RY11);
				double AbsRandRY12 = 100.*radCR.AbsRandMagnitude(RY12);
				double AbsRandRY21 = 100.*radCR.AbsRandMagnitude(RY21);
				double AbsRandRY22 = 100.*radCR.AbsRandMagnitude(RY22);
				
				if(RY11pz1 < AbsRandRY11) RY11pz1 = 0.5*(y1e2 + b1pk1y1e2)/Abs(z1);
				if(RY12pz2 < AbsRandRY12) RY12pz2 = 0.5*(y1e2 + b1pk1y1e2)/Abs(z2);
				if(RY21pz1 < AbsRandRY21) RY21pz1 = 0.5*(y2e2 + b1pk1y2e2)/Abs(z1);
				if(RY22pz2 < AbsRandRY22) RY22pz2 = 0.5*(y2e2 + b1pk1y2e2)/Abs(z2);

				double b1k1py1pk1e2y1dsqrtk1e2p1 = b1k1py1pk1e2y1/sqrtk1e2p1;
				double RY11_p_b1k1py1pk1e2y1dsqrtk1e2p1 = RY11 + b1k1py1pk1e2y1dsqrtk1e2p1;
				double RY12_p_b1k1py1pk1e2y1dsqrtk1e2p1 = RY12 + b1k1py1pk1e2y1dsqrtk1e2p1;
				double b1k1py2pk1e2y2dsqrtk1e2p1 = b1k1py2pk1e2y2/sqrtk1e2p1;
				double RY21_p_b1k1py2pk1e2y2dsqrtk1e2p1 = RY21 + b1k1py2pk1e2y2dsqrtk1e2p1;
				double RY22_p_b1k1py2pk1e2y2dsqrtk1e2p1 = RY22 + b1k1py2pk1e2y2dsqrtk1e2p1;

				if(RY11_p_b1k1py1pk1e2y1dsqrtk1e2p1 < AbsRandRY11) RY11_p_b1k1py1pk1e2y1dsqrtk1e2p1 = 0.5*(b1*b1 + z1e2)/(Abs(y1)*sqrtk1e2p1);
				if(RY12_p_b1k1py1pk1e2y1dsqrtk1e2p1 < AbsRandRY12) RY12_p_b1k1py1pk1e2y1dsqrtk1e2p1 = 0.5*(b1*b1 + z2e2)/(Abs(y1)*sqrtk1e2p1);
				if(RY21_p_b1k1py2pk1e2y2dsqrtk1e2p1 < AbsRandRY21) RY21_p_b1k1py2pk1e2y2dsqrtk1e2p1 = 0.5*(b1*b1 + z1e2)/(Abs(y2)*sqrtk1e2p1);
				if(RY22_p_b1k1py2pk1e2y2dsqrtk1e2p1 < AbsRandRY22) RY22_p_b1k1py2pk1e2y2dsqrtk1e2p1 = 0.5*(b1*b1 + z2e2)/(Abs(y2)*sqrtk1e2p1);

				double b1dz1 = b1/z1, b1dz2 = b1/z2;
				double PiMult1=0., PiMult2=0., PiMult3=0.;

				double FirstArgForSumAtansA = b1k1py1pk1e2y1/b1dz1;
				double SecondArgForSumAtansA = RY11;
				double ThirdArgForSumAtansA = b1k1py2pk1e2y2/b1dz1;
				double FourthArgForSumAtansA = -RY21;
				double CurArgSumAtans10A1 = TransAtans(SecondArgForSumAtansA/FirstArgForSumAtansA, FourthArgForSumAtansA/ThirdArgForSumAtansA, PiMult1);
				double CurPhCorrSumAtans10A1 = PhCorrForArcTanTwo(FirstArgForSumAtansA, SecondArgForSumAtansA) + PhCorrForArcTanTwo(ThirdArgForSumAtansA, FourthArgForSumAtansA);
				FirstArgForSumAtansA = b1k1py1pk1e2y1/b1dz2;
				SecondArgForSumAtansA = -RY12;
				ThirdArgForSumAtansA = b1k1py2pk1e2y2/b1dz2;
				FourthArgForSumAtansA = RY22;
				double CurArgSumAtans10A2 = TransAtans(SecondArgForSumAtansA/FirstArgForSumAtansA, FourthArgForSumAtansA/ThirdArgForSumAtansA, PiMult2);
				double CurPhCorrSumAtans10A2 = PhCorrForArcTanTwo(FirstArgForSumAtansA, SecondArgForSumAtansA) + PhCorrForArcTanTwo(ThirdArgForSumAtansA, FourthArgForSumAtansA);
				double SumAtans10A = atan(TransAtans(CurArgSumAtans10A1, CurArgSumAtans10A2, PiMult3));
				SumAtans10A += (PiMult1 + PiMult2 + PiMult3)*PI + CurPhCorrSumAtans10A1 + CurPhCorrSumAtans10A2;

				double SumLogs8A = log((RY11pz1)/(RY12pz2));
				double SumLogs9A = log((RY22pz2)/(RY21pz1));
				double SumLogs10A = log(RY11_p_b1k1py1pk1e2y1dsqrtk1e2p1/RY21_p_b1k1py2pk1e2y2dsqrtk1e2p1);
				double SumLogs11A = log(RY22_p_b1k1py2pk1e2y2dsqrtk1e2p1/RY12_p_b1k1py1pk1e2y1dsqrtk1e2p1);

				AS23 += (b1*SumAtans10A + b1k1py1pk1e2y1*SumLogs8A + b1k1py2pk1e2y2*SumLogs9A)/k1e2p1
					  + (z1*SumLogs10A + z2*SumLogs11A)/sqrtk1e2p1;
			}
		}
		x1 = x2; y1 = y2;
		x1e2 = x2e2; y1e2 = y2e2;
	}
	if(FieldCompNeeded)
	{
		if(B_orH_CompNeeded)
		{
			double SumAtans1 = atan(ArgSumAtans1) + PiMultSumAtans1*PI;
			S11 += SumAtans1;
			S13 += log(ArgSumLogs2) + 0.5*log(ArgSumLogs4);
			S33 -= SumAtans1;
		}
		if(A_CompNeeded)
		{
			AS12 += z1*(atan(ArgSumAtans3A) + PiMultSumAtans3A*PI) 
				  + z2*(atan(ArgSumAtans4A) + PiMultSumAtans4A*PI);
		}
	}

	int X_In = X_In_Count - X_Out_Count;
	int Y_In = X_In_Count - X_Out_Count;
	short InsideBlock = InsideZ? (CheckIfPosEven(X_In) && CheckIfPosEven(Y_In) && (!OutsideGateX) && (!OutsideGateY)) : 0;

	MagnCompNeeded = MagnCompNeeded && InsideBlock; // This is final

	if(MagnCompNeeded) FieldPtr->M += Magn;
	if(FieldCompNeeded)
	{
		double& mx = Magn.y;
		double& my = Magn.z;
		double& mz = Magn.x;

		if(FieldPtr->FieldKey.PreRelax_)
		{
			TVector3d Str0(S33, S13, S23);
			TVector3d Str1(S13, S11, S12);
			TVector3d Str2(S23, S12, S22);

			FieldPtr->B = (-ConstForH)*Str0; 
			FieldPtr->H = (-ConstForH)*Str1; 
			FieldPtr->A = (-ConstForH)*Str2; 
			return;
		}
		if(B_orH_CompNeeded)
		{
			TVector3d BufH(-ConstForH*(S13*mx+S23*my+S33*mz),
						   -ConstForH*(S11*mx+S12*my+S13*mz),
						   -ConstForH*(S12*mx+S22*my+S23*mz));

			if(FieldPtr->FieldKey.H_) FieldPtr->H += BufH;
			if(FieldPtr->FieldKey.B_)
			{
				FieldPtr->B += BufH;
				if(InsideBlock) FieldPtr->B += Magn;
			}
		}
		if(FieldPtr->FieldKey.A_)
		{
			TVector3d BufA;

			double& ax = BufA.y;
			double& ay = BufA.z;
			double& az = BufA.x;
			
			ax = ConstForH*(-AS12*my-AS13*mz);
			ay = ConstForH*(AS12*mx+AS23*mz);
			az = ConstForH*(AS13*mx-AS23*my);

			FieldPtr->A += BufA;
		}
	}
}

//-------------------------------------------------------------------------

// radTExtrPolygon::SubdivideItself REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

int radTExtrPolygon::ConvertToPolyhedron(radThg& In_hg, radTApplication* radPtr, char PutNewStuffIntoGenCont)
{// This does not handle internal faces after cut,
 // so be careful applying this to Extr. Polygons obtained after subdivision !
	radTSend Send;

	radTPolygon* BasePgnPtr = (radTPolygon*)(BasePolygonHandle.rep);
	int AmOfEdgePoInBase = BasePgnPtr->AmOfEdgePoints;
	radTVect2dVect& BasePgnEdgePointsVector = BasePgnPtr->EdgePointsVector;

	int AmOfVertexPoints = 2*AmOfEdgePoInBase;

	std::vector<TVector3d> vArrayOfPoints(AmOfVertexPoints);
	TVector3d* ArrayOfPoints = vArrayOfPoints.data();
	TVector3d* ArrayOfPointsTravers1 = ArrayOfPoints;
	TVector3d* ArrayOfPointsTravers2 = &(ArrayOfPoints[AmOfEdgePoInBase]);

	int AmOfFaces = AmOfEdgePoInBase+2;

	// RAII: Use std::vector for all allocations
	std::vector<int*> vArrayOfFaces(AmOfFaces);
	int** ArrayOfFaces = vArrayOfFaces.data();

	std::vector<int> vFacesIndexes(AmOfEdgePoInBase*7+2);
	int* FacesIndexes = vFacesIndexes.data();

	int* BaseFace1 = &(FacesIndexes[0]);
	int* BaseFace2 = &(FacesIndexes[AmOfEdgePoInBase]);

	int** ArrayOfFacesTravers = ArrayOfFaces;
	*(ArrayOfFacesTravers++) = BaseFace1;
	*(ArrayOfFacesTravers++) = BaseFace2;

	int* ArrayOfLengths = &(FacesIndexes[AmOfEdgePoInBase*6]);
	int* ArrayOfLengthsTravers = ArrayOfLengths;
	*(ArrayOfLengthsTravers++) = AmOfEdgePoInBase;
	*(ArrayOfLengthsTravers++) = AmOfEdgePoInBase;

	TVector2d OldBaseFirstEdgePoi = ((radTPolygon*)(BasePolygonHandle.rep))->EdgePointsVector[0]; //OC160406

	int AmOfEdgePoInBase_mi_1 = AmOfEdgePoInBase - 1;
	for(int k=0; k<AmOfEdgePoInBase; k++)
	{
		int kp1 = k+1, kp2 = k+2;
		*(BaseFace1++) = kp1;
		*(BaseFace2++) = AmOfEdgePoInBase+kp1;
		int* CurrentMantleFace = &(FacesIndexes[AmOfVertexPoints + k*4]);
		*(ArrayOfFacesTravers++) = CurrentMantleFace;
		*(CurrentMantleFace++) = kp1;
		if(k==AmOfEdgePoInBase_mi_1)
		{
			*(CurrentMantleFace++) = 1;
			*(CurrentMantleFace++) = AmOfEdgePoInBase+1;
		}
		else
		{
			*(CurrentMantleFace++) = kp2;
			*(CurrentMantleFace++) = AmOfEdgePoInBase+kp2;
		}
		*CurrentMantleFace = AmOfEdgePoInBase+kp1;
		*(ArrayOfLengthsTravers++) = 4;

		TVector2d& CurBasePo = BasePgnEdgePointsVector[k];
		ArrayOfPointsTravers1->x = FirstPoint.x; ArrayOfPointsTravers2->x = FirstPoint.x + Thickness; 

		//ArrayOfPointsTravers1->y = ArrayOfPointsTravers2->y = CurBasePo.x;
		//ArrayOfPointsTravers1->z = ArrayOfPointsTravers2->z = CurBasePo.y;
		ArrayOfPointsTravers1->y = ArrayOfPointsTravers2->y = FirstPoint.y + (CurBasePo.x - OldBaseFirstEdgePoi.x); //OC160406
		ArrayOfPointsTravers1->z = ArrayOfPointsTravers2->z = FirstPoint.z + (CurBasePo.y - OldBaseFirstEdgePoi.y);

		ArrayOfPointsTravers1++; ArrayOfPointsTravers2++; 
	}

	if(ConsiderOnlyWithTrans)
	{
		radTrans ResTransf;
		short SomethingFound = 0;
		FindInnerTransfWithMultOne(ResTransf, SomethingFound);
		if(SomethingFound) 
		{
			for(int i=0; i<AmOfVertexPoints; i++)
			{
				ArrayOfPoints[i] = ResTransf.TrPoint(ArrayOfPoints[i]);
			}
		}
	}

	radTPolyhedron* PolyhedronPtr = new radTPolyhedron(ArrayOfPoints, AmOfVertexPoints, ArrayOfFaces, ArrayOfLengths, AmOfFaces, Magn);
	if(PolyhedronPtr == 0) return 0;
	PolyhedronPtr->MaterHandle = MaterHandle;
	PolyhedronPtr->IsGroupMember = IsGroupMember;

	PolyhedronPtr->g3dListOfTransform = g3dListOfTransform;
	if(ConsiderOnlyWithTrans) PolyhedronPtr->EraseInnerTransform();
	PolyhedronPtr->ConsiderOnlyWithTrans = 0;

	PolyhedronPtr->CentrPoint = CentrPoint; // For full compatibility

	// HandleAuxCompData / MessageChar copy REMOVED (Phase C, 2026-04-16)

	radThg NewHandle(PolyhedronPtr);
	In_hg = NewHandle;

	// RAII: vArrayOfPoints, vArrayOfFaces, vFacesIndexes cleaned up automatically
	return 1;
}

//-------------------------------------------------------------------------

// radTExtrPolygon::FindLowestAndUppestVertices REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

void radTExtrPolygon::VerticesInLocFrame(radTVectorOfVector3d& OutVect, bool EnsureUnique)
{
	radTPolygon* BasePgnPtr = (radTPolygon*)(BasePolygonHandle.rep);
	int AmOfEdgePoInBase = BasePgnPtr->AmOfEdgePoints;

	radTVect2dVect& BasePgnEdgePointsVector = BasePgnPtr->EdgePointsVector;

	int AmOfEdgePoInBase_mi_1 = AmOfEdgePoInBase - 1;
	for(int k=0; k<AmOfEdgePoInBase; k++)
	{
		TVector2d& CurBasePo = BasePgnEdgePointsVector[k];
		TVector3d P1(FirstPoint.x, CurBasePo.x, CurBasePo.y);
		TVector3d P2(FirstPoint.x + Thickness, CurBasePo.x, CurBasePo.y);

		OutVect.push_back(P1);
		OutVect.push_back(P2);
	}
}

//-------------------------------------------------------------------------

