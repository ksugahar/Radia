/*-------------------------------------------------------------------------
*
* File name:      radplnr2.cpp
*
* Project:        RADIA
*
* Description:    Auxiliary 2D objects
*
* Author(s):      Oleg Chubar
*
* First release:  1997
*
* Copyright (C):  1997 by European Synchrotron Radiation Facility, France
*
-------------------------------------------------------------------------*/

#include "rad_planar_2d.h"
#include "rad_application.h"
#include "rad_poly_analytical.h"
#include "rad_constants.h"  // Unified mathematical/physical constants

//-------------------------------------------------------------------------

extern radTConvergRepair& radCR;
extern radTYield radYield;

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

void radTPolygon::B_comp(radTField* FieldPtr)
{
// Orientation: The Polygon normal parallel to vertical ort !!!
// NOTE: This function uses the analytical formula from radpoly_analytical.cpp
//       for improved performance and simplicity.
// IMPORTANT: This function computes field in LOCAL coordinates (polygon is in XY plane).
//            The caller (B_comp_frM) is responsible for transforming to global coordinates.

	const double PI = RadConst::PI;
	const double ConstForH = RadConst::INV_FOUR_PI;

	// Check for multitasking
	if(radYield.Check()==0) return;

	// Get observation point
	TVector3d& ObsPo = FieldPtr->P;

	// Check which field components are needed
	short A_CompNeeded = FieldPtr->FieldKey.A_;
	short B_orH_CompNeeded = FieldPtr->FieldKey.B_ || FieldPtr->FieldKey.H_ || FieldPtr->FieldKey.PreRelax_;
	short M_CompNeeded = FieldPtr->FieldKey.M_;

	// For M field, we only need to determine PointIsInsideFrame
	// The full field computation is not needed, but we still need to
	// compute z to determine if point is inside the polyhedron
	if(!A_CompNeeded && !B_orH_CompNeeded && !M_CompNeeded) return;

	// Handle singularity: if observation point is on polygon plane
	double z = CoordZ - ObsPo.z;
	TVector3d ObsPoOriginal = ObsPo;  // Save original
	if(z == 0.)
	{
		// Shift observation point slightly
		double AbsRandZ = radCR.AbsRandMagnitude(CoordZ);
		if(AbsRandZ == 0.) AbsRandZ = 1.e-15;
		z = AbsRandZ;
		ObsPo.z -= AbsRandZ;
	}

	// ========================================================================
	// Use analytical formula for field calculation (in LOCAL coordinates)
	// ========================================================================

	// Local coordinate system: polygon is in XY plane at z=CoordZ
	TVector3d AA(1, 0, 0);  // Local X-axis
	TVector3d BB(0, 1, 0);  // Local Y-axis
	TVector3d CC(0, 0, 1);  // Normal (Z-axis)
	TVector3d YY(0, 0, CoordZ);  // Reference point on polygon plane

	// Prepare observation point in single-element vector
	std::vector<TVector3d> obs_points(1, ObsPo);
	std::vector<TVector3d> field_result(1, TVector3d(0, 0, 0));

	// Magnetic charge density
	// In PreRelax mode, use unit magnetization (Mz=1) to compute interaction matrix coefficients
	// In normal mode, use actual magnetization Magn.z (already in local coordinates where z = normal)
	double W;
	if(FieldPtr->FieldKey.PreRelax_)
	{
		W = ConstForH * 1.0;  // Unit magnetization in normal direction
	}
	else
	{
		W = ConstForH * Magn.z;  // Actual magnetization
	}

	// Call analytical formula
	RadAnalyticalFieldFromPolygonCharge(
		AA, BB, CC, YY,
		EdgePointsVector,  // Polygon vertices in 2D
		obs_points,
		field_result,
		W,
		1,  // Element index (for error reporting)
		AmOfEdgePoints
	);

	// Extract result
	TVector3d& H_field = field_result[0];

	// ========================================================================
	// Apply results to FieldPtr (in LOCAL coordinates)
	// ========================================================================

	// Set PointIsInsideFrame for polyhedron M-field computation
	// The polygon normal points in the positive z direction (local frame)
	// If observation point is below the polygon plane (z < 0), it's on the "inside" side
	// Note: z = CoordZ - ObsPo.z, so z > 0 means ObsPo.z < CoordZ (inside)
	// For polyhedra with outward normals, "inside" is the negative-z side
	FieldPtr->PointIsInsideFrame = (z > 0) ? 1 : 0;

	if(B_orH_CompNeeded)
	{
		if(FieldPtr->FieldKey.PreRelax_)
		{
			// Store interaction matrix coefficients (N_ij tensor)
			// The hexahedra store N_physical directly (H = N * M relationship)
			// For consistency, polygons should also store N_physical (NOT negated)
			// This gives A = I - chi*N for iterative solver, which is stable when N < 0 (demagnetizing)
			TVector3d St0(0., 0., H_field.x);  // No negation - store N_physical directly
			TVector3d St1(0., 0., H_field.y);
			TVector3d St2(0., 0., H_field.z);
			FieldPtr->B += St0;
			FieldPtr->H += St1;
			FieldPtr->A += St2;
		}
		else
		{
			// Normal case: add to H field
			FieldPtr->H += H_field;
		}
	}

	if(A_CompNeeded)
	{
		// Vector potential calculation
		// A = -z * H_z in the direction perpendicular to Magn
		double AS = -z * H_field.z;
		TVector3d BufA(-Magn.y, Magn.x, 0.);
		FieldPtr->A += AS * BufA;
	}

	// Restore original observation point
	ObsPo = ObsPoOriginal;
}

//-------------------------------------------------------------------------

//void radTPolygon::B_comp_frJ(radTField* pField)
//{
//	radTVect2dVect::iterator baseIter = EdgePointsVector.begin();
//
//	for(int i=0; i<AmOfEdgePoints; i++)
//	{
//		++baseIter;
//	}
//}

//-------------------------------------------------------------------------
