/*-------------------------------------------------------------------------
*
* File name:      radg3d.cpp
*
* Project:        RADIA
*
* Description:    Base class for 3D objects - magnetic field sources
*
* Author(s):      Oleg Chubar, Pascal Elleaume
*
* First release:  1997
* 
* Copyright (C):  1997 by European Synchrotron Radiation Facility, France
*
-------------------------------------------------------------------------*/

#include "rad_application.h"
#include "rad_geometry_3d.h"
#include "rad_geometry_3d_aux.h"
//#include "rad_transform_def.h"
#include "gmtrans.h"
#include "rad_type_cast.h"

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

extern radTApplication rad;

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

void radTg3d::B_genComp(radTField* FieldPtr)
{

	if(g3dListOfTransform.empty())
	{
		B_comp(FieldPtr);
	}
	else
	{
		NestedFor_B(FieldPtr, g3dListOfTransform.begin());
	}
}

//-------------------------------------------------------------------------

void radTg3d::NestedFor_B(radTField* FieldPtr, const radTlphg::iterator& Iter)
{
	radTrans* TransPtr = (radTrans*)(((*Iter).Handler_g).rep);
	radTlphg::iterator LocalNextIter = Iter;
	LocalNextIter++;

	TVector3d ZeroVect(0.,0.,0.);


	if((*Iter).m == 1)
	{
		radTField BufField = TransPtr->TrField_inv(*FieldPtr);
		BufField.P = TransPtr->TrPoint_inv(FieldPtr->P);

		B_comp_Or_NestedFor(&BufField, LocalNextIter);

		BufField.P = FieldPtr->P;

		*FieldPtr = TransPtr->TrField(BufField);
	}
	else
	{
		radTField BufField(FieldPtr->FieldKey, FieldPtr->CompCriterium, FieldPtr->P, ZeroVect, ZeroVect, ZeroVect, ZeroVect, 0.);

		B_comp_Or_NestedFor(&BufField, LocalNextIter);
		radTField BufField1 = BufField;

		BufField = radTField(FieldPtr->FieldKey, FieldPtr->CompCriterium, TransPtr->TrPoint_inv(BufField.P), ZeroVect, ZeroVect, ZeroVect, ZeroVect, 0.);

		int Mult = (*Iter).m;
		for(int km = 1; km < Mult-1; km++)
		{
			B_comp_Or_NestedFor(&BufField, LocalNextIter);
			BufField = TransPtr->TrField_inv(BufField);
			BufField.P = TransPtr->TrPoint_inv(BufField.P);
		}

		B_comp_Or_NestedFor(&BufField, LocalNextIter);
		radTField BufField2 = BufField;

		for(int km1 = 1; km1 < Mult; km1++)	BufField2 = TransPtr->TrField(BufField2);

		BufField1 += BufField2;
		*FieldPtr += BufField1;
	}
}

//-------------------------------------------------------------------------

// radTg3d::NestedFor_Energy REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::DumpTransApplied REMOVED (Phase B2b, 2026-04-15)

//-------------------------------------------------------------------------

// radTg3d::ActualEnergyForceTorqueComp REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::EnergyForceTorqueComp REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::CheckIfMoreEnrFrcTrqCompNeededAndUpdate REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::ActualEnergyForceTorqueCompWithAdd REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::ProceedNextStepEnergyForceTorqueComp REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::NextStepEnergyForceTorqueComp REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::EnergyForceTorqueCompAutoDestSubd REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::CheckAxesExchangeForSubdInLabFrame REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::TransferSubdivisionStructToLocalFrame REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::FindEllipticCoordOfPoint REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

// radTg3d::EstimateLengthAlongEllipse REMOVED (Phase C, 2026-04-16)

//-------------------------------------------------------------------------

int radTg3d::CreateFromSym(radThg& In_hg, radTApplication* radPtr, char PutNewStuffIntoGenCont)
{
	int MaxMult = 0;
	for(radTlphg::const_iterator iter = g3dListOfTransform.begin(); iter != g3dListOfTransform.end(); ++iter)
		if((*iter).m > MaxMult) MaxMult = (*iter).m;

	if(MaxMult <= 1) 
	//if((MaxMult <= 1) && (g3dListOfTransform.size() <= 1)) //OC061007_BNL
	{
		return DuplicateItself(In_hg, radPtr, PutNewStuffIntoGenCont);
	}
	else
	{
		radTSend Send;
		radTGroup* pGroup = new radTGroup();
		if(pGroup==0) { Send.ErrorMessage("Radia::Error900"); return 0;}
		radThg hgGroup(pGroup);

		radTrans BaseTrans;
		BaseTrans.SetupIdent();
		if(!NestedFor_CreateFromSym(pGroup, radPtr, PutNewStuffIntoGenCont, &BaseTrans, g3dListOfTransform.begin())) return 0;

		if(!pGroup->GroupMapOfHandlers.empty()) 
		{
			pGroup->IsGroupMember = IsGroupMember;
			pGroup->ConsiderOnlyWithTrans = ConsiderOnlyWithTrans;
			// pGroup->MessageChar = MessageChar; REMOVED (Phase C, 2026-04-16)
			In_hg = hgGroup;
		}
	}
	return 1;
}

//-------------------------------------------------------------------------

int radTg3d::NestedFor_CreateFromSym(radTGroup* pGroup, radTApplication* radPtr, char PutNewStuffIntoGenCont, radTrans* BaseTransPtr, const radTlphg::iterator& Iter)
{
	radTrans* TransPtr = (radTrans*)(((*Iter).Handler_g).rep);
	radTlphg::iterator LocalNextIter = Iter;
	LocalNextIter++;

	radTrans LocTotTrans = *BaseTransPtr;

	if((*Iter).m == 1)
	{
		LocTotTrans = Product(LocTotTrans, *TransPtr);
		if(!CreateAndAddToGroupOrNestedFor(pGroup, radPtr, PutNewStuffIntoGenCont, &LocTotTrans, LocalNextIter)) return 0;
	}
	else
	{
		if(!CreateAndAddToGroupOrNestedFor(pGroup, radPtr, PutNewStuffIntoGenCont, &LocTotTrans, LocalNextIter)) return 0;
		int Mult = (*Iter).m;
		for(int km = 1; km < Mult; km++)
		{
			LocTotTrans = Product(LocTotTrans, *TransPtr);
			if(!CreateAndAddToGroupOrNestedFor(pGroup, radPtr, PutNewStuffIntoGenCont, &LocTotTrans, LocalNextIter)) return 0;
		}
	}
	return 1;
}

//-------------------------------------------------------------------------

int radTg3d::CreateAndAddToGroupOrNestedFor(radTGroup* pGroup, radTApplication* radPtr, char PutNewStuffIntoGenCont, radTrans* BaseTransPtr, const radTlphg::iterator& Iter)
{
	if(Iter == g3dListOfTransform.end())
	{
		radThg hgNew;
		if(!DuplicateItself(hgNew, radPtr, PutNewStuffIntoGenCont)) return 0;

		radTg3d* g3dDplPtr = static_cast<radTg3d*>(hgNew.rep);
		g3dDplPtr->EraseAllTransformations();

		double RelTol = 1.E-12;		
		if(!BaseTransPtr->IsIdent(RelTol))
		{
			radTSend Send;
			radTrans* pNewTrans = new radTrans(*BaseTransPtr);
			if(pNewTrans == 0) { Send.ErrorMessage("Radia::Error900"); return 0;}
			radThg hgTrans(pNewTrans);
			int LocMult = 1;
			g3dDplPtr->AddTransform(LocMult, hgTrans);
		}

		if(PutNewStuffIntoGenCont)
		{
			pGroup->AddElement(radPtr->ReserveGroupMemberKey(), hgNew);
		}
		else
		{
			int LocKey = (int)(pGroup->GroupMapOfHandlers.size()) + 1;
			pGroup->AddElement(LocKey, hgNew);
		}
		return 1;
	}
	else return NestedFor_CreateFromSym(pGroup, radPtr, PutNewStuffIntoGenCont, BaseTransPtr, Iter);
}

//-------------------------------------------------------------------------

double radTg3d::VolumeWithSym()
{
	int TotMult = TotalMultiplicity();
	return TotMult*Volume();
}

//-------------------------------------------------------------------------

int radTg3d::TotalMultiplicity()
{
	int TotMult = 1;
	if(g3dListOfTransform.empty()) return TotMult;

	for(radTlphg::reverse_iterator iter = g3dListOfTransform.rbegin(); iter != g3dListOfTransform.rend(); ++iter)
	{
		radTrans* pTrans = (radTrans*)(((*iter).Handler_g).rep);
		TotMult *= (*iter).m;
	}

	return TotMult;
}

//-------------------------------------------------------------------------

void radTg3d::FlattenSpaceTransforms(radTvhg& FlatTransforms)
{
	if(g3dListOfTransform.empty()) return;

	//radThg ihg(new radIdentTrans());
	radTrans *pOrigIdentTrf = new radTrans(); //OC061007
	pOrigIdentTrf->SetupIdent();
	radThg ihg(pOrigIdentTrf);
	FlatTransforms.push_back(ihg);

	for(radTlphg::reverse_iterator iter = g3dListOfTransform.rbegin(); iter != g3dListOfTransform.rend(); ++iter)
	{
		radTrans* pTrans = (radTrans*)(((*iter).Handler_g).rep);
		int mult = (*iter).m;

		int CurFlatTranSize = (int)(FlatTransforms.size());
		
		if(mult == 1)
		{
			for(int k=0; k<CurFlatTranSize; k++)
			{
				radTrans* pCurFlatTrans = (radTrans*)(FlatTransforms[k].rep);
				*pCurFlatTrans = Product(*pTrans, *pCurFlatTrans); //multiply flat trans from left
			}
			continue;
		}
		
		radTvhg AuxDuplVect;
		for(int k=0; k<CurFlatTranSize; k++)
		{
			radTrans* pCurFlatTrans = (radTrans*)(FlatTransforms[k].rep);
			radThg LocHg(new radTrans(*pCurFlatTrans));
			AuxDuplVect.push_back(LocHg);
		}

		for(int j=1; j<mult; j++)
		{
			for(int k=0; k<CurFlatTranSize; k++)
			{
				radTrans* pCurFlatTrans = (radTrans*)(AuxDuplVect[k].rep);
				*pCurFlatTrans = Product(*pTrans, *pCurFlatTrans); //multiply from left

				radThg LocHg(new radTrans(*pCurFlatTrans));
				FlatTransforms.push_back(LocHg);
			}
		}

		AuxDuplVect.erase(AuxDuplVect.begin(), AuxDuplVect.end());
	}
}

//-------------------------------------------------------------------------
// radTg3d::DumpBinParse_g3d / radTg3dRelax::DumpBinParse_g3dRelax / DumpMaterApplied REMOVED (Phase B2b/B2c, 2026-04-15)
//-------------------------------------------------------------------------

void radTg3dRelax::Push_backCenterPointAndField(radTFieldKey* pFieldKey, radTVectPairOfVect3d* pVectPairOfVect3d, radTrans* pBaseTrans, radTg3d* g3dSrcPtr, radTApplication* pAppl)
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

	if(pFieldKey->J_) return;
	else if(pFieldKey->M_) Pair.V2 = (pTrans == 0)? Magn : pTrans->TrVectField(Magn);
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

//-------------------------------------------------------------------------
