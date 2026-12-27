/*-------------------------------------------------------------------------
*
* File name:      rad_io_buffer.h
*
* Project:        RADIA
*
* Description:    Input/output buffer; errors and warnings
*
* Author(s):      Oleg Chubar
*
* First release:  1997
* 
* Copyright (C):  1997 by European Synchrotron Radiation Facility, France
*
-------------------------------------------------------------------------*/

#ifndef __RAD_IO_BUFFER_H
#define __RAD_IO_BUFFER_H

#include <vector>
#include <string>
#include <stdlib.h> //OC01052013
#include <string.h> //OC01052013

#include "rad_auxiliary_structures.h"

//-------------------------------------------------------------------------

//class radTVectGeomPolygon;

//-------------------------------------------------------------------------

class radTIOBuffer /*: public ErrorWarning*/ { 
//OC15092018 note: this thing may not be thread-safe. Perhaps storing data in some maps / hashtables would help?
//E.g. main object index (+ extra information) could be used as Key for stored data

	vector<int> ErrNoBuffer;
	vector<int> WarNoBuffer;

	vector<int> IntBuffer;
	vector<double> DoubleBuffer;
	vector<string> StringBuffer;

	std::vector<double> vDoubleBufferMulti;
	double *DoubleBufferMulti;
	std::vector<int> vDimsDoubleBufferMulti;
	int *DimsDoubleBufferMulti, NumDimsDoubleBufferMulti;

	std::vector<int> vIntBufferMulti;
	int *IntBufferMulti;
	std::vector<int> vDimsIntBufferMulti;
	int *DimsIntBufferMulti, NumDimsIntBufferMulti;

	map<int, double*, less<int> > m_DoubleBufferMulti; //OC04112019
	map<int, vector<int>, less<int> > m_DimsDoubleBufferMulti; //OC04112019
	map<int, vector<double>, less<int> > m_VectDoubleBufferMulti; // Vector storage for ownership

	map<int, float*, less<int> > m_FloatBufferMulti; //OC04112019
	map<int, vector<int>, less<int> > m_DimsFloatBufferMulti; //OC04112019
	map<int, vector<float>, less<int> > m_VectFloatBufferMulti; // Vector storage for ownership

	map<int, int*, less<int> > m_IntBufferMulti; //OC04112019
	map<int, vector<int>, less<int> > m_DimsIntBufferMulti; //OC04112019
	map<int, vector<int>, less<int> > m_VectIntBufferMulti; // Vector storage for ownership

	map<int, vector<int>, less<int> > m_IntBuffer; //OC04112019

	static string err_ar[];
	static int AmOfErrors;
	static string warn_ar[];
	static int AmOfWarnings;

public:

	radTIOBuffer() /*: ErrorWarning()*/ {}

	const char* GetError(int e)
	{
		e = abs(e);
		if(e >= AmOfErrors) e = 0; 
		const char* DecoratedStr = err_ar[e].c_str();
		return RemoveDecorFromErrWarnStr(DecoratedStr);
	}

	const char* GetError(const char* title)
	{
		return GetError(DecodeErrorIndex(title));
	}

	int GetErrorSize(int e)
	{
		const char* ErrStr = GetError(e);
		if(ErrStr == nullptr) return 0;
		return (int)strlen(ErrStr);
	}

	const char* GetWarning(int e)
	{
		e = abs(e);
		if(e >= AmOfWarnings) e = 0; 
		const char* DecoratedStr = warn_ar[e].c_str();
		return RemoveDecorFromErrWarnStr(DecoratedStr);
	}

	int GetWarningSize(int e)
	{
		const char* ErrStr = GetWarning(e);
		if(ErrStr == nullptr) return 0;
		return (int)strlen(ErrStr);
	}

	void StoreErrorMessage(const char* InStr)
	{
		int ErrIndex = DecodeErrorIndex(InStr);
		if(ErrIndex >= 0) ErrNoBuffer.push_back(ErrIndex);
	}
	void StoreWarningMessage(const char* InStr)
	{
		int WarnIndex = DecodeWarningIndex(InStr);
		if(WarnIndex >= 0) WarNoBuffer.push_back(WarnIndex);
	}

	void StoreInt(int IntValue)
	{
		IntBuffer.push_back(IntValue);
	}
	void StoreMultiDimArrayOfInt(int* Array, int* Dims, int NumDims)
	{
		vDimsIntBufferMulti.resize(NumDims);
		DimsIntBufferMulti = vDimsIntBufferMulti.data();
		long TotLen = 1;
		for(int i=0; i<NumDims; i++)
		{
			int aDim = Dims[i];
			TotLen *= aDim;
			DimsIntBufferMulti[i] = aDim;
		}
		NumDimsIntBufferMulti = NumDims;

		vIntBufferMulti.resize(TotLen);
		IntBufferMulti = vIntBufferMulti.data();
		int *tIntBufferMulti = IntBufferMulti;
		int *tArray = Array;
		for(int k=0; k<TotLen; k++) *(tIntBufferMulti++) = *(tArray++);
	}
	void StoreDouble(double DoubleValue)
	{
		DoubleBuffer.push_back(DoubleValue);
	}
	void StoreMultiDimArrayOfDouble(double* Array, int* Dims, int NumDims)
	{
		vDimsDoubleBufferMulti.resize(NumDims);
		DimsDoubleBufferMulti = vDimsDoubleBufferMulti.data();
		long TotLen = 1;
		for(int i=0; i<NumDims; i++)
		{
			int aDim = Dims[i];
			TotLen *= aDim;
			DimsDoubleBufferMulti[i] = aDim;
		}
		NumDimsDoubleBufferMulti = NumDims;

		vDoubleBufferMulti.resize(TotLen);
		DoubleBufferMulti = vDoubleBufferMulti.data();
		double *tDoubleBufferMulti = DoubleBufferMulti;
		double *tArray = Array;
		for(int k=0; k<TotLen; k++) *(tDoubleBufferMulti++) = *(tArray++);
	}
	void StoreString(const char* MessageString)
	{
		StringBuffer.push_back(MessageString);
	}
	void StoreByteString(const char* cByteString, long len)
	{
		string byteStr;
		byteStr.insert(0, cByteString, len);
		StringBuffer.push_back(byteStr);
	}

	void StoreGeomPolygData(radTVectGeomPolygon& GeomPolygons, int key) //OC04112019 (similar to radTApplication::PrepareGeomPolygDataForViewing)
	{
		int Nv = 0;
		int Npg = (int)(GeomPolygons.size());
		if(Npg <= 0) return;

		for(int i=0; i<Npg; i++) Nv += GeomPolygons[i].Nv;
		if(Nv <= 0) return;

		std::vector<double> vArVertCoord(3*Nv);
		double *arVertCoord = vArVertCoord.data();
		//VertInd = new int[Nv];
		std::vector<int> vArPgLen(Npg);
		int *arPgLen = vArPgLen.data();
		std::vector<float> vArPgColors(3*Npg);
		float *arPgColors = vArPgColors.data();

		double *tVertCoord = arVertCoord;
		//int *tVertInd = VertInd;
		int *tPgLen = arPgLen;
		float *tPgColors = arPgColors;

		//int AbsPointCount = 0; //1; //OC240804
		for(int j=0; j<Npg; j++)
		{
			radTGeomPolygon& CurPolygon = GeomPolygons[j];
			double *tCurVert = CurPolygon.VertCoords;
			int CurNv = CurPolygon.Nv;

			*(tPgLen++) = CurNv;

			float *tColor = CurPolygon.ColRGB;
			*(tPgColors++) = *(tColor++);
			*(tPgColors++) = *(tColor++);
			*(tPgColors++) = *(tColor++);

			for(int k=0; k<CurNv; k++)
			{
				*(tVertCoord++) = *(tCurVert++);
				*(tVertCoord++) = *(tCurVert++);
				*(tVertCoord++) = *(tCurVert++);
				//*(tVertInd++) = (AbsPointCount++); //correct if necessary
			}
		}

		m_VectDoubleBufferMulti[key] = std::move(vArVertCoord);
		m_DoubleBufferMulti[key] = m_VectDoubleBufferMulti[key].data();
		vector<int> vNumVertCoord; vNumVertCoord.push_back(3*Nv);
		m_DimsDoubleBufferMulti[key] = vNumVertCoord;

		m_VectIntBufferMulti[key] = std::move(vArPgLen);
		m_IntBufferMulti[key] = m_VectIntBufferMulti[key].data();
		vector<int> vNumPg; vNumPg.push_back(Npg);
		m_DimsIntBufferMulti[key] = vNumPg;

		m_VectFloatBufferMulti[key] = std::move(vArPgColors);
		m_FloatBufferMulti[key] = m_VectFloatBufferMulti[key].data();
		vector<int> vNumPgCol; vNumPgCol.push_back(3*Npg);
		m_DimsFloatBufferMulti[key] = vNumPgCol;
		
		vector<int> vInt; vInt.push_back(Npg); vInt.push_back(Nv); //Perhaps not necessarfy
		m_IntBuffer[key] = vInt;
	}

	int OutErrorStatus()
	{
		if(!ErrNoBuffer.empty())
		{
			int OutErrNo = ErrNoBuffer[0];
			ErrNoBuffer.erase(ErrNoBuffer.begin(), ErrNoBuffer.end());
			return OutErrNo;
		}
		else if(!WarNoBuffer.empty())
		{
			int OutWarNo = WarNoBuffer[0];
			WarNoBuffer.erase(WarNoBuffer.begin(), WarNoBuffer.end());
			return -OutWarNo;
		}
		else return 0;
	}
	int OutInt()
	{
		if(IntBuffer.empty()) return 0;
		int Value = *(IntBuffer.end() - 1);
		IntBuffer.erase(IntBuffer.end() - 1);
		return Value;
	}
	void OutMultiDimArrayOfInt(int* Array, int* Dims, int& NumDims)
	{
		if((IntBufferMulti != 0) && (DimsIntBufferMulti != 0))
		{
			long TotLen = 1;
			for(int i=0; i<NumDimsIntBufferMulti; i++)
			{
				int aDim = DimsIntBufferMulti[i];
				TotLen *= aDim;
				Dims[i] = aDim;
			}
			NumDims = NumDimsIntBufferMulti;
			int *tIntBufferMulti = IntBufferMulti;
			int *tArray = Array;
			for(int k=0; k<TotLen; k++) *(tArray++) = *(tIntBufferMulti++);

			EraseIntBufferMulti();
		}
	}
	void OutMultiDimArrayOfIntDims(int* Dims, int& NumDims) //OC01102018
	{
		if(DimsIntBufferMulti != 0)
		{
			long TotLen = 1;
			for(int i=0; i<NumDimsIntBufferMulti; i++)
			{
				int aDim = DimsIntBufferMulti[i];
				TotLen *= aDim;
				Dims[i] = aDim;
			}
			NumDims = NumDimsIntBufferMulti;
		}
		//No Erase here!
	}

	double OutDouble()
	{
		if(DoubleBuffer.empty()) return 0;
		double Value = *(DoubleBuffer.end() - 1);
		DoubleBuffer.erase(DoubleBuffer.end() - 1);
		return Value;
	}
	void OutMultiDimArrayOfDouble(double* Array, int* Dims, int& NumDims)
	{
		NumDims = 0; //OC19012020

		if((DoubleBufferMulti != 0) && (DimsDoubleBufferMulti != 0))
		{
			long TotLen = 1;
			for(int i=0; i<NumDimsDoubleBufferMulti; i++)
			{
				int aDim = DimsDoubleBufferMulti[i];
				TotLen *= aDim;
				Dims[i] = aDim;
			}
			NumDims = NumDimsDoubleBufferMulti;

			if(Array != 0) //OC15092018 (added to allow only reading of mesh data)
			{
				double *tDoubleBufferMulti = DoubleBufferMulti;
				double *tArray = Array;
				for(int k=0; k<TotLen; k++) *(tArray++) = *(tDoubleBufferMulti++);

				EraseDoubleBufferMulti();
			}
		}
	}
	const double* MagnetizationPairsView(int count) const
	{
		if(count < 0 || NumDimsDoubleBufferMulti != 3 ||
		   vDimsDoubleBufferMulti.size() != 3 ||
		   vDimsDoubleBufferMulti[0] != 3 || vDimsDoubleBufferMulti[1] != 2 ||
		   vDimsDoubleBufferMulti[2] != count ||
		   vDoubleBufferMulti.size() / 6 != static_cast<std::size_t>(count) ||
		   vDoubleBufferMulti.size() % 6 != 0)
			return nullptr;
		return vDoubleBufferMulti.data();
	}
	const double* DoubleResultView(std::size_t count, int* columns, int* rows) const
	{
		if(vDoubleBufferMulti.size() != count || vDimsDoubleBufferMulti.size() != 2)
			return nullptr;
		*columns = vDimsDoubleBufferMulti[0];
		*rows = vDimsDoubleBufferMulti[1];
		return vDoubleBufferMulti.data();
	}
	const char* OutStringPtr() //OC27092018
	//const char* OutString()
	{
		if(StringBuffer.empty()) return "\0";
		return (StringBuffer.end() - 1)->c_str();
	}
	const char* OutByteStringPtr() //OC27092018
	//const char* OutByteString()
	{
		if(StringBuffer.empty()) return "\0";
		return (StringBuffer.end() - 1)->data();
	}
	long OutByteStringSize()
	{
		if(StringBuffer.empty()) return 0;
		return (long)((StringBuffer.end() - 1)->size());
	}

	void EraseStringBuffer()
	{
		if(!StringBuffer.empty()) StringBuffer.erase(StringBuffer.begin(), StringBuffer.end());
	}

	void OutStringClean(char* OutStrCont)
	{
		strcpy(OutStrCont, OutStringPtr()); //OC27092018
		//strcpy(OutStrCont, OutString());
		EraseStringBuffer();
	}
	void OutByteStringClean(char* OutStr) //OC27092018
	{
		long sizeData = OutByteStringSize();
		const char *tData = OutByteStringPtr();
		char *tOutStr = OutStr;
		for(long i=0; i<sizeData; i++) *(tOutStr++) = *(tData++);
		EraseStringBuffer();
	}

	void OutDataClean(char* pcData, const char typeData[3], long key=0) //OC04102018
	//void OutDataClean(char* pcData, char typeData[3], long key=0) //OC27092018
	{//To implement key to ensure thread safety!

		if((strcmp(typeData, "mad") == 0) || (strcmp(typeData, "MAD") == 0))
		{//Multi-dim. array of double
			int Dims[20];
			int NumDims;
			OutMultiDimArrayOfDouble((double*)pcData, Dims, NumDims);
		}
		else if((strcmp(typeData, "mai") == 0) || (strcmp(typeData, "MAI") == 0))
		{//Multi-dim. array of double
			int Dims[20];
			int NumDims;
			OutMultiDimArrayOfInt((int*)pcData, Dims, NumDims);
		}
		else if((strcmp(typeData, "asc") == 0) || (strcmp(typeData, "ASC") == 0))
		{//Character string
			OutStringClean(pcData); 
		}
		else if((strcmp(typeData, "bin") == 0) || (strcmp(typeData, "BIN") == 0))
		{//Byte string
			OutByteStringClean(pcData); 
		}
		else if((strcmp(typeData, "d") == 0) || (strcmp(typeData, "D") == 0))
		{
			double res = OutDouble();
			char *tRes = (char*)(&res);
			int nChar = sizeof(res);
			char *tcData = pcData;
			for(int i=0; i<nChar; i++) *(tcData++) = *(tRes++);
		}
		else if((strcmp(typeData, "i") == 0) || (strcmp(typeData, "I") == 0))
		{
			int res = OutInt();
			char *tRes = (char*)(&res);
			int nChar = sizeof(res);
			char *tcData = pcData;
			for(int i=0; i<nChar; i++) *(tcData++) = *(tRes++);
		}
		//(to continue)
	}

	void OutGeomPolygLen(int key, int* pNvp, int* pNp) //OC04112019
	{
		*pNvp = 0; *pNp = 0;
		if(m_IntBuffer.find(key) == m_IntBuffer.end()) return;

		vector<int> vLenP = m_IntBuffer[key];
		*pNp = vLenP[0]; *pNvp = vLenP[1];
		m_IntBuffer.erase(key);
	}

	template<class T> static void OutBufferMulti(int key, map<int, T*, less<int> >& Buffer, map<int, vector<int>, less<int> >& DimsBuffer, map<int, vector<T>, less<int> >& VectBuffer, T* arOut) //OC04112019
	{
		if(Buffer.find(key) == Buffer.end()) return;
		T *arStored = Buffer[key];
		T *t_arStored = arStored, *t_arOut = arOut;

		if(DimsBuffer.find(key) == DimsBuffer.end()) return;
		vector<int> vDims = DimsBuffer[key];

		for(int iDim=0; iDim<(int)(vDims.size()); iDim++)
		{
			int curDim = vDims[iDim];
			for(int i=0; i<curDim; i++) *(t_arOut++) = *(t_arStored++);
		}

		// DON'T delete[] - memory is owned by vector in VectBuffer
		Buffer.erase(key);
		DimsBuffer.erase(key);
		VectBuffer.erase(key); // ADDED - cleanup the owning vector
	}

	void OutGeomPolygData(int key, double* arCrdVP, int* arLenP, float* arColP) //OC04112019
	{
		OutBufferMulti(key, m_DoubleBufferMulti, m_DimsDoubleBufferMulti, m_VectDoubleBufferMulti, arCrdVP);
		OutBufferMulti(key, m_IntBufferMulti, m_DimsIntBufferMulti, m_VectIntBufferMulti, arLenP);
		OutBufferMulti(key, m_FloatBufferMulti, m_DimsFloatBufferMulti, m_VectFloatBufferMulti, arColP);
	}

	const char* DecodeErrorText(const char* ErrorTitle)
	{
		if(ErrorTitle == 0) return 0;
		int LenErrorTitle = (int)strlen(ErrorTitle);
		if(LenErrorTitle <= 0) return 0;

		for(int i=0; i<AmOfErrors; i++)
		{
			int CurStrLen = (int)err_ar[i].size();
			if(CurStrLen < LenErrorTitle) continue;
			const char* CurStr = err_ar[i].c_str();
			if(strncmp(CurStr, ErrorTitle, LenErrorTitle) == 0) 
			{
				return RemoveDecorFromErrWarnStr(CurStr);
			}
		}
		return nullptr;
	}
	const char* DecodeWarningText(const char* ErrorTitle)
	{
		if(ErrorTitle == 0) return 0;
		int LenErrorTitle = (int)strlen(ErrorTitle);
		if(LenErrorTitle <= 0) return 0;

		for(int i=0; i<AmOfWarnings; i++)
		{
			int CurStrLen = (int)warn_ar[i].size();
			if(CurStrLen < LenErrorTitle) continue;
			const char* CurStr = warn_ar[i].c_str();
			if(strncmp(CurStr, ErrorTitle, LenErrorTitle) == 0) 
			{
				return RemoveDecorFromErrWarnStr(CurStr);
			}
		}
		return nullptr;
	}

	void PrepErrWarnMesageForMathematica(char* ErrMesForMath, const char* ErrorTitle, char e_or_w)
	{
		*ErrMesForMath = '\0';
		if(ErrorTitle == 0) return;

		strcpy(ErrMesForMath, ErrorTitle);

		const char* DecodedErrMes = 0;
		if((e_or_w == 'w') || (e_or_w == 'W'))
		{
			DecodedErrMes = DecodeWarningText(ErrorTitle);
		}
		else
		{
			DecodedErrMes = DecodeErrorText(ErrorTitle);
		}

		if(DecodedErrMes == 0) return;

		strcat(ErrMesForMath, " = \"");
		strcat(ErrMesForMath, DecodedErrMes);
		strcat(ErrMesForMath, "\"");
	}

	void EraseIntBufferMulti()
	{
		// RAII: vIntBufferMulti and vDimsIntBufferMulti cleaned up automatically
		vIntBufferMulti.clear();
		IntBufferMulti = 0;
		vDimsIntBufferMulti.clear();
		DimsIntBufferMulti = 0;
		NumDimsIntBufferMulti = 0;
	}

	void EraseDoubleBufferMulti()
	{
		// Force memory deallocation using swap trick (more reliable than shrink_to_fit)
		// shrink_to_fit() is non-binding and may not actually free memory
		std::vector<double>().swap(vDoubleBufferMulti);  // Deallocate all memory
		std::vector<int>().swap(vDimsDoubleBufferMulti);  // Deallocate all memory
		DoubleBufferMulti = 0;
		DimsDoubleBufferMulti = 0;
		NumDimsDoubleBufferMulti = 0;
	}

private:

	int DecodeErrorIndex(const char* ErrorTitle)
	{
		if(ErrorTitle == 0) return 0;
		int LenErrorTitle = (int)strlen(ErrorTitle);
		if(LenErrorTitle <= 0) return 0;
		//char* cAuxBuf = new char[LenErrorTitle];

		for(int i=0; i<AmOfErrors; i++)
		{
			int CurStrLen = (int)err_ar[i].size();
			if(CurStrLen < LenErrorTitle) continue;
			const char* CurStr = err_ar[i].c_str();
			if(strncmp(CurStr, ErrorTitle, LenErrorTitle) == 0) return i;
		}
		return 0;

		//char *pNum = strrchr(ErrorTitle, 'r') + 1;
		//int ErrNo = atoi(pNum);
		//
		//for(int i=0; i<ErrNos.size(); i++)
		//{
		//	if(ErrNo == ErrNos[i]) return i;
		//}
	}
	int DecodeWarningIndex(const char* WarningTitle)
	{
		if(WarningTitle == 0) return 0;
		int LenWarningTitle = (int)strlen(WarningTitle);
		if(LenWarningTitle <= 0) return 0;

		for(int i=0; i<AmOfWarnings; i++)
		{
			int CurStrLen = (int)warn_ar[i].size();
			if(CurStrLen < LenWarningTitle) continue;
			const char* CurStr = warn_ar[i].c_str();
			if(strncmp(CurStr, WarningTitle, LenWarningTitle) == 0) return i;
		}
		return 0;

		//char *pNum = strrchr(WarningTitle, 'g') + 1;
		//int WarNo = atoi(pNum);
		//
		//for(int i=0; i<WarNos.size(); i++)
		//{
		//	if(WarNo == WarNos[i]) return i;
		//}
	}

	const char* RemoveDecorFromErrWarnStr(const char* DecoratedStr)
	{
		const char* StrSepar = "::::";
		int LenStrSepar = (int)strlen(StrSepar);

		int LenDecoratedStr = (int)strlen(DecoratedStr);
		if(LenDecoratedStr <= LenStrSepar) return nullptr;

		const char* StrSeparAndNonDecoratedStr = strstr(DecoratedStr, StrSepar);
		if(StrSeparAndNonDecoratedStr == nullptr) return nullptr;

		int LenStrSeparAndNonDecoratedStr = (int)strlen(StrSeparAndNonDecoratedStr);
		if(LenStrSeparAndNonDecoratedStr <= LenStrSepar) return nullptr;
		
		return StrSeparAndNonDecoratedStr + LenStrSepar;
	}

};

#endif

