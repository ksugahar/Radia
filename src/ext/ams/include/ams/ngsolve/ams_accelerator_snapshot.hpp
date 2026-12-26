/* SPDX-License-Identifier: MPL-2.0 */
#pragma once

#include <python_comp.hpp>

#include <python_comp.hpp>
#include "ams/preconditioners/compact_ams.hpp"
#include <sparsecholesky.hpp>
#include <limits>

namespace py = nanobind;
namespace ngla {
template<class T, class Range> ngcore::NumpyArray<T> AcceleratorArray(const Range& values) {
    ngcore::NumpyArray<T> out(values.Size());
    auto* dst = out.mutable_data();
    CompactParallelFor(values.Size(), [&](size_t i) { dst[i] = values[i]; });
    return out;
}
inline py::dict AcceleratorCSR(const SparseMatrix<double>& a) {
    if (a.NZE() > size_t(std::numeric_limits<int>::max()))
        throw std::overflow_error("AMS CUDA bridge requires int32 CSR capacity");
    ngcore::NumpyArray<int> rows(a.Height()+1), cols(a.NZE());
    ngcore::NumpyArray<double> vals(a.NZE());
    auto* r=rows.mutable_data(); auto* c=cols.mutable_data();
    auto* v=vals.mutable_data();
    int k=0;
    for (int i=0; i<a.Height(); ++i) {
        r[i]=k;
        k+=int(a.GetRowIndices(i).Size());
    }
    r[a.Height()]=k;
    CompactParallelFor(a.Height(), [&](size_t i) {
        auto ci=a.GetRowIndices(i); auto av=a.GetRowValues(i);
        for (int j=0; j<ci.Size(); ++j) { c[r[i]+j]=ci[j]; v[r[i]+j]=av[j]; }
    });
    py::dict out; out["rows"]=a.Height(); out["cols"]=a.Width();
    out["rowptr"]=rows; out["columns"]=cols; out["values"]=vals;
    return out;
}
inline py::dict AcceleratorCoarse(const BaseMatrix* inv,
                                  const std::vector<double>& dense, int n) {
    py::dict out;
    if (!dense.empty()) {
        ngcore::NumpyArray<double> data(dense.size());
        std::copy(dense.begin(),dense.end(),data.mutable_data());
        out["kind"]="dense_inverse"; out["values"]=data;
    } else if (inv) {
        auto factor=dynamic_cast<const SparseCholesky<double>*>(inv);
        if (!factor) throw std::runtime_error("AMS accelerator requires sparsecholesky coarse factors");
        // NGSolve owns factorization, ordering, null rows and compressed storage.
        // Expand only the strictly upper factor's row indices, never its inverse.
        auto first=factor->GetFirstInRow(); auto ri=factor->GetFirstInRowRI();
        auto indices=factor->GetRowIndex2(); auto lf=factor->GetLFact();
        if (lf.Size()>size_t(std::numeric_limits<int>::max()))
            throw std::overflow_error("AMS coarse factor exceeds int32 capacity");
        ngcore::NumpyArray<int> rp(first.Size()), ci(lf.Size());
        for (int i=0; i<first.Size(); ++i) rp.mutable_data()[i]=int(first[i]);
        for (int i=0; i<factor->GetNUsed(); ++i)
            for (size_t j=first[i]; j<first[i+1]; ++j)
                ci.mutable_data()[j]=indices[ri[i]+j-first[i]];
        out["kind"]="ngsolve_sparse_ldlt";
        out["rowptr"]=rp; out["columns"]=ci;
        out["values"]=AcceleratorArray<double>(lf);
        out["order"]=AcceleratorArray<int>(factor->GetOrder());
        out["diagonal_inverse"]=AcceleratorArray<double>(factor->GetDiag());
    } else out["kind"]="ten_l1_jacobi_sweeps";
    out["rows"]=n;
    return out;
}
inline py::list AcceleratorAMG(const AMGPreconditioner& amg) {
    py::list levels;
    amg.VisitAcceleratorLevels([&](size_t index, const auto& a, const auto* p,
        const auto* pt, const auto& l1, const auto* inverse, const auto& dense, int smooth) {
        py::dict l; l["A"]=AcceleratorCSR(a); l["num_smooth"]=smooth;
        l["l1"]=ngcore::NumpyArray<double>(l1.size(),l1.data());
        if (p) l["P"]=AcceleratorCSR(*p);
        if (pt) l["Pt"]=AcceleratorCSR(*pt);
        if (index+1==size_t(amg.NumLevels()))
            l["coarse"]=AcceleratorCoarse(inverse,dense,a.Height());
        levels.append(l);
    });
    return levels;
}
inline py::dict AcceleratorAMS(const AMSPreconditioner& ams) {
    if (!ams.IsMatrixReady()) throw std::runtime_error("AMS requires a successful Update before snapshot export");
    if (ams.GetMixedPrecision()) throw std::runtime_error("AMS CUDA snapshot requires FP64");
    if (ams.GetNumSmooth()<1 || (ams.GetCycleType()!=1 && ams.GetCycleType()!=7))
        throw std::runtime_error("AMS CUDA snapshot requires cycle 1 or 7 and positive smoothing count");
    py::dict out; out["schema"]="radia.ams-accelerator.v1";
    out["A"]=AcceleratorCSR(ams.GetAbc());
    const auto& norms=ams.GetL1Norms();
    out["l1"]=ngcore::NumpyArray<double>(norms.size(),norms.data());
    out["cycle_type"]=ams.GetCycleType(); out["num_smooth"]=ams.GetNumSmooth();
    out["correction_weight"]=ams.GetCorrectionWeight(); out["beta_zero"]=ams.GetBetaZero();
    out["reuse_hierarchy"]=ams.GetReuseHierarchy();
    ngcore::NumpyArray<int> free(ams.GetNdofHC());
    auto freedofs=ams.GetFreeDofs();
    auto* free_data=free.mutable_data();
    CompactParallelFor(ams.GetNdofHC(), [&](size_t i) {
        free_data[i]=!freedofs || freedofs->Test(i);
    });
    out["free"]=free;
    py::list spaces;
    auto append=[&](const auto& p,const auto& pt, const AMGPreconditioner* amg) {
        if (!amg) throw std::runtime_error("AMS CUDA snapshot requires AMGPreconditioner auxiliary solvers");
        py::dict s; s["P"]=AcceleratorCSR(p); s["Pt"]=AcceleratorCSR(pt);
        s["levels"]=AcceleratorAMG(*amg); spaces.append(s);
    };
    if (!ams.GetBetaZero()) append(ams.GetGrad(),ams.GetGradT(),ams.GetBGAsAMG());
    append(ams.GetPix(),ams.GetPixT(),ams.GetBPixAsAMG());
    append(ams.GetPiy(),ams.GetPiyT(),ams.GetBPiyAsAMG());
    append(ams.GetPiz(),ams.GetPizT(),ams.GetBPizAsAMG());
    out["spaces"]=spaces;
    return out;
}
}
