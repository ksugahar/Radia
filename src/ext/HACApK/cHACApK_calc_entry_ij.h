/*
 * HACApK Matrix Entry Callback Interface for Radia
 *
 * This header declares the callback function that HACApK uses to compute
 * matrix elements. The actual implementation is provided by Radia in
 * rad_hacapk_interface.cpp.
 *
 * The callback function signature:
 *   double cHACApK_entry_ij(int i, int j, int i_bemv)
 *
 * Parameters:
 *   i       - Global row index (1-based in original HACApK)
 *   j       - Global column index (1-based in original HACApK)
 *   i_bemv  - Problem type identifier (unused in Radia)
 *
 * Returns:
 *   The (i,j) element of the interaction matrix A = -N - diag(1/chi)
 *
 * Note: Radia supplies problem-specific interaction entries through this
 * callback.  HACApK only sees A(i,j); the physical unknown and material
 * scaling stay on the Radia side.
 *
 * Thread Safety:
 *   This function must be thread-safe as it may be called from multiple
 *   OpenMP threads during ACA+ compression.
 *
 * Copyright (c) 2025 Radia Project
 * License: MIT
 */

#ifndef CHACAPK_CALC_ENTRY_IJ_H_INCLUDED
#define CHACAPK_CALC_ENTRY_IJ_H_INCLUDED

#include "cHACApK_batch_size.h"
#ifdef __cplusplus
extern "C" {
#endif

/*
 * Callback function to compute matrix element A(i,j)
 *
 * This function is called by HACApK during:
 *   1. ACA+ low-rank approximation
 *   2. Dense block filling
 *   3. Diagonal updates for nonlinear iteration
 *
 * The function must be implemented by the application (Radia).
 */
extern double cHACApK_entry_ij(int i, int j, int i_bemv);

/* Opt-in native GPU build boundary. CPU builds keep scalar evaluation.
 * Install at link time, not in mutable process-global callback state. The
 * implementation must complete synchronously, capture errors at the C ABI,
 * and never silently fall back to a different physical entry strategy. */
#ifdef RAD_HACAPK_BATCH_ENTRIES
extern void cHACApK_entry_batch(int count, const int *rows, const int *columns,
                              int i_bemv, double *values);
#else
/* Optional CPU Galerkin callback. Indices are original, one-based DOFs;
 * output is row-major. Install and clear under the H-matrix build lock. */
typedef void (*cHACApK_index_set_callback)(
    int, int, const int *, const int *, double *, void *);
extern cHACApK_index_set_callback cHACApK_index_set_entries;
extern void *cHACApK_index_set_context;
extern void cHACApK_set_index_set_entries(cHACApK_index_set_callback, void *);
#endif

#ifndef RAD_HACAPK_BATCH_ENTRIES
extern void cHACApK_trace_entry_vector(int count, const int *mask);
#endif

static inline void cHACApK_active_entry_vector(
    int ndp, int ip, int nstrtl, int nstrtt, const int *lod,
    int i_bemv, const int *mask, int direction, double *vec)
{
#ifdef RAD_HACAPK_BATCH_ENTRIES
    int rows[RAD_HACAPK_BATCH_SIZE], columns[RAD_HACAPK_BATCH_SIZE], positions[RAD_HACAPK_BATCH_SIZE], count=0;
    double values[RAD_HACAPK_BATCH_SIZE];
#else
    cHACApK_trace_entry_vector(ndp, mask);
    if(cHACApK_index_set_entries){
        int indices[RAD_HACAPK_BATCH_SIZE], positions[RAD_HACAPK_BATCH_SIZE];
        double values[RAD_HACAPK_BATCH_SIZE];
        const int fixed=lod[(direction==0?nstrtl:nstrtt)+ip];
        const int start=direction==0?nstrtt:nstrtl;
        int next=0;
        while(next<ndp){
            int count=0;
            while(next<ndp && count<RAD_HACAPK_BATCH_SIZE){
                if(mask[next]==0){
                    indices[count]=lod[start+next];
                    positions[count++]=next;
                }
                ++next;
            }
            if(!count)continue;
            if(direction==0)
                cHACApK_index_set_entries(1,count,&fixed,indices,values,cHACApK_index_set_context);
            else
                cHACApK_index_set_entries(count,1,indices,&fixed,values,cHACApK_index_set_context);
            for(int j=0;j<count;++j)vec[positions[j]]=values[j];
        }
        return;
    }
#endif
    int ii;
    for(ii=0;ii<ndp;++ii){
        if(mask[ii]!=0)continue;
        const int row=lod[(direction==0?ip:ii)+nstrtl];
        const int column=lod[(direction==0?ii:ip)+nstrtt];
#ifdef RAD_HACAPK_BATCH_ENTRIES
        rows[count]=row;columns[count]=column;positions[count]=ii;++count;
        if(count==RAD_HACAPK_BATCH_SIZE){
            int j;cHACApK_entry_batch(count,rows,columns,i_bemv,values);
            for(j=0;j<count;++j)vec[positions[j]]=values[j];count=0;
        }
#else
        vec[ii]=cHACApK_entry_ij(row,column,i_bemv);
#endif
    }
#ifdef RAD_HACAPK_BATCH_ENTRIES
    if(count){
        int j;cHACApK_entry_batch(count,rows,columns,i_bemv,values);
        for(j=0;j<count;++j)vec[positions[j]]=values[j];
    }
#endif
}

#ifdef __cplusplus
}
#endif

#endif /* CHACAPK_CALC_ENTRY_IJ_H_INCLUDED */
