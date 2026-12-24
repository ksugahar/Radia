/*
!=====================================================================*
!                                                                     *
!   Software Name : HACApK                                            *
!         Version : 1.3.0                                             *
!                                                                     *
!   License                                                           *
!     This file is part of HACApK.                                    *
!     HACApK is a free software, you can use it under the terms       *
!     of The MIT License (MIT). See LICENSE file and User's guide     *
!     for more details.                                               *
!                                                                     *
!   ppOpen-HPC project:                                               *
!     Open Source Infrastructure for Development and Execution of     *
!     Large-Scale Scientific Applications on Post-Peta-Scale          *
!     Supercomputers with Automatic Tuning (AT).                      *
!                                                                     *
!   Sponsorship:                                                      *
!     Japan Science and Technology Agency (JST), Basic Research       *
!     Programs: CREST, Development of System Software Technologies    *
!     for post-Peta Scale High Performance Computing.                 *
!                                                                     *
!   Copyright (c) 2015 <Akihiro Ida and Takeshi Iwashita>             *
!                                                                     *
!=====================================================================*
!C**************************************************************************
!C  This file includes basic routines for H-matrices
!C  created by Akihiro Ida at Kyoto University on May 2012
!C  added functions related to ACA+ to HACApK1.0.0 on Nov. 2016
!C  corrected the allocation for st_ctl%lthr on Nov. 2016
!C  added a function related to HACApK_view to HACApK1.1.0 on May 2017
!C  added a function related to writing H-matrix to HACApK1.2.0 on May 2017
!C  added functions related to Block clustering to HACApK1.2.0 on May 2017
!C  translated to C language by Akihiro Ida and Kazuya Goto
!C**************************************************************************
*/
#ifndef CHACAPK_BASE_H_INCLUDED
#define CHACAPK_BASE_H_INCLUDED

#include <stdint.h>

//
// Structure definitions
//
// NOTE: These typedefs use the standard C pattern where the typedef name
// is different from the struct tag. This allows both C and C++ to work correctly.
// The pointer typedefs (st_cHACApK_*_p) are provided for backward compatibility
// with existing HACApK code that passes structs by pointer.
//

//*** struct st_cHACApK_cluster
typedef struct st_cHACApK_cluster_t {
  int ndim;
  int nstrt, nsize, ndpth, nnson, nmbr;
  int ndscd;
  double *bmin;
  double *bmax;
  double zwdth;
  struct st_cHACApK_cluster_t **pc_sons;  // array of pointers to child clusters
} st_cHACApK_cluster_t;

//*** struct st_cHACApK_leafmtx
typedef struct st_cHACApK_leafmtx_t {
  int ltmtx;  // kind of the matrix; 1:rk 2:full
  int kt;
  int nstrtl,ndl;
  int nstrtt,ndt;
  double *a1, *a2;

  int nlf; // number of leaves(sub-matrices) in the MPI process
  int admissible; // geometric flag before ACA can promote a leaf to dense
  struct st_cHACApK_leafmtx_t **st_lf;  // array of pointers to sub-leaves
} st_cHACApK_leafmtx_t;

//*** struct st_cHACApK_leafmtxp
typedef struct st_cHACApK_leafmtxp_t {
  int nd; // number of unknowns of whole matrix
  int nlf; // number of leaves(sub-matrices) in the MPI process
  int nlfkt; // number of low-rank sub matrices in the MPI process
  int ktmax;
  int nbl; //number of blocks for MPI assignment
  int nlfalt; //number of leaves in row(column) of whole matrix
  int nlfl,nlft;  // number of leaves in row and column in the MPI process
  int ndlfs,ndtfs;  // vector sizes in the MPI process
  struct st_cHACApK_leafmtx_t **st_lf;  // array of pointers to leaf matrices
  int64_t **lnlfl2g_t;  // 2D array
  int *lbstrtl, *lbstrtt; // Start points of each block in row and column
  int *lbndl, *lbndt; // vector sizes of each block in row and column
  int *lbndlfs, *lbndtfs; // vector sizes of each MPI process in row and column
  int *lbl2t; // bit vector for recieving data on each MPI process
  /* Cluster tree owned by this matrix and used by HDiv hierarchical operations. */
  struct st_cHACApK_cluster_t *st_clt_root;
} st_cHACApK_leafmtxp_t;

//*** struct st_cHACApK_lcontrol
typedef struct st_cHACApK_lcontrol_t {
  int *lod, *lsp, *lnp, *lthr, *lpmd;
  double *param, *time;
  int lf_umpi;
} st_cHACApK_lcontrol_t;

//
// Backward-compatible pointer typedefs
// These match the original HACApK API where functions take pointers
//
typedef st_cHACApK_cluster_t  *st_cHACApK_cluster;
typedef st_cHACApK_leafmtx_t  *st_cHACApK_leafmtx;
typedef st_cHACApK_leafmtxp_t *st_cHACApK_leafmtxp;
typedef st_cHACApK_lcontrol_t *st_cHACApK_lcontrol;

//
// prototype of functions
//

extern void cHACApK_generate_frame_blrleaf(
  st_cHACApK_leafmtxp st_leafmtxp,
  int ibemv,
  st_cHACApK_lcontrol st_ctl,
  double **gmid_t,  // 2D array [ndim+1][nofc+1]
  int lnmtx[4+1],
  int nofc,
  int nffc,
  int ndim);

extern void cHACApK_setcutthread(
  int *lthr,
  st_cHACApK_leafmtxp st_leafmtxp,
  st_cHACApK_lcontrol st_ctl,
  int64_t mem8,
  int nthr,
  int ktp);

extern int cHACApK_RRQR(
  double *zaa, // zaa(ndl,kmax)
  double *zab, // zab(ndt,kmax)
  double *param,
  int ndl,
  int ndt,
  int nstrtl,
  int nstrtt,
  int *lod,
  int i_bemv,
  int kmax,
  double eps,
  double znrmmat,
  double pRRQR_EPS);

extern int cHACApK_SVD(
  double *zaa, // zaa(ndl,kmax)
  double *zab, // zab(ndt,kmax)
  double *param,
  int ndl,
  int ndt,
  int nstrtl,
  int nstrtt,
  int *lod,
  int i_bemv,
  int kmax,
  double eps,
  double znrmmat,
  double pSVD_EPS);

extern void cHACApK_calc_vec(
  double *zaa,
  double *zab,
  int ndp,
  int ndt,
  int k,
  int ip,
  double *vec,
  int nstrtl,
  int nstrtt,
  int *lod,
  int i_bemv,
  int *lmsk,
  int ld,
  double *workspace);

extern int cHACApK_acaplus(
  double *zaa, // zaa(ndl,kmax)
  double *zab, // zab(ndt,kmax)
  double *param,
  int ndl,
  int ndt,
  int nstrtl,
  int nstrtt,
  int *lod,
  int i_bemv,
  int kmax,
  double eps,
  double znrmmat,
  double pACA_EPS);

extern void cHACApK_fill_leafmtx_hyp(
  st_cHACApK_leafmtx *st_lf,
  int i_bemv,
  double *param,
  double znrmmat,
  int *lpmd,
  int *lnmtx,
  int *lodl, // [nd]
  int *lodt, // [nd]
  int nd,
  int nlf,
  int *lnps,
  int *lnpe,
  int *lthr); // [0:]

/* Symmetric-fill mode: skip filling strictly-lower leaves (only matvec_sym-valid; see cHACApK_base.c).
 * Set to 1 around ONE BuildHMatrix of a symmetric-use manager, reset to 0 after. */
extern void cHACApK_set_sym_fill(int flag);
typedef int (*cHACApK_lowrank_callback)(int ndl, int ndt, const int *rows, const int *cols, double eps, int kmax, double *zaa, double *zab, void *context);
extern void cHACApK_set_lowrank_block(cHACApK_lowrank_callback callback, void *context);

/* Per-point support radius (original 0-based order, n_elem entries) used by cHACApK_bndbox to build
 * bounding boxes of SUPPORTS; NULL = plain point boxes.  Set around ONE build, reset to NULL after. */
extern void cHACApK_set_point_radius(const double* radius);
/* Interleaved [xmin,ymin,zmin,xmax,ymax,zmax], original element order. */
extern void cHACApK_set_element_bounds(const double* bounds);
extern int cHACApK_has_element_bounds(void);

extern void cHACApK_count_blrnmb(
  st_cHACApK_cluster st_cltl,
  st_cHACApK_cluster st_cltt,
  double *param,
  int *lpmd,
  int *lnmtx,
  int nofc,
  int nffc,
  int *p_ndpth);

extern void cHACApK_count_blrleaf(
  st_cHACApK_leafmtx *st_leafmtx,
  st_cHACApK_cluster st_cltl,
  st_cHACApK_cluster st_cltt,
  double *param,
  int *lpmd,
  int *lnmtx,
  int nofc,
  int nffc,
  int *p_ndpth);

extern void cHACApK_generate_blrleaf(
  st_cHACApK_leafmtx *st_leafmtx,
  st_cHACApK_cluster st_cltl,
  st_cHACApK_cluster st_cltt,
  double *param,
  int *lpmd,
  int *lnmtx,
  int nofc,
  int nffc,
  int *p_nlf,
  int *p_ndpth);

extern void cHACApK_count_lntmx(
  st_cHACApK_cluster st_cltl,
  st_cHACApK_cluster st_cltt,
  double *param,
  int *lpmd,
  int *lnmtx,
  int nofc,
  int nffc,
  int *p_ndpth);

extern void cHACApK_generate_leafmtx(
  st_cHACApK_leafmtx *st_leafmtx,
  st_cHACApK_cluster st_cltl,
  st_cHACApK_cluster st_cltt,
  double *param,
  int *lpmd,
  int *lnmtx,
  int nofc,
  int nffc,
  int *p_nlf,
  int *p_ndpth);

extern void cHACApK_sort_leafmtx(
  st_cHACApK_leafmtx *st_leafmtx,
  int nlf);

extern void cHACApK_qsort_col_leafmtx(
  st_cHACApK_leafmtx *st_leafmtx,
  int nlf_s,
  int nlf_e);

extern void cHACApK_qsort_row_leafmtx(
  st_cHACApK_leafmtx *st_leafmtx,
  int nlf_s,
  int nlf_e);

extern void cHACApK_free_st_clt(
  st_cHACApK_cluster st_clt);

extern st_cHACApK_cluster cHACApK_generate_cluster(
  int *p_nmbr,
  int ndpth,
  int nstrt,
  int nsize,
  int ndim,
  int nson);

extern void cHACApK_bndbox(
  st_cHACApK_cluster st_clt,
  double **zgmid_t, // 2D array [st_clt->ndim+1][nofc+1]
  int *lod,
  int nofc);

extern void cHACApK_generate_cbitree(
  st_cHACApK_cluster *st_clt,
  double **zgmid_t, // 2D array [ndim+1][md+1]
  double *param,
  int *lpmd,
  int *lod,
  int *p_ndpth,
  int ndscd,
  int nsrt,
  int nd,
  int md,
  int ndim,
  int *p_nclst);

int HACApK_build_element_geometry(
    void *matrix, void *control, double *coordinates, int n_elem,
    int *offsets, int total_dof, int leaf_size, double eta);

#endif // CHACAPK_BASE_H_INCLUDED
